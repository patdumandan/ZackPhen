# ============================================================================
# ZACKENBERG PLANTS: DATA-CALIBRATED CONSTANT-TREND NULL SIMULATIONS
# (plant version of arthropod_calibrated_null.R; see PLANT CHANGES below)
# ============================================================================
# Purpose: Is window-to-window variation in estimated phenological trends
# larger than expected under a CONSTANT underlying trend with stationary
# year-to-year variation, given this taxon's sampling design and observation
# process? Separately, how much does using the overlapping full record as a
# reference change directional agreement relative to known simulated truth?
#
# Data: plant_datA.csv, the plant Stan model, phenology_<species>.rds
# (original full-record fit from fit_plant_model())
# Requirements: R, cmdstanr, posterior, ggplot2, future, future.apply;
# CmdStan installed.
# Important: some saved CmdStanR fit objects require their original CSV files.
# If loading a full fit fails (its cmdstan_csv/<species> CSVs are gone),
# export the draws on the original machine with
#   saveRDS(fit$draws(format="draws_matrix"), "draws_<species>.rds")
# and set DRAW_DIR to the directory containing draws_<species>.rds.
#
# PLANT CHANGES relative to the arthropod script:
#  - Data columns: species/year/tot_F/tot_NF instead of
#    HoyeTaxon/Year/TotalCatch1/TrapDays.
#  - Stan data list matches make_plant_data() (tot_F, tot_NF; no y or
#    obs_days). DOY_sd/DOY_mean use all plant species, as fit_plant_model().
#  - Observation model: binomial on logit scale. tot_F ~ Binomial(
#    tot_F + tot_NF, inv_logit(eta)); the number of plants counted per
#    plot-date is kept as observed. No log(trap days) offset. If the full
#    fit has a 'phi' draw, a beta-binomial is used instead.
#  - 'phi' is not required in the draws.
#  CHECK against the plant .stan file before the full run: the names
#  alpha, sigma_year, mu_bar, beta_mu, sigma_mu, width_bar, sigma_width,
#  u_plot, u_plot_mu, and that eta, alpha_year and width are built the
#  same way as in arth_phen2.stan (see simulate_counts()).
#
# CAUTION: the null uses parameters calibrated with the observed data. This
# is a PARAMETRIC MODEL-CHECK / sensitivity analysis, not a fully independent
# test of causal biological nonstationarity. The model's stationary annual
# peak deviations are regenerated each replicate, while slope is constant.
#
# COMPUTATIONAL DESIGN (cost = replicates x noise models x windows fits):
#  1. Simulated records are fitted for EVERY window length from 5 to
#     SIM_MAX_TSL (+ the full record), with start years spaced
#     SIM_WINDOW_STEP apart. Neighbouring start years overlap heavily, so
#     thinning them loses little, while keeping every length lets the
#     agreement threshold land on any TSL. Observed data are always fitted
#     for ALL windows of every length in LENGTHS.
#  2. Simulated fits use a cheaper sampler (SIM_* settings) and start from
#     the generating posterior draw. FIT_METHOD_SIM can be switched to
#     "laplace" or "pathfinder" (10-100x faster) after validating them with
#     VALIDATE_APPROX against MCMC on observed windows.
#  3. Replicates (and observed windows) run in parallel R workers via
#     future multisession (works on Windows); chains run sequentially
#     inside each worker.
#  4. Each fit writes CmdStan CSVs to a temporary folder deleted right after
#     beta_mu is extracted.
#  5. Every replicate is checkpointed to OUT_DIR/sim_checkpoints; rerunning
#     the script skips finished replicates.
#  6. Default N_SIM = 100 and iid noise first; add "ar1" if borderline.
#
# RUN-TIME GUIDE (29 observed years, 6 cores -> 5 workers):
#  - Observed: 324 windows (TSL 5-28) + full record, full MCMC, run once and
#    cached in observed_fit_cache/.
#  - Simulated: 78 fits per replicate (TSL 5-15, start years 3 apart).
#    100 iid replicates = 7,800 fits: roughly 13 h with MCMC at ~30 s/fit,
#    or about 2 h with Laplace if approx_vs_mcmc_<taxon>.csv shows its
#    slopes and signs match MCMC.
#  - Do a first run with N_SIM <- 3L to time a fit and run the Laplace check
#    (FIT_METHOD_SIM <- "laplace"), then choose the method for the full run.
#    Keep MCMC for the observed fits either way.
# ============================================================================

suppressPackageStartupMessages({
  library(cmdstanr)
  library(posterior)
  library(ggplot2)
  library(future)
  library(future.apply)
})

# -------- User settings ------------------------------------------------------
DATA_CSV  <- "~/ZackPhen/data/plant_datA.csv"
STAN_FILE <- "~/ZackPhen/RScripts/plant_phen6b.stan"
FIT_DIR   <- "~/ZackPhen/models"                       # long-term fits phenology_Dryas.rds (fit_plant_model)
DRAW_DIR  <- "~/ZackPhen/draws"                     # optional draws_Dryas.rds etc.
OUT_DIR   <- "plant_calibrated_null_results"
TAXA      <- c("Dryas")              # pilot; then c("Cassiope","Dryas","Papaver","Salix","Saxifraga","Silene")
N_SIM     <- 3L                      # PRELIM MCMC RUN: restore 100L for the full run
                                     # (100 gives tail probabilities down to ~0.01)
LENGTHS   <- 5L:28L                 # every window length for the observed data
NOISE     <- c("iid")                # run iid first; add "ar1" if result is borderline
AR1_RHO   <- 0.5                     # prespecified sensitivity, not fitted
THRESHOLD <- 0.90
SEED      <- 20261207L

# Pre-specified short-window region for the global check. Choose BEFORE
# inspecting the null comparison.
SHORT_TSL_MAX <- 15L

# Observed-data fits (done once, cached): full-quality MCMC
CHAINS        <- 3L
ITER_WARMUP   <- 1000L
ITER_SAMPLING <- 1000L

# Simulated-data fits: only slope mean/sign/precision are needed
FIT_METHOD_SIM    <- "mcmc"          # "mcmc" (recommended for the final run), "laplace" or "pathfinder"
SIM_CHAINS        <- 2L
SIM_ITER_WARMUP   <- 500L
SIM_ITER_SAMPLING <- 500L
APPROX_DRAWS      <- 1000L           # draws for laplace / pathfinder
SIM_MAX_TSL       <- 15L             # simulate every length from 5 to 15 (matches SHORT_TSL_MAX)
SIM_WINDOW_STEP   <- 3L              # simulated start years spaced 3 apart (1L = all)

# Before trusting laplace/pathfinder, compare them with MCMC on this many
# observed windows (written to approx_vs_mcmc_<taxon>.csv).
VALIDATE_APPROX   <- TRUE
N_VALIDATE        <- 20L

# Parallel workers (each runs one replicate or one observed window at a time)
N_WORKERS <- 5L                      # 6 physical cores, leave one free
# ---------------------------------------------------------------------------

NOISE_ALL <- c("iid", "ar1")         # fixed order so seeds don't depend on NOISE
set.seed(SEED)
dir.create(OUT_DIR, showWarnings=FALSE, recursive=TRUE)
OUT_DIR   <- normalizePath(OUT_DIR, winslash="/")   # absolute path for workers
STAN_FILE <- normalizePath(STAN_FILE, winslash="/", mustWork=FALSE)
stopifnot(file.exists(DATA_CSV), file.exists(STAN_FILE),
          N_SIM >= 1L, THRESHOLD > 0, THRESHOLD < 1,
          abs(AR1_RHO) < 1, all(NOISE %in% NOISE_ALL),
          FIT_METHOD_SIM %in% c("mcmc", "laplace", "pathfinder"),
          SIM_WINDOW_STEP >= 1L)

raw_data <- read.csv(DATA_CSV, stringsAsFactors=FALSE, check.names=FALSE)
required <- c("species", "year", "DOY", "DOYs", "plot_id", "tot_F", "tot_NF")
if (!all(required %in% names(raw_data))) {
  stop("Missing columns: ", paste(setdiff(required, names(raw_data)), collapse=", "))
}
raw_data$year <- as.integer(raw_data$year)
raw_data$tot_F <- as.integer(raw_data$tot_F)
raw_data$tot_NF <- as.integer(raw_data$tot_NF)
raw_data <- raw_data[order(raw_data$species, raw_data$year, raw_data$DOY), ]
if (anyNA(raw_data[,required])) stop("Missing values in required columns")
if (any(!is.finite(raw_data$DOYs)) || any(raw_data$tot_F < 0) ||
    any(raw_data$tot_NF < 0)) stop("Unexpected DOYs or counts")
GLOBAL_DOY_SD   <- sd(raw_data$DOY)
GLOBAL_DOY_MEAN <- mean(raw_data$DOY)

# Compile once in the main session. Workers call get_model(), which finds
# the up-to-date executable and does not recompile.
CMDSTAN_PATH <- cmdstanr::cmdstan_path()
get_model <- function() {
  if (!exists(".plant_model", envir=globalenv(), inherits=FALSE)) {
    cmdstanr::set_cmdstan_path(CMDSTAN_PATH)
    assign(".plant_model", cmdstanr::cmdstan_model(STAN_FILE), envir=globalenv())
  }
  get(".plant_model", envir=globalenv())
}
invisible(get_model())

# Keep only the columns the simulation and inits use. Full fits also hold
# eta[] and y_pred[] (length N each), which would make every transfer to a
# worker very large.
DRAW_KEEP <- "^(alpha|phi|sigma_[a-z_]+|mu_bar|beta_mu|width_bar|u_plot(_mu)?\\[[0-9]+\\])$"

load_draws <- function(taxon) {
  exported <- file.path(DRAW_DIR, paste0("draws_", taxon, ".rds"))
  if (file.exists(exported)) {
    out <- as.matrix(readRDS(exported))
  } else {
    path <- file.path(FIT_DIR, paste0("phenology_", taxon, ".rds"))
    if (!file.exists(path)) {
      # fit_plant_mod() names the full-record window
      # phenology_<species>_<first>_<last>_<nyears>.rds
      yrs <- unique(raw_data$year[raw_data$species == taxon])
      path <- file.path(FIT_DIR, sprintf("phenology_%s_%d_%d_%d.rds", taxon,
                                         min(yrs), max(yrs), length(yrs)))
    }
    if (!file.exists(path)) stop("Missing full fit: ", path)
    fit <- readRDS(path)
    out <- tryCatch({
      if (inherits(fit, "CmdStanMCMC")) as.matrix(fit$draws(format="draws_matrix"))
      else if (is.list(fit) && !is.null(fit$fit_draws))
        as.matrix(posterior::as_draws_matrix(fit$fit_draws))
      else as.matrix(posterior::as_draws_matrix(fit))
    }, error=function(e) stop("Cannot read posterior for ", taxon, ". ",
                              "Export the original draws on the source machine. ",
                              conditionMessage(e)))
  }
  need <- c("alpha", "sigma_year", "mu_bar", "beta_mu", "sigma_mu",
            "width_bar", "sigma_width")
  if (!all(need %in% colnames(out)))
    stop("Missing draw columns: ", paste(setdiff(need,colnames(out)),collapse=", "),
         ". Window fits from fit_plant_mod() keep only beta_mu, mu, width, ",
         "alpha_year, u_plot, u_plot_mu: refit the full record keeping all ",
         "scalar parameters, or use the full fit from fit_plant_model().")
  out <- out[, grepl(DRAW_KEEP, colnames(out)), drop=FALSE]
  # Strip posterior's draws_matrix class: its `[` keeps rows as 1-row
  # matrices without names, which emptied the init lists.
  matrix(as.numeric(out), nrow=nrow(out),
         dimnames=list(NULL, colnames(out)))
}

# Match chronological year IDs and plot IDs. DOYs is kept on the originally
# standardized global scale, as in the fitted Stan model.
make_stan_data <- function(d) {
  years <- sort(unique(d$year))
  plots <- sort(unique(d$plot_id))
  stopifnot(length(years) >= 5L)
  list(N=nrow(d), Nplots=length(plots), Nyr=length(years),
       DOY_sd=GLOBAL_DOY_SD, DOY_mean=GLOBAL_DOY_MEAN,
       plot_id=as.integer(match(d$plot_id, plots)),
       year_id=as.integer(match(d$year, years)),
       year=as.integer(d$year),
       tot_F=as.integer(d$tot_F), tot_NF=as.integer(d$tot_NF),
       DOYs=as.numeric(d$DOYs),
       year_vec=as.numeric((years-mean(years))/sd(years)))
}



param <- function(draw, key) {

  # Convert a one-row matrix or data frame
  # into a named numeric vector.
  if (is.matrix(draw) || is.data.frame(draw)) {

    if (nrow(draw) != 1L) {
      stop("Expected exactly one posterior draw.")
    }

    draw <- setNames(
      as.numeric(draw[1, ]),
      colnames(draw)
    )
  }

  if (is.null(names(draw))) {
    stop("Posterior draw has no parameter names.")
  }

  if (!(key %in% names(draw))) {
    stop(
      "Parameter '", key, "' not found.\n",
      "Available parameters: ",
      paste(head(names(draw), 20), collapse = ", ")
    )
  }

  value <- as.numeric(draw[key])

  if (length(value) != 1L || !is.finite(value)) {
    stop("Invalid posterior value: ", key)
  }

  value
}


param_vec <- function(draw, key, n) {
  vapply(seq_len(n), function(i) param(draw, sprintf("%s[%d]",key,i)),numeric(1))
}

# Initial values from one posterior draw (or posterior means). Only scalar
# parameters are set: their dimensions don't change between windows, while
# year- and plot-level vectors do. Unset parameters get CmdStan's default
# random inits.
INIT_SCALARS <- c("alpha", "phi", "sigma_year", "sigma_plot", "mu_bar",
                  "sigma_mu", "beta_mu", "sigma_mu_plot", "width_bar",
                  "sigma_width")
make_init <- function(draw) {
  if (is.matrix(draw) || is.data.frame(draw)) {
    if (nrow(draw) != 1L) stop("make_init expects one posterior draw")
    draw <- setNames(as.numeric(draw[1, ]), colnames(draw))
  }
  keep <- intersect(INIT_SCALARS, names(draw))
  if (!length(keep)) {
    message("No init values found in draw; using Stan's default random inits")
    return(NULL)
  }
  vals <- as.list(as.numeric(draw[keep]))
  names(vals) <- keep
  for (k in setdiff(keep, c("alpha", "mu_bar", "beta_mu")))
    vals[[k]] <- max(vals[[k]], 1e-3)          # strictly positive
  function() vals
}

# One row of posterior draw(s) must correspond to the same full-fit model.
# Plot identifiers in the full model were dense_rank(Plot.ID) and sorted.
# We use the full taxon's set of plots for parameter indexing, even if a
# subset window does not include some plots.
simulate_counts <- function(template, one_draw, model, rho) {
  sd <- make_stan_data(template)
  nyr <- sd$Nyr
  nplot <- sd$Nplots
  if (model == "iid") {
    z <- rnorm(nyr)
  } else if (model == "ar1") {
    # rho is correlation between adjacent OBSERVED years; if missing calendar
    # years exist, use rho^gap and stationary innovation variance.
    years <- sort(unique(template$year))
    z <- numeric(nyr)
    z[1] <- rnorm(1)
    if (nyr > 1L) for (j in 2:nyr) {
      r <- rho^(years[j] - years[j-1])
      z[j] <- r*z[j-1] + sqrt(1-r^2)*rnorm(1)
    }
  } else stop("noise must be iid or ar1")

  # Constant mean slope plus stationary annual deviations. Drawn parameters
  # incorporate uncertainty in fitted magnitudes, but do not represent a
  # varying latent long-term slope within a simulated time series.
  mu <- param(one_draw,"mu_bar") + param(one_draw,"beta_mu")*sd$year_vec +
        param(one_draw,"sigma_mu")*z
  alpha_y <- param(one_draw,"alpha") + param(one_draw,"sigma_year")*rnorm(nyr)
  # CHECK: assumes the plant model builds width as in arth_phen2.stan
  # (width_raw positive with Normal(0,1) prior -> half-normal replicate).
  width <- param(one_draw,"width_bar") +
           param(one_draw,"sigma_width")*abs(rnorm(nyr))
  plot_alpha <- param_vec(one_draw,"u_plot",nplot)
  plot_mu <- param_vec(one_draw,"u_plot_mu",nplot)
  eta <- alpha_y[sd$year_id] + plot_alpha[sd$plot_id] -
    ((sd$DOYs - (mu[sd$year_id] + plot_mu[sd$plot_id])) /
       width[sd$year_id])^2                       # no trap-day offset
  p <- plogis(eta)                                # proportion flowering
  n_trials <- template$tot_F + template$tot_NF    # plants counted, kept as observed
  if ("phi" %in% names(one_draw)) {
    # CHECK: assumes beta_binomial(n, p*phi, (1-p)*phi) in the plant model
    phi <- param(one_draw, "phi")
    p <- rbeta(length(p), pmax(p*phi, 1e-10), pmax((1-p)*phi, 1e-10))
  }
  if (any(!is.finite(p))) stop("Nonfinite simulated flowering probabilities")
  template$tot_F <- rbinom(nrow(template), size=n_trials, prob=p)
  template$tot_NF <- n_trials - template$tot_F
  attr(template,"beta_true") <- param(one_draw,"beta_mu")
  template
}

# step > 1 thins overlapping windows (every step-th start year); max_tsl
# drops longer windows. The full record is always included.
windows_for <- function(d, lengths, step=1L, max_tsl=Inf) {
  years <- sort(unique(d$year))
  out <- list(list(start=min(years), end=max(years),
                   TSL=length(years), full=TRUE, years=years))
  for (L in sort(unique(lengths))) {
    if (L >= length(years) || L > max_tsl) next
    for (i in seq(1L, length(years)-L+1L, by=step)) {
      block <- years[i:(i+L-1L)]
      out[[length(out)+1L]] <- list(start=min(block),end=max(block),
                                   TSL=L,full=FALSE,years=block)
    }
  }
  out
}

# method: "mcmc", "laplace" or "pathfinder". sim=TRUE uses the cheaper
# SIM_* MCMC settings. Chains run in parallel only when not inside a worker.
fit_window <- function(d, seed, method="mcmc", sim=FALSE, init=NULL,
                       cache_file=NULL, parallel_chains=1L) {
  # Cache observed fits, but not Monte Carlo fits. Save only summaries.
  if (!is.null(cache_file) && file.exists(cache_file)) return(readRDS(cache_file))
  failed <- list(slope=NA_real_, ci_low=NA_real_, ci_high=NA_real_,
                 precision=NA_real_, certainty=NA_real_,
                 prob_positive=NA_real_, rhat=NA_real_, ess_bulk=NA_real_)
  tmp <- tempfile("cmdstan_")                  # deleted after extraction
  dir.create(tmp, recursive=TRUE, showWarnings=FALSE)
  on.exit(unlink(tmp, recursive=TRUE, force=TRUE), add=TRUE)
  model <- get_model()
  data <- make_stan_data(d)
  ans <- tryCatch({
    fit <- switch(method,
      mcmc = model$sample(data=data, seed=as.integer(seed),
               chains=if (sim) SIM_CHAINS else CHAINS,
               parallel_chains=parallel_chains,
               iter_warmup=if (sim) SIM_ITER_WARMUP else ITER_WARMUP,
               iter_sampling=if (sim) SIM_ITER_SAMPLING else ITER_SAMPLING,
               init=init, refresh=0, save_warmup=FALSE,
               output_dir=tmp, show_messages=FALSE),
      laplace = model$laplace(data=data, seed=as.integer(seed), init=init,
               draws=APPROX_DRAWS, refresh=0, output_dir=tmp,
               show_messages=FALSE),
      pathfinder = model$pathfinder(data=data, seed=as.integer(seed),
               init=init, draws=APPROX_DRAWS, refresh=0, output_dir=tmp,
               show_messages=FALSE),
      stop("Unknown fit method: ", method))
    b <- as.numeric(fit$draws(variables="beta_mu",format="draws_matrix")[,1])
    ci <- as.numeric(quantile(b,c(0.025,0.975)))
    ppos <- mean(b > 0)
    diag <- if (method == "mcmc") fit$summary(variables="beta_mu") else
            data.frame(rhat=NA_real_, ess_bulk=NA_real_)
    list(slope=mean(b), ci_low=ci[1],ci_high=ci[2],
         precision=1/diff(ci), certainty=max(ppos,1-ppos),
         prob_positive=ppos, rhat=diag$rhat[1],
         ess_bulk=diag$ess_bulk[1])
  }, error=function(e) {
    message("Fit failed (", method, ", seed ", seed, "): ", conditionMessage(e))
    failed
  })
  if (!is.null(cache_file) && is.finite(ans$slope)) saveRDS(ans, cache_file)
  ans
}

window_row <- function(w, result) {
  data.frame(TSL=w$TSL, start_year=w$start,
             end_year=w$end, calendar_span=w$end-w$start+1L,
             full=w$full, slope=result$slope,
             precision=result$precision,
             certainty=result$certainty,
             rhat=result$rhat, ess_bulk=result$ess_bulk)
}

# Sequential over windows (used inside a replicate worker).
run_one_dataset <- function(d, window_index, seed, method="mcmc", sim=FALSE,
                            init=NULL, cache_prefix=NULL) {
  rows <- vector("list", length(window_index))
  for (j in seq_along(window_index)) {
    w <- window_index[[j]]
    x <- d[d$year %in% w$years, , drop=FALSE]
    path <- if (is.null(cache_prefix)) NULL else
      paste0(cache_prefix, "_",w$start,"_",w$end,"_",w$TSL,".rds")
    result <- fit_window(x, seed+j, method=method, sim=sim, init=init,
                         cache_file=path)
    rows[[j]] <- window_row(w, result)
  }
  do.call(rbind,rows)
}

# Parallel over windows (used for the observed data, fitted once).
run_observed_parallel <- function(d, window_index, seed, init, cache_prefix,
                                  method="mcmc") {
  pc <- if (N_WORKERS > 1L) 1L else CHAINS
  rows <- future_lapply(seq_along(window_index), function(j) {
    w <- window_index[[j]]
    x <- d[d$year %in% w$years, , drop=FALSE]
    path <- if (is.null(cache_prefix)) NULL else
      paste0(cache_prefix, "_",w$start,"_",w$end,"_",w$TSL,".rds")
    window_row(w, fit_window(x, seed+j, method=method, sim=FALSE,
                             init=init, cache_file=path, parallel_chains=pc))
  }, future.seed=TRUE, future.chunk.size=1L,
     future.packages=c("cmdstanr","posterior"))
  do.call(rbind, rows)
}

# All windows of a given length are dependent. Average within a simulated
# record, then summarize across INDEPENDENT simulated records. Failed window
# fits (NA slope) are dropped and counted in n_failed.
metric_curve <- function(fitted, true_beta=NA_real_) {
  full <- fitted[fitted$full,]
  if (nrow(full) != 1L) stop("Exactly one full series is required")
  if (!is.finite(full$slope)) stop("Full-record fit failed")
  short <- fitted[!fitted$full, ,drop=FALSE]
  short$agree_full <- as.numeric(sign(short$slope)==sign(full$slope))
  short$agree_truth <- if (is.na(true_beta) || true_beta == 0) NA_real_
                       else as.numeric(sign(short$slope)==sign(true_beta))
  rows <- split(short,short$TSL)
  do.call(rbind,lapply(rows,function(z) {
    ok <- is.finite(z$slope)
    data.frame(TSL=z$TSL[1], n_windows=sum(ok), n_failed=sum(!ok),
               agreement_full=mean(z$agree_full, na.rm=TRUE),
               agreement_truth=if (all(is.na(z$agree_truth))) NA_real_
                               else mean(z$agree_truth,na.rm=TRUE),
               mean_precision=mean(z$precision, na.rm=TRUE),
               mean_certainty=mean(z$certainty, na.rm=TRUE),
               slope_variability=if (sum(ok)>1) sd(z$slope[ok]) else NA_real_,
               mean_abs_slope_difference=mean(abs(z$slope-full$slope), na.rm=TRUE),
               full_slope=full$slope, true_beta=true_beta)
  }))
}

first_sustained <- function(tsl, agreement, cutoff) {
  order_idx <- order(tsl)
  tsl <- tsl[order_idx]; agreement <- agreement[order_idx]
  if (length(tsl) == 0) return(NA_integer_)
  for (i in seq_along(tsl)) {
    if (all(is.finite(agreement[i:length(tsl)])) &&
        all(agreement[i:length(tsl)] >= cutoff)) return(as.integer(tsl[i]))
  }
  NA_integer_
}

# One simulated record: simulate, fit its windows, summarise, checkpoint.
# Runs inside a worker. Seeds depend only on (b, noise), so results are the
# same whether run sequentially or in parallel, and after a restart.
run_replicate <- function(b, taxon, noise, d, win_sim, full_draws, ckdir) {
  ckpt <- file.path(ckdir, sprintf("sim_%s_%s_%03d.rds", taxon, noise, b))
  if (file.exists(ckpt)) return(readRDS(ckpt))
  t0 <- proc.time()[["elapsed"]]
  noise_id <- match(noise, NOISE_ALL)
  set.seed(SEED + 100000L*b + 1000L*noise_id)
  res <- tryCatch({
    # Uniform sampling of joint posterior rows propagates uncertainty in
    # calibrated nuisance parameters and the underlying constant slope.
    selected <- full_draws[sample.int(nrow(full_draws),1),]
    sim_data <- simulate_counts(d,selected,noise,AR1_RHO)
    sim_fit <- run_one_dataset(sim_data, win_sim,
                               SEED+100000L*b+1000L*noise_id,
                               method=FIT_METHOD_SIM, sim=TRUE,
                               init=make_init(selected))
    curve <- metric_curve(sim_fit, attr(sim_data,"beta_true"))
    curve$taxon <- taxon; curve$noise <- noise; curve$replicate <- b
    thr <- data.frame(
      taxon=taxon,noise=noise,replicate=b,
      min_full_sustained=first_sustained(curve$TSL,curve$agreement_full,THRESHOLD),
      min_truth_sustained=first_sustained(curve$TSL,curve$agreement_truth,THRESHOLD),
      full_correct=sign(curve$full_slope[1])==sign(curve$true_beta[1]))
    secs <- proc.time()[["elapsed"]] - t0
    message(sprintf("Replicate %d (%s): %.1f min for %d fits (%.1f s/fit); %d failed fits",
                    b, noise, secs/60, length(win_sim), secs/length(win_sim),
                    sum(curve$n_failed)))
    list(curve=curve, threshold=thr, seconds=secs)
  }, error=function(e) {
    message("Replicate ", b, " (", noise, ") failed: ", conditionMessage(e))
    NULL
  })
  if (!is.null(res)) saveRDS(res, ckpt)
  res
}

# Null-tail probability: fraction of simulated records whose test statistic
# equals/exceeds the observed. Within-record window dependence is retained.
# This is a posterior-predictive / parametric simulation discrepancy measure,
# not a classical uniformly calibrated p-value (parameters are learned from
# the same observations). Don't claim it is an independent frequentist test.
compare_one <- function(obs, sims, taxon, noise) {
  s <- sims[sims$taxon==taxon & sims$noise==noise, ,drop=FALSE]
  if (!nrow(s)) return(NULL)
  out <- list()
  metrics <- c("agreement_full","mean_precision","mean_certainty",
               "slope_variability", "mean_abs_slope_difference")
  for (metric in metrics) {
    for (L in obs$TSL) {
      a <- obs[obs$TSL==L,metric]
      v <- s[s$TSL==L,metric]
      v <- v[is.finite(v)]
      if (!length(v)) next
      out[[length(out)+1L]] <- data.frame(
        taxon=taxon, noise=noise, TSL=L, metric=metric,
        observed=a, null_mean=mean(v),
        lower=unname(quantile(v,.025)), upper=unname(quantile(v,.975)),
        tail_greater=(1+sum(v >= a))/(length(v)+1),
        n_sim=length(v))
    }
  }
  do.call(rbind,out)
}

if (N_WORKERS > 1L) plan(multisession, workers=N_WORKERS) else plan(sequential)
message("Running with ", N_WORKERS, " worker(s); simulated fits use ", FIT_METHOD_SIM)

all_obs <- list(); all_sim <- list(); calib <- list(); thresholds <- list()
for (taxon in TAXA) {
  message("=== ",taxon," ===")
  d <- raw_data[raw_data$species==taxon, ,drop=FALSE]
  if (!nrow(d)) stop("Taxon missing from data: ", taxon)
  win <- windows_for(d,LENGTHS)
  win_sim <- windows_for(d, LENGTHS, step=SIM_WINDOW_STEP, max_tsl=SIM_MAX_TSL)
  full_draws <- load_draws(taxon)
  obs_init <- make_init(colMeans(full_draws))
  calib[[taxon]] <- data.frame(taxon=taxon,
      n_years=length(unique(d$year)), min_year=min(d$year),max_year=max(d$year),
      beta_mu_mean=mean(full_draws[,"beta_mu"]),
      sigma_mu_mean=mean(full_draws[,"sigma_mu"]),
      n_windows=length(win)-1L,
      n_sim_windows=length(win_sim)-1L,
      n_observations=nrow(d))
  message("Observed fits: ",length(win)," windows (including full record)")
  cachedir <- file.path(OUT_DIR, "observed_fit_cache",taxon)
  dir.create(cachedir,recursive=TRUE,showWarnings=FALSE)
  t_obs <- proc.time()[["elapsed"]]
  observed_fit <- run_observed_parallel(d, win, SEED+10L, init=obs_init,
                                        cache_prefix=file.path(cachedir,"observed"))
  t_obs <- proc.time()[["elapsed"]] - t_obs
  message(sprintf("Observed fits done in %.1f min (cached windows are reused on reruns); %d failed",
                  t_obs/60, sum(!is.finite(observed_fit$slope))))
  bad <- sum(observed_fit$rhat > 1.01 | observed_fit$ess_bulk < 400, na.rm=TRUE)
  if (bad) message("  ", bad, " observed windows have Rhat > 1.01 or bulk ESS < 400")
  write.csv(observed_fit,file.path(OUT_DIR,paste0(taxon,"_observed_fits.csv")),
            row.names=FALSE)
  obs <- metric_curve(observed_fit)
  obs$taxon <- taxon
  all_obs[[taxon]] <- obs

  # Check the fast approximation against MCMC on observed windows first.
  if (FIT_METHOD_SIM != "mcmc" && VALIDATE_APPROX) {
    pick <- win[unique(round(seq(1, length(win), length.out=min(N_VALIDATE, length(win)))))]
    approx_fit <- run_observed_parallel(d, pick, SEED+10L, init=obs_init,
                                        cache_prefix=NULL, method=FIT_METHOD_SIM)
    key <- paste(observed_fit$start_year, observed_fit$TSL)
    m <- observed_fit[match(paste(approx_fit$start_year, approx_fit$TSL), key), ]
    cmp <- data.frame(TSL=approx_fit$TSL, start_year=approx_fit$start_year,
                      slope_mcmc=m$slope, slope_approx=approx_fit$slope,
                      precision_mcmc=m$precision, precision_approx=approx_fit$precision)
    write.csv(cmp, file.path(OUT_DIR, paste0("approx_vs_mcmc_", taxon, ".csv")),
              row.names=FALSE)
    message(sprintf("%s vs MCMC: slope correlation %.3f, sign agreement %.2f",
                    FIT_METHOD_SIM,
                    cor(cmp$slope_mcmc, cmp$slope_approx, use="complete.obs"),
                    mean(sign(cmp$slope_mcmc)==sign(cmp$slope_approx), na.rm=TRUE)))
  }

  ckdir <- file.path(OUT_DIR, "sim_checkpoints", taxon)
  dir.create(ckdir, recursive=TRUE, showWarnings=FALSE)
  for (noise in NOISE) {
    message("Noise model: ",noise," (", N_SIM, " replicates x ",
            length(win_sim), " windows)")
    reps <- future_lapply(seq_len(N_SIM), run_replicate,
                          taxon=taxon, noise=noise, d=d, win_sim=win_sim,
                          full_draws=full_draws, ckdir=ckdir,
                          future.seed=TRUE, future.chunk.size=1L,
                          future.packages=c("cmdstanr","posterior"))
    reps <- Filter(Negate(is.null), reps)
    message("  Finished ", length(reps), "/", N_SIM, " replicates")
    # Timing from replicates fitted in this session (not loaded from checkpoints)
    secs <- unlist(lapply(reps, `[[`, "seconds"))
    if (length(secs)) {
      per_rep <- mean(secs)
      message(sprintf(paste0("  Timing: %.1f min per replicate, %.1f s per fit. ",
                             "Estimated time for 100 replicates on %d workers: %.1f h"),
                      per_rep/60, per_rep/length(win_sim), N_WORKERS,
                      100*per_rep/N_WORKERS/3600))
    }
    sim_curves <- do.call(rbind, lapply(reps, `[[`, "curve"))
    message(sprintf("  Simulated fits failed: %d of %d windows",
                    sum(sim_curves$n_failed),
                    sum(sim_curves$n_failed + sim_curves$n_windows)))
    all_sim    <- c(all_sim,    lapply(reps, `[[`, "curve"))
    thresholds <- c(thresholds, lapply(reps, `[[`, "threshold"))
  }
}
plan(sequential)
observed <- do.call(rbind,all_obs)
simulated <- do.call(rbind,all_sim)
calibration <- do.call(rbind,calib)
thresholds <- do.call(rbind,thresholds)
comparisons <- do.call(rbind,lapply(TAXA, function(taxon) {
  do.call(rbind,lapply(NOISE,function(noise)
    compare_one(observed[observed$taxon==taxon,],simulated,taxon,noise)))
}))
write.csv(calibration,file.path(OUT_DIR,"calibration.csv"),row.names=FALSE)
write.csv(observed,file.path(OUT_DIR,"observed_curves.csv"),row.names=FALSE)
write.csv(simulated,file.path(OUT_DIR,"simulated_curves.csv"),row.names=FALSE)
write.csv(comparisons,file.path(OUT_DIR,"observed_vs_null.csv"),row.names=FALSE)
write.csv(thresholds,file.path(OUT_DIR,"simulation_thresholds.csv"),row.names=FALSE)

# Plot observed curves vs pointwise null intervals; the intervals describe
# variation in complete simulated monitoring records, not independent windows.
# Null intervals only exist up to SIM_MAX_TSL.
metrics_plot <- c("agreement_full", "slope_variability", "mean_precision",
                  "mean_certainty", "mean_abs_slope_difference")
for (met in metrics_plot) {
  pdat <- comparisons[comparisons$metric==met,]
  p <- ggplot(pdat,aes(x=TSL)) +
    geom_ribbon(aes(ymin=lower,ymax=upper,fill=noise),alpha=.18) +
    geom_line(aes(y=null_mean,color=noise),linewidth=.8) +
    geom_point(aes(y=observed),color="black",size=1.5) +
    geom_line(aes(y=observed),color="black",linewidth=.9) +
    facet_wrap(~ taxon,scales="free_y") +
    labs(x="Time-series length (observed years)",y=met,
         title=paste("Observed vs constant-trend null:",met),
         subtitle="Black = observed; colors = null means; ribbons = pointwise 95% simulation intervals") +
    theme_classic(base_size=11)
  if (met %in% c("agreement_full","mean_certainty")) p <- p + coord_cartesian(ylim=c(0,1))
  ggsave(file.path(OUT_DIR,paste0("compare_",met,".png")),p,
         width=9,height=5,dpi=220)
}

# One pre-specified GLOBAL discrepancy summarizes the short-window region,
# rather than interpreting separate pointwise intervals as multiple tests.
# SHORT_TSL_MAX is set in the user settings above.
summary_stat <- function(curve, metric, min_L=5L,max_L=15L) {
  z <- curve[curve$TSL>=min_L & curve$TSL<=max_L,metric]
  if (length(z)==0 || any(!is.finite(z))) return(NA_real_)
  mean(z)
}
global_results <- list()
for (taxon in TAXA) for (noise in NOISE) {
  o <- observed[observed$taxon==taxon,]
  s <- simulated[simulated$taxon==taxon & simulated$noise==noise,]
  for (met in c("slope_variability","mean_abs_slope_difference",
                "agreement_full")) {
    os <- summary_stat(o,met,max_L=SHORT_TSL_MAX)
    byrep <- split(s,s$replicate)
    vs <- vapply(byrep,summary_stat,numeric(1),metric=met,max_L=SHORT_TSL_MAX)
    vs <- vs[is.finite(vs)]
    global_results[[length(global_results)+1L]] <- data.frame(
      taxon=taxon,noise=noise,metric=met,observed=os,
      null_mean=if (length(vs)) mean(vs) else NA_real_,
      tail_high=if (length(vs)) (1+sum(vs>=os))/(length(vs)+1) else NA_real_,
      tail_low=if (length(vs)) (1+sum(vs<=os))/(length(vs)+1) else NA_real_,
      n_sim=length(vs))
  }
}
write.csv(do.call(rbind,global_results),
          file.path(OUT_DIR,"global_short_window_checks.csv"),row.names=FALSE)

message("Done. Results saved to ",normalizePath(OUT_DIR))
message("IMPORTANT: inspect MCMC diagnostics and fit failures (n_failed) before interpreting results.")
