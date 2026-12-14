# ============================================================================
# ZACKENBERG ARTHROPODS: DATA-CALIBRATED CONSTANT-TREND NULL SIMULATIONS
# ============================================================================
# Purpose: Is window-to-window variation in estimated phenological trends
# larger than expected under a CONSTANT underlying trend with stationary
# year-to-year variation, given this taxon's sampling design and observation
# process? Separately, how much does using the overlapping full record as a
# reference change directional agreement relative to known simulated truth?
#
# Data: arth_datA.csv, arth_phen2.stan, phenology_<taxon>.rds (original full fit)
# Requirements: R, cmdstanr, posterior, ggplot2; CmdStan installed.
# Important: some saved CmdStanR fit objects require their original CSV files.
# If loading a full fit fails, run export_arthropod_draws.R on the original
# machine, then set DRAW_DIR to the directory containing draws_<taxon>.rds.
#
# CAUTION: the null uses parameters calibrated with the observed data. This
# is a PARAMETRIC MODEL-CHECK / sensitivity analysis, not a fully independent
# test of causal biological nonstationarity. The model's stationary annual
# peak deviations are regenerated each replicate, while slope is constant.
# ============================================================================

suppressPackageStartupMessages({
  library(cmdstanr)
  library(posterior)
  library(ggplot2)
})

# -------- User settings ------------------------------------------------------
DATA_CSV  <- "C:\\pdumandanSLU\\PatD-SLU\\SLU\\phenology-project\\ZackPhen\\datacal_simulation\\arth_datA.csv"
STAN_FILE <- "C:\\pdumandanSLU\\PatD-SLU\\SLU\\phenology-project\\ZackPhen\\datacal_simulation\\arth_phen2.stan"
FIT_DIR   <- "C:\\pdumandanSLU\\PatD-SLU\\SLU\\phenology-project\\ZackPhen\\datacal_simulation\\arth_models\\models"                     # phenology_Muscidae.rds etc.
DRAW_DIR  <- "."                     # optional draws_Muscidae.rds etc.
OUT_DIR   <- "calibrated_null_results"
TAXA      <- c("Muscidae")           # pilot; expand to all taxa after checking
N_SIM     <- 5L                      # FIRST TEST RUN: restore to 200L afterwards
LENGTHS   <- c(5L, 10L, 15L)         # FIRST TEST RUN: restore to 5L:28L afterwards
NOISE     <- c("iid", "ar1")        # stationary annual peak deviations
AR1_RHO   <- 0.5                     # prespecified sensitivity, not fitted
THRESHOLD <- 0.80
SEED      <- 20261207L
# Sampling settings: increase for manuscript analyses after convergence checks
CHAINS <- 2L
ITER_WARMUP <- 250L
ITER_SAMPLING <- 500L
PARALLEL_CHAINS <- 2L
# Fit observed windows once, then simulate and fit identical windows.
# Heavy computational cost: (N_SIM * models + 1 observed) * many windows.
# Each year window uses observed-year order (matching make_sliding_windows).
# If your study defines TSL by consecutive CALENDAR years, change this.
# ---------------------------------------------------------------------------

set.seed(SEED)
dir.create(OUT_DIR, showWarnings=FALSE, recursive=TRUE)
stopifnot(file.exists(DATA_CSV), file.exists(STAN_FILE),
          N_SIM >= 1L, THRESHOLD > 0, THRESHOLD < 1,
          abs(AR1_RHO) < 1)

raw_data <- read.csv(DATA_CSV, stringsAsFactors=FALSE, check.names=FALSE)
required <- c("HoyeTaxon", "Year", "DOY", "DOYs", "plot_id", "TrapDays", "TotalCatch1")
if (!all(required %in% names(raw_data))) {
  stop("Missing columns: ", paste(setdiff(required, names(raw_data)), collapse=", "))
}
raw_data$Year <- as.integer(raw_data$Year)
raw_data$TotalCatch1 <- as.integer(raw_data$TotalCatch1)
raw_data <- raw_data[order(raw_data$HoyeTaxon, raw_data$Year, raw_data$DOY), ]
if (anyNA(raw_data[,required])) stop("Missing values in required columns")
if (any(!is.finite(raw_data$DOYs)) || any(raw_data$TrapDays <= 0) ||
    any(raw_data$TotalCatch1 < 0)) stop("Unexpected DOYs, TrapDays, or counts")
GLOBAL_DOY_SD   <- sd(raw_data$DOY)
GLOBAL_DOY_MEAN <- mean(raw_data$DOY)

stan_model <- cmdstan_model(STAN_FILE)

load_draws <- function(taxon) {
  exported <- file.path(DRAW_DIR, paste0("draws_", taxon, ".rds"))
  if (file.exists(exported)) {
    out <- as.matrix(readRDS(exported))
  } else {
    path <- file.path(FIT_DIR, paste0("phenology_", taxon, ".rds"))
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
  need <- c("alpha", "phi", "sigma_year", "mu_bar", "beta_mu", "sigma_mu",
            "width_bar", "sigma_width")
  if (!all(need %in% colnames(out)))
    stop("Missing draw columns: ", paste(setdiff(need,colnames(out)),collapse=", "))
  out
}

# Match chronological year IDs and plot IDs. DOYs is kept on the originally
# standardized global scale, as in the fitted Stan model.
make_stan_data <- function(d) {
  years <- sort(unique(d$Year))
  plots <- sort(unique(d$plot_id))
  stopifnot(length(years) >= 5L)
  list(N=nrow(d), Nplots=length(plots), Nyr=length(years),
       DOY_sd=GLOBAL_DOY_SD, DOY_mean=GLOBAL_DOY_MEAN,
       plot_id=as.integer(match(d$plot_id, plots)),
       year_id=as.integer(match(d$Year, years)),
       year=as.integer(d$Year),
       y=as.integer(d$TotalCatch1), obs_days=as.numeric(d$TrapDays),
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
    years <- sort(unique(template$Year))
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
  # width_raw is constrained positive in arth_phen2.stan, with Normal(0,1)
  # prior, so use a half-normal replicate and the same transformation.
  width <- param(one_draw,"width_bar") +
           param(one_draw,"sigma_width")*abs(rnorm(nyr))
  plot_alpha <- param_vec(one_draw,"u_plot",nplot)
  plot_mu <- param_vec(one_draw,"u_plot_mu",nplot)
  eta <- alpha_y[sd$year_id] + plot_alpha[sd$plot_id] -
    ((sd$DOYs - (mu[sd$year_id] + plot_mu[sd$plot_id])) /
       width[sd$year_id])^2 + log(sd$obs_days)
  mu_counts <- exp(pmin(eta, 650))
  if (any(!is.finite(mu_counts))) stop("Nonfinite simulated counts")
  template$TotalCatch1 <- rnbinom(nrow(template),
                                  mu=mu_counts, size=param(one_draw,"phi"))
  attr(template,"beta_true") <- param(one_draw,"beta_mu")
  template
}

windows_for <- function(d, lengths) {
  years <- sort(unique(d$Year))
  out <- list(list(start=min(years), end=max(years),
                   TSL=length(years), full=TRUE, years=years))
  for (L in sort(unique(lengths))) {
    if (L >= length(years)) next
    for (i in seq_len(length(years)-L+1L)) {
      block <- years[i:(i+L-1L)]
      out[[length(out)+1L]] <- list(start=min(block),end=max(block),
                                   TSL=L,full=FALSE,years=block)
    }
  }
  out
}

fit_window <- function(d, seed, cache_file=NULL) {
  # Cache observed fits, but not Monte Carlo fits. Save only summaries.
  if (!is.null(cache_file) && file.exists(cache_file)) return(readRDS(cache_file))
  fit <- stan_model$sample(data=make_stan_data(d),
           seed=as.integer(seed), chains=CHAINS,
           parallel_chains=PARALLEL_CHAINS,
           iter_warmup=ITER_WARMUP, iter_sampling=ITER_SAMPLING,
           refresh=0, save_warmup=FALSE)
  b <- as.numeric(fit$draws(variables="beta_mu",format="draws_matrix")[,1])
  ci <- as.numeric(quantile(b,c(0.025,0.975)))
  ppos <- mean(b > 0)
  diag <- fit$summary(variables="beta_mu")
  ans <- list(slope=mean(b), ci_low=ci[1],ci_high=ci[2],
              precision=1/diff(ci), certainty=max(ppos,1-ppos),
              prob_positive=ppos, rhat=diag$rhat[1],
              ess_bulk=diag$ess_bulk[1])
  if (!is.null(cache_file)) saveRDS(ans, cache_file)
  ans
}

run_one_dataset <- function(d, window_index, seed, cache_prefix=NULL) {
  rows <- vector("list", length(window_index))
  for (j in seq_along(window_index)) {
    w <- window_index[[j]]
    x <- d[d$Year %in% w$years, , drop=FALSE]
    path <- if (is.null(cache_prefix)) NULL else
      paste0(cache_prefix, "_",w$start,"_",w$end,"_",w$TSL,".rds")
    result <- fit_window(x, seed+j, cache_file=path)
    rows[[j]] <- data.frame(TSL=w$TSL, start_year=w$start,
                            end_year=w$end, calendar_span=w$end-w$start+1L,
                            full=w$full, slope=result$slope,
                            precision=result$precision,
                            certainty=result$certainty,
                            rhat=result$rhat, ess_bulk=result$ess_bulk)
  }
  do.call(rbind,rows)
}

# All windows of a given length are dependent. Average within a simulated
# record, then summarize across INDEPENDENT simulated records.
metric_curve <- function(fitted, true_beta=NA_real_) {
  full <- fitted[fitted$full,]
  if (nrow(full) != 1L) stop("Exactly one full series is required")
  short <- fitted[!fitted$full, ,drop=FALSE]
  short$agree_full <- as.numeric(sign(short$slope)==sign(full$slope))
  short$agree_truth <- if (is.na(true_beta) || true_beta == 0) NA_real_
                       else as.numeric(sign(short$slope)==sign(true_beta))
  rows <- split(short,short$TSL)
  do.call(rbind,lapply(rows,function(z) {
    data.frame(TSL=z$TSL[1], n_windows=nrow(z),
               agreement_full=mean(z$agree_full),
               agreement_truth=if (all(is.na(z$agree_truth))) NA_real_
                               else mean(z$agree_truth,na.rm=TRUE),
               mean_precision=mean(z$precision),
               mean_certainty=mean(z$certainty),
               slope_variability=if (nrow(z)>1) sd(z$slope) else NA_real_,
               mean_abs_slope_difference=mean(abs(z$slope-full$slope)),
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

all_obs <- list(); all_sim <- list(); calib <- list(); thresholds <- list()
for (taxon in TAXA) {
  message("=== ",taxon," ===")
  d <- raw_data[raw_data$HoyeTaxon==taxon, ,drop=FALSE]
  if (!nrow(d)) stop("Taxon missing from data: ", taxon)
  win <- windows_for(d,LENGTHS)
  full_draws <- load_draws(taxon)
  calib[[taxon]] <- data.frame(taxon=taxon,
      n_years=length(unique(d$Year)), min_year=min(d$Year),max_year=max(d$Year),
      beta_mu_mean=mean(full_draws[,"beta_mu"]),
      sigma_mu_mean=mean(full_draws[,"sigma_mu"]),
      n_windows=length(win)-1L,
      n_observations=nrow(d))
  message("Observed fits: ",length(win)," windows (including full record)")
  cachedir <- file.path(OUT_DIR, "observed_fit_cache",taxon)
  dir.create(cachedir,recursive=TRUE,showWarnings=FALSE)
  observed_fit <- run_one_dataset(d,win,SEED+10L,
                                 cache_prefix=file.path(cachedir,"observed"))
  write.csv(observed_fit,file.path(OUT_DIR,paste0(taxon,"_observed_fits.csv")),
            row.names=FALSE)
  obs <- metric_curve(observed_fit)
  obs$taxon <- taxon
  all_obs[[taxon]] <- obs

  for (noise in NOISE) {
    message("Noise model: ",noise)
    for (b in seq_len(N_SIM)) {
      # Uniform sampling of joint posterior rows propagates uncertainty in
      # calibrated nuisance parameters and the underlying constant slope.
      selected <- full_draws[sample.int(nrow(full_draws),1),]
      sim_data <- simulate_counts(d,selected,noise,AR1_RHO)
      sim_fit <- run_one_dataset(sim_data,win,SEED+100000L*b+1000L*match(noise,NOISE))
      curve <- metric_curve(sim_fit, attr(sim_data,"beta_true"))
      curve$taxon <- taxon; curve$noise <- noise; curve$replicate <- b
      all_sim[[length(all_sim)+1L]] <- curve
      thresholds[[length(thresholds)+1L]] <- data.frame(
        taxon=taxon,noise=noise,replicate=b,
        min_full_sustained=first_sustained(curve$TSL,curve$agreement_full,THRESHOLD),
        min_truth_sustained=first_sustained(curve$TSL,curve$agreement_truth,THRESHOLD),
        full_correct=sign(curve$full_slope[1])==sign(curve$true_beta[1]))
      message("  Finished replicate ",b,"/",N_SIM)
    }
  }
}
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
# Choose the maximum TSL BEFORE inspecting the null comparison.
SHORT_TSL_MAX <- 15L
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
message("IMPORTANT: inspect MCMC diagnostics and fit failures before interpreting results.")
