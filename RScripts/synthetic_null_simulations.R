# ============================================================================
# PHENOLOGY: FULLY SYNTHETIC NULL-MODEL SENSITIVITY ANALYSIS
# ============================================================================
# WHY THIS SCRIPT EXISTS (reviewer concerns)
#   (a) Precision rising with series length, and short windows disagreeing
#       with each other, are expected statistically: a CONSTANT trend plus
#       random year-to-year noise produces both. Without a null model we
#       cannot separate biology from sampling arithmetic.
#   (b) Each window is compared with a full-series slope estimated from the
#       SAME data. Long windows share most of their years with that reference,
#       so they agree with it partly by construction.
#
# WHAT IT DOES
#   1. Simulates 1,000 independent 29-year records (1996-2024) per scenario.
#      In every record the true trend is CONSTANT; only random annual
#      variation differs between years.
#   2. Runs EVERY combination (full factorial, 3 x 3 x 2 = 18 scenarios) of
#        trend strength:   0 (no trend), -0.3 (weak), -0.6 (strong) days/year
#        variability (SD): 3 (low), 5 (medium), 7 (high) days
#        autocorrelation:  0 (independent years), 0.6 (lag-one AR(1))
#      The 0 d/yr, independent-years scenarios are the fully stationary null.
#      The five scenarios named in the Methods are all included in this grid.
#   3. Cuts every record into every run of consecutive years 5-28 years long
#      (the same sliding windows used on the real data) and fits a straight
#      line to each window.
#   4. Computes the same trend metrics as the real analysis:
#        precision   = 1 / width of the 95% CI of the window slope
#        certainty   = probability that the slope sign is right, max(P>0, P<0)
#        directionality = share of windows whose slope sign matches a reference
#   5. Answers concern (b) by measuring directionality against THREE
#      references:
#        - the full-record slope of the SAME record (what we did with real data;
#          overlaps the windows),
#        - the full-record slope of a SECOND, independent record simulated
#          under the same scenario (no shared years, so no agreement by
#          construction),
#        - the KNOWN true slope (only possible in a simulation).
#      The gap between the first and the other two = agreement created by
#      overlap alone.
#   6. Answers "did the trend change over time?" by counting windows whose
#      95% CI excludes the true (constant) slope, and windows that show a
#      'significant' trend in the wrong direction. Under a constant trend
#      these should be ~5%; anything more is noise that LOOKS like change.
#   7. Summarises every metric across the 1,000 independent records
#      (mean and 2.5-97.5% range). Overlapping windows within one record are
#      never treated as independent.
#
# REQUIREMENTS: base R for all calculations; ggplot2 only for figures.
# No Zackenberg data, Stan model or fit files are needed.
# NOTE: these are illustrative null expectations, NOT a test of the
# observed Zackenberg trends (that needs a data-calibrated null).
#
# KEY TERMS
#   record    = one simulated 29-year series
#   window    = a run of consecutive years inside a record
#   TSL       = time-series length = number of years in a window (5-28)
#   scenario  = one combination of true slope (beta), noise SD (sigma) and
#               lag-one autocorrelation (rho)
#   replicate = one independent record simulated under a scenario
# ============================================================================

# ------------------------- 0. USER SETTINGS ---------------------------------
set.seed(20261119) # makes the whole run reproducible

N_YEARS <- 29L                                         # years per record
CALENDAR_YEARS <- seq.int(1996L, length.out = N_YEARS) # 1996, 1997, ..., 2024
# Window lengths analysed. 29 is excluded: a 29-year window IS the full
# record, so it would agree with itself 100% by definition.
WINDOW_LENGTHS <- 5L:(N_YEARS - 1L)

# Independent simulated 29-year records per scenario (as stated in Methods).
N_REPLICATES <- 1000L

# Scenario grid. EVERY combination of the three factors below is simulated
# (3 trends x 3 SDs x 2 autocorrelation levels = 18 scenarios). In every
# scenario the true rate of phenological change is CONSTANT for all 29 years.
# These values are deliberately illustrative, NOT taken from observed data.
TRENDS    <- c(0, -0.3, -0.6)   # beta: true trend (days/year); 0 = no-trend control
NOISE_SD  <- c(3, 5, 7)         # sigma: SD of annual variation (days): low/medium/high
AR1_RHO   <- c(0, 0.6)          # rho: lag-one autocorrelation of annual deviations

SCENARIOS <- expand.grid(beta = TRENDS, sigma = NOISE_SD, rho = AR1_RHO,
                         KEEP.OUT.ATTRS = FALSE)
# Readable labels used in tables and figure panels.
SCENARIOS$trend_label <- factor(SCENARIOS$beta, levels = TRENDS,
  labels = c('No trend (0 d/yr)', 'Weak trend (-0.3 d/yr)',
             'Strong trend (-0.6 d/yr)'))
SCENARIOS$variability_label <- factor(SCENARIOS$sigma, levels = NOISE_SD,
  labels = c('Low variability (SD 3)', 'Medium variability (SD 5)',
             'High variability (SD 7)'))
SCENARIOS$ar_label <- factor(SCENARIOS$rho, levels = AR1_RHO,
  labels = c('Independent years', 'Autocorrelated (AR1 0.6)'))
SCENARIOS$label <- sprintf('%s d/yr, SD %s, AR1 %s',
                           SCENARIOS$beta, SCENARIOS$sigma, SCENARIOS$rho)

# Agreement levels used to define a "minimum TSL" in section 6
# (0.80 = at least 80% of windows share the reference slope sign).
AGREEMENT_CUTOFFS <- c(0.80, 0.90, 0.95)
# Window lengths treated as "short" in the summary in section 7b. Fixed in
# advance to avoid choosing a range after seeing the results.
SHORT_TSL_RANGE <- 5:15
# Section 7a reports how often the overlapping full-record reference inflates
# agreement by more than this (0.10 = 10 percentage points).
MEANINGFUL_INFLATION <- 0.10

# All CSVs and PNGs are written here (relative to the working directory).
OUTPUT_DIR <- 'synthetic_null_results'
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Stop early if any setting above is impossible.
stopifnot(N_YEARS >= 6, length(WINDOW_LENGTHS) > 0,
          all(WINDOW_LENGTHS >= 4), all(WINDOW_LENGTHS < N_YEARS),
          all(SCENARIOS$sigma > 0), all(abs(SCENARIOS$rho) < 1),
          !anyDuplicated(SCENARIOS$label),
          all(AGREEMENT_CUTOFFS > 0 & AGREEMENT_CUTOFFS <= 1))

# ------------------------- 1. SIMULATION MODEL -------------------------------
# Each record is a straight line plus random annual variation:
#   y(t)       = peak_day + beta * (t - mean(t)) + epsilon(t)
#   epsilon(t) = rho * epsilon(t-1) + eta(t)            (AR(1) variation)
#   eta(t) ~ N(0, sigma^2 * (1-rho^2));  epsilon(1) ~ N(0, sigma^2)
# Scaling the fresh shock eta by sqrt(1 - rho^2) keeps the annual variation
# STATIONARY with SD = sigma, so adding autocorrelation does not change the
# overall amount of variation, only how it clusters in time.
# beta is the same for all 29 years: any difference in trend between windows
# comes from the random variation alone.

# Simulate one record.
#   years    = calendar years
#   beta     = true trend (days/year)
#   sigma    = SD of annual variation (days)
#   rho      = lag-one autocorrelation (0 = independent years)
#   peak_day = average day of year (only shifts the line up or down)
# Returns a data.frame with columns year and peak_day.
simulate_record <- function(years, beta, sigma, rho, peak_day = 180) {
  n <- length(years)
  error <- numeric(n)
  error[1] <- rnorm(1L, sd = sigma)              # first year: full SD
  for (j in 2:n) {
    error[j] <- rho * error[j-1L] +              # carry over part of last year's deviation
      rnorm(1L, sd = sigma * sqrt(1 - rho^2))    # plus a fresh random shock
  }
  # true constant trend + annual variation
  data.frame(year = years,
             peak_day = peak_day + beta * (years - mean(years)) + error)
}

# ----------------------- 2. PRECOMPUTE ALL WINDOWS ---------------------------
# 2a. List every window once. Windows are the same for every record, so they
#     are built here and reused. They are runs of consecutive calendar years,
#     exactly like the real sliding-window analysis, and they overlap heavily
#     (1996-2000 and 1997-2001 share 4 years). That overlap is intended.
#     One row per window:
#       TSL         = window length
#       first, last = position of its first and last year (1 to 29)
#     TSL 5-28 gives 324 windows per record.
window_grid <- do.call(rbind, lapply(WINDOW_LENGTHS, function(L) {
  s <- seq_len(N_YEARS - L + 1L)       # every possible start position
  data.frame(TSL = L, first = s, last = s + L - 1L)
}))
N_WINDOWS <- nrow(window_grid)
window_grid$start_year <- CALENDAR_YEARS[window_grid$first]
window_grid$end_year <- CALENDAR_YEARS[window_grid$last]

# 2b. Precompute the parts of the regression that depend only on the years
#     (x), not on the simulated values (y); they are the same for every record.
#     Trick: with a cumulative sum 'cum', the sum over any window is
#     cum[last + 1] - cum[first] (the leading 0 handles first = 1).
#     Sxx = sum of squared deviations of x within a window (slope denominator).
# IMPORTANT: These standard slope SEs ASSUME independent residuals, even in
# AR(1) simulation scenarios. This deliberate sensitivity design demonstrates
# the effect of unmodeled autocorrelation on naive trend reliability; its
# 95% CI and 'certainty' should NOT be called AR(1)-corrected inference.
x <- CALENDAR_YEARS - mean(CALENDAR_YEARS)    # centred years
Sx_cum <- c(0, cumsum(x))
Sxx_cum <- c(0, cumsum(x*x))
window_grid$sum_x <- Sx_cum[window_grid$last + 1L] - Sx_cum[window_grid$first]
window_grid$sum_x2 <- Sxx_cum[window_grid$last + 1L] - Sxx_cum[window_grid$first]
window_grid$Sxx <- window_grid$sum_x2 - window_grid$sum_x^2 / window_grid$TSL
stopifnot(all(window_grid$Sxx > 0))

# 2c. Fit a straight line (peak_day ~ year) to EVERY window of one record at
#     once. These closed-form least-squares formulas give exactly the same
#     slope and 95% CI as lm(peak_day ~ year), but avoid ~1.6 million lm() calls.
#     Input:  y = the 29 simulated values of one record.
#     Output: one row per window with
#       slope       = estimated trend (days/year)
#       ci_half     = half-width of its 95% CI
#       precision   = 1 / full CI width (higher = tighter)
#       Pr_positive = probability the true slope is > 0 (t distribution)
#       certainty   = max(Pr_positive, 1 - Pr_positive): 0.5 = sign is a coin
#                     flip, 1 = sign is certain. Same definition as the real
#                     analysis, which uses posterior draws instead.
fit_all_windows <- function(y, wg = window_grid) {
  stopifnot(length(y) == N_YEARS)
  # cumulative sums of y, y^2 and x*y (same trick as for x above)
  cy <- c(0, cumsum(y))
  cy2 <- c(0, cumsum(y*y))
  cxy <- c(0, cumsum(x*y))
  L <- wg$TSL
  # sums within each window
  sum_y <- cy[wg$last+1L] - cy[wg$first]
  sum_y2 <- cy2[wg$last+1L] - cy2[wg$first]
  sum_xy <- cxy[wg$last+1L] - cxy[wg$first]
  # centred cross-products within each window
  Sxy <- sum_xy - wg$sum_x * sum_y / L
  Syy <- pmax(0, sum_y2 - sum_y^2 / L)        # pmax guards against rounding below 0
  beta_hat <- Sxy / wg$Sxx                     # least-squares slope
  SSE <- pmax(0, Syy - Sxy^2 / wg$Sxx)         # residual sum of squares
  df <- L - 2L                                 # residual degrees of freedom
  se_beta <- sqrt(SSE / df / wg$Sxx)           # standard error of the slope
  # Use the t distribution to quantify evidence for the slope sign.
  # Under iid normal residuals and the usual noninformative regression prior,
  # this is the posterior Pr(beta > 0). Under AR(1) it is a *naive* estimate.
  Pr_positive <- pt(beta_hat / pmax(se_beta, 1e-12), df = df)
  CI_width <- 2 * qt(0.975, df = df) * se_beta # full width of the 95% CI
  data.frame(TSL = L, start_year = wg$start_year,
             end_year = wg$end_year, slope = beta_hat,
             ci_half = CI_width / 2,
             precision = 1 / pmax(CI_width, 1e-12),
             certainty = pmax(Pr_positive, 1 - Pr_positive),
             Pr_positive = Pr_positive)
}

# 2d. Same least-squares slope for the ENTIRE 29-year record. This is the
#     "full-record reference" the windows are compared with, as in the real
#     analysis.
fit_full_record <- function(y) {
  x_centered <- x - mean(x)
  y_centered <- y - mean(y)
  sum(x_centered * y_centered) / sum(x_centered^2)
}

# -------------------- 3. METRICS WITHIN EACH REPLICATE -----------------------
# For ONE simulated record:
#   1. Fit every window (section 2c).
#   2. Score each window 1/0 against the references and the 'apparent
#      change' checks below.
#   3. Average those scores within each TSL, so each record gives one row
#      per TSL (24 rows for TSL 5-28).
#
# Arguments:
#   rec              = the simulated record (from simulate_record)
#   true_beta        = the known constant trend used to simulate it
#   scenario_id, replicate_id = labels carried into the output
#   indep_full_slope = full-record slope of a SECOND, independently simulated
#                      record under the same scenario. It shares NO years
#                      with 'rec', so agreement with it cannot be inflated by
#                      overlap (reviewer concern b).
#
# Output columns (one row per record x TSL):
#   n_windows             = number of windows of that length (29 - TSL + 1)
#   agreement_full        = share of windows whose slope sign matches the
#                           full-record sign of the SAME record (overlapping)
#   agreement_independent = share matching the full-record sign of an
#                           INDEPENDENT record (no overlap)
#   agreement_truth       = share matching the TRUE sign (NA when beta = 0,
#                           because a zero trend has no sign)
#   difference_full_minus_truth = agreement_full - agreement_truth; > 0 means
#                           the overlapping reference makes windows look more
#                           consistent than they really are
#   slope_instability     = SD of the window slopes (days/year)
#   mean_precision        = mean 1 / CI width across windows
#   mean_certainty        = mean directional certainty across windows
#   apparent_change       = share of windows whose 95% CI excludes the true
#                           slope (should be ~5% under a constant trend)
#   spurious_significant  = share of windows with a 'significant' slope in
#                           the WRONG direction (any significant slope if beta = 0)
#   full_correct          = 1 if the full-record sign is right (NA if beta = 0)
#   full_slope            = the full-record slope itself
analyse_record <- function(rec, true_beta, scenario_id, replicate_id,
                           indep_full_slope) {
  full_slope <- fit_full_record(rec$peak_day)
  full_sign <- sign(full_slope)
  true_sign <- sign(true_beta)
  fits <- fit_all_windows(rec$peak_day)

  # 1/0 per window: does the window's slope sign match each reference?
  fits$agree_full <- as.numeric(sign(fits$slope) == full_sign)
  fits$agree_indep <- as.numeric(sign(fits$slope) == sign(indep_full_slope))
  fits$agree_truth <- if (true_sign == 0) NA_real_ else
    as.numeric(sign(fits$slope) == true_sign)
  # Apparent change in trend: the window's 95% CI EXCLUDES the true constant
  # trend, so on its own the window would suggest a different rate of change
  # (nominally 5% if residuals are independent). Defined for beta = 0 too.
  fits$excludes_truth <- as.numeric(abs(fits$slope - true_beta) > fits$ci_half)
  # Spurious 'significant' trend in the WRONG direction: 95% CI excludes 0 and
  # the sign is opposite to the true sign. For beta = 0, any CI excluding 0.
  ci_excl_0 <- abs(fits$slope) > fits$ci_half
  fits$sig_wrong <- if (true_sign == 0) as.numeric(ci_excl_0) else
    as.numeric(ci_excl_0 & sign(fits$slope) == -true_sign)

  # Average the 1/0 scores (and other metrics) within each TSL.
  out <- lapply(split(fits, fits$TSL), function(z) {
    data.frame(scenario_id = scenario_id, replicate = replicate_id,
               TSL = z$TSL[1], n_windows = nrow(z),
               agreement_full = mean(z$agree_full),
               agreement_independent = mean(z$agree_indep),
               agreement_truth = if (true_sign == 0) NA_real_ else
                 mean(z$agree_truth),
               # This is the within-record difference, NOT its absolute value.
               difference_full_minus_truth = if (true_sign == 0) NA_real_ else
                 mean(z$agree_full - z$agree_truth),
               # SD of estimated slopes among ALL starting windows of length L.
               slope_instability = if (nrow(z) > 1L) sd(z$slope) else NA_real_,
               mean_precision = mean(z$precision),
               mean_certainty = mean(z$certainty),
               apparent_change = mean(z$excludes_truth),
               spurious_significant = mean(z$sig_wrong),
               full_correct = if (true_sign == 0) NA_real_ else
                 as.numeric(full_sign == true_sign),
               full_slope = full_slope)
  })
  do.call(rbind, out)
}

# ------------------------- 4. RUN ALL SCENARIOS -----------------------------
# One row per scenario, with an ID and a descriptive signal-to-noise
# index = SD of the true trend line over 29 years / SD of annual variation.
scenarios <- SCENARIOS
scenarios$scenario_id <- seq_len(nrow(scenarios))
scenarios$signal_to_noise <- abs(scenarios$beta) * sd(CALENDAR_YEARS) /
                             scenarios$sigma
# Signal-to-noise is a dimensionless descriptive index; note it does not
# account for AR(1), which is represented separately by rho.

message('Scenarios: ', nrow(scenarios),
        ' | independent records/scenario: ', N_REPLICATES,
        ' | windows/record: ', N_WINDOWS)

# For each scenario, simulate N_REPLICATES records. Each record is paired with
# a second independent record whose full-record slope is the no-overlap
# reference. Results go into a preallocated list (faster than growing a
# data.frame) and are stacked at the end.
results <- vector('list', nrow(scenarios) * N_REPLICATES)
i <- 0L
for (s in seq_len(nrow(scenarios))) {
  sc <- scenarios[s, ]
  message(sprintf('Scenario %d/%d: beta=%s, sigma=%s, rho=%s',
                  s, nrow(scenarios), sc$beta, sc$sigma, sc$rho))
  for (b in seq_len(N_REPLICATES)) {
    rec <- simulate_record(CALENDAR_YEARS, sc$beta, sc$sigma, sc$rho)
    indep <- simulate_record(CALENDAR_YEARS, sc$beta, sc$sigma, sc$rho)
    i <- i + 1L
    results[[i]] <- analyse_record(rec, sc$beta, sc$scenario_id, b,
                                   fit_full_record(indep$peak_day))
  }
}
# replicates: one row per scenario x record x TSL
replicates <- do.call(rbind, results)
row.names(replicates) <- NULL

# ----------------------- 5. SIMULATION ENVELOPES ----------------------------
# For each scenario x TSL x metric: the mean and the 2.5% and 97.5% quantiles
# across the 1,000 independent records. These are the null "envelopes" drawn
# in the figures: the range of values a CONSTANT trend produces by chance.
# Critically, quantiles are taken across independent RECORDS. Overlapping
# windows are never treated as independent Monte Carlo replicates.
metrics <- c('agreement_full', 'agreement_truth', 'agreement_independent',
             'difference_full_minus_truth', 'slope_instability',
             'mean_precision', 'mean_certainty',
             'apparent_change', 'spurious_significant')
# Mean and central 95% range of a vector, ignoring NA/Inf. Returns NA for all
# three when nothing is left (e.g. agreement_truth when beta = 0).
q_summarise <- function(v) {
  v <- v[is.finite(v)]
  if (!length(v)) return(c(mean=NA_real_,lo=NA_real_,hi=NA_real_))
  c(mean=mean(v), lo=unname(quantile(v,0.025)),
    hi=unname(quantile(v,0.975)))
}

# Split by scenario x TSL; within each group, summarise every metric.
splits <- split(replicates, interaction(replicates$scenario_id,
                                        replicates$TSL, drop=TRUE))
envelopes <- do.call(rbind, lapply(splits, function(z) {
  do.call(rbind, lapply(metrics, function(m) {
    a <- q_summarise(z[[m]])
    data.frame(scenario_id=z$scenario_id[1], TSL=z$TSL[1],
               metric=m, mean=a['mean'], lo=a['lo'], hi=a['hi'])
  }))
}))
row.names(envelopes) <- NULL
# add the scenario label, beta, sigma and rho back on
envelopes <- merge(envelopes, scenarios, by='scenario_id', sort=FALSE)

# ----------------- 6. MINIMUM TSL (THRESHOLD SENSITIVITY) --------------------
# This threshold is DESCRIPTIVE for each independently simulated record:
# fraction of overlapping windows in that record sharing the reference sign.
# It is NOT statistical power for significant trends and NOT a universal TSL.
# Two versions per record, cutoff and reference:
#   first     = the first TSL where agreement >= cutoff (it may dip again)
#   sustained = the first TSL from which agreement STAYS >= cutoff up to 28
# Section 6b also reports the share of records that NEVER reach the cutoff.

# 6a. Threshold for one agreement curve.
#   L = window lengths (ascending), value = agreement at each L,
#   target = cutoff, sustained = FALSE for "first", TRUE for "sustained".
#   Returns NA if the cutoff is never reached.
threshold_for_curve <- function(L, value, target, sustained=FALSE) {
  ok <- is.finite(value) & value >= target
  if (!any(ok)) return(NA_integer_)
  if (!sustained) return(min(L[ok]))
  # positions j from which every longer TSL is also above the cutoff
  candidates <- which(vapply(seq_along(ok), function(j) all(ok[j:length(ok)]),
                             logical(1)))
  if (!length(candidates)) NA_integer_ else L[min(candidates)]
}

# One row per record x cutoff x reference.
by_record <- split(replicates, interaction(replicates$scenario_id,
                                          replicates$replicate, drop=TRUE))
thresholds <- do.call(rbind, lapply(by_record, function(z) {
  z <- z[order(z$TSL), ]   # threshold_for_curve needs TSL in ascending order
  do.call(rbind, lapply(AGREEMENT_CUTOFFS, function(p) {
    do.call(rbind, lapply(c('agreement_full', 'agreement_independent', 'agreement_truth'), function(ref) {
      data.frame(scenario_id=z$scenario_id[1], replicate=z$replicate[1],
                 cutoff=p, reference=ref,
                 first_TSL=threshold_for_curve(z$TSL,z[[ref]],p,FALSE),
                 sustained_TSL=threshold_for_curve(z$TSL,z[[ref]],p,TRUE))
    }))
  }))
}))
row.names(thresholds) <- NULL

# 6b. Summarise across records, per scenario x cutoff x reference:
#   reached_first / reached_sustained = share of records that ever reach it
#   median_*_if_reached = median minimum TSL among records that reach it
threshold_summaries <- do.call(rbind, lapply(
  split(thresholds, interaction(thresholds$scenario_id, thresholds$cutoff,
                                thresholds$reference, drop=TRUE)),
  function(z) {
    # For beta=0 and reference=agreement_truth there is no 'true direction'.
    if (all(is.na(z$first_TSL)) && z$reference[1]=='agreement_truth') {
      sc <- scenarios[scenarios$scenario_id==z$scenario_id[1], ]
      if (sc$beta==0) return(data.frame(scenario_id=z$scenario_id[1],
        cutoff=z$cutoff[1], reference=z$reference[1],
        reached_first=NA_real_, median_first_if_reached=NA_real_,
        reached_sustained=NA_real_, median_sustained_if_reached=NA_real_))
    }
    data.frame(scenario_id=z$scenario_id[1],cutoff=z$cutoff[1],
      reference=z$reference[1],
      reached_first=mean(!is.na(z$first_TSL)),
      median_first_if_reached=if(all(is.na(z$first_TSL))) NA_real_ else
        median(z$first_TSL,na.rm=TRUE),
      reached_sustained=mean(!is.na(z$sustained_TSL)),
      median_sustained_if_reached=if(all(is.na(z$sustained_TSL))) NA_real_ else
        median(z$sustained_TSL,na.rm=TRUE))
  }))
threshold_summaries <- merge(threshold_summaries, scenarios, by='scenario_id')

# ------------------- 7. RECORD-LEVEL VALIDATION RESULTS ---------------------
# 7a. How trustworthy is the full 29-year slope as a reference?
#     Counted ONCE per record (not once per TSL), so only the TSL 15 rows are
#     used. In the 0 d/yr scenario a 'correct direction' is undefined (NA).
#       Pr_full_correct        = share of records whose full-record sign is right
#       Pr_full_wrong          = 1 - Pr_full_correct
#       Pr_inflation_over_10pp = share of records where, at TSL 15, the
#                                overlapping full-record reference inflates
#                                agreement by > 10 percentage points
representative_TSL <- 15L
record_checks <- replicates[replicates$TSL == representative_TSL, ]
reference_summaries <- do.call(rbind, lapply(
  split(record_checks,record_checks$scenario_id), function(z) {
    data.frame(scenario_id=z$scenario_id[1],
      Pr_full_correct=if(all(is.na(z$full_correct))) NA_real_ else
        mean(z$full_correct),
      Pr_full_wrong=if(all(is.na(z$full_correct))) NA_real_ else
        mean(1-z$full_correct),
      Pr_inflation_over_10pp=if(all(is.na(z$difference_full_minus_truth)))
        NA_real_ else mean(z$difference_full_minus_truth > MEANINGFUL_INFLATION))
  }))
reference_summaries <- merge(reference_summaries,scenarios,by='scenario_id')

# 7b. One number per record for short windows (TSL 5-15): mean directional
#     DISagreement with the full record and mean SD of window slopes.
#     Fixing the TSL range in advance avoids significance claims based on many
#     correlated TSL-by-TSL comparisons.
short_records <- replicates[replicates$TSL %in% SHORT_TSL_RANGE, ]
short_summary <- do.call(rbind, lapply(
  split(short_records, interaction(short_records$scenario_id,
                                    short_records$replicate, drop=TRUE)),
  function(z) {
    data.frame(scenario_id=z$scenario_id[1], replicate=z$replicate[1],
               mean_short_disagreement=mean(1-z$agreement_full),
               mean_short_instability=mean(z$slope_instability,na.rm=TRUE))
  }))

# This distribution can later be compared with an observed statistic ONLY
# after calibrating or pre-specifying a scientifically relevant scenario.
# It is NOT a hypothesis test of the actual Zackenberg dataset as-is.

# 7c. Key numbers for the response to reviewers: envelope means and 95%
#     ranges at a few representative window lengths, one row per
#     scenario x metric x TSL. Use this table to quote numbers in the text.
KEY_TSL <- c(5L, 10L, 15L, 20L, 28L)
key_numbers <- envelopes[envelopes$TSL %in% KEY_TSL,
                         c('label','beta','sigma','rho','TSL','metric',
                           'mean','lo','hi')]
# order: trend, then variability, then autocorrelation, then metric and TSL
key_numbers <- key_numbers[order(-key_numbers$beta, key_numbers$sigma,
                                 key_numbers$rho, key_numbers$metric,
                                 key_numbers$TSL), ]
row.names(key_numbers) <- NULL

# ---------------------------- 8. EXPORT -------------------------------------
# 01 scenarios                      02 every record x TSL (raw metrics)
# 03 envelopes (section 5)          04 thresholds per record (6a)
# 05 threshold summary (6b)         06 full-reference accuracy (7a)
# 07 short-window summary (7b)      08 key numbers for the text (7c)
write.csv(scenarios,file.path(OUTPUT_DIR,'01_scenarios.csv'),row.names=FALSE)
write.csv(replicates,file.path(OUTPUT_DIR,'02_replicate_metrics.csv'),row.names=FALSE)
write.csv(envelopes,file.path(OUTPUT_DIR,'03_null_envelopes.csv'),row.names=FALSE)
write.csv(thresholds,file.path(OUTPUT_DIR,'04_thresholds_by_record.csv'),row.names=FALSE)
write.csv(threshold_summaries,file.path(OUTPUT_DIR,'05_threshold_summary.csv'),row.names=FALSE)
write.csv(reference_summaries,file.path(OUTPUT_DIR,'06_full_reference_accuracy.csv'),row.names=FALSE)
write.csv(short_summary,file.path(OUTPUT_DIR,'07_short_window_summary.csv'),row.names=FALSE)
write.csv(key_numbers,file.path(OUTPUT_DIR,'08_key_numbers.csv'),row.names=FALSE)

# ---------------------------- 9. FIGURES ------------------------------------
# With 18 scenarios, panels are laid out as a grid:
#   rows    = trend strength (none / weak / strong)
#   columns = variability (SD 3 / 5 / 7), split by autocorrelation where needed
# These plots are NULL expectations under a CONSTANT true trend, not
# comparisons to empirical observations. Full numbers are in the CSVs.
if (requireNamespace('ggplot2', quietly=TRUE)) {
  library(ggplot2)
  # envelopes already carries trend_label, variability_label and ar_label
  # (merged from 'scenarios' in section 5). Combined column label for fig 1:
  envelopes$noise_label <- factor(
    paste0(sub(' variability', '', envelopes$variability_label), '\n',
           envelopes$ar_label),
    levels = as.vector(t(outer(
      sub(' variability', '', levels(SCENARIOS$variability_label)),
      levels(SCENARIOS$ar_label), paste, sep = '\n'))))

  # FIGURE 1: directionality vs window length against the three references.
  #   red   = full-record trend of the SAME record (overlapping windows)
  #   green = full-record trend of an INDEPENDENT record (no overlap)
  #   blue  = known true trend (absent in the no-trend row: zero has no sign)
  # Red above green/blue = agreement created by overlap alone.
  a <- subset(envelopes, metric %in% c('agreement_full','agreement_truth',
                                       'agreement_independent'))
  a$reference <- factor(a$metric,
    levels=c('agreement_full','agreement_independent','agreement_truth'),
    labels=c('Full-record trend (same data, overlapping)',
             'Full-record trend of an independent record (no overlap)',
             'Known true trend'))
  p1 <- ggplot(a,aes(TSL,mean,color=reference,fill=reference,
                     linetype=reference))+
    geom_ribbon(aes(ymin=lo,ymax=hi),alpha=.12,color=NA,linetype=0)+
    geom_line(linewidth=.7)+
    geom_hline(yintercept=.8,linetype='dotted')+
    facet_grid(trend_label~noise_label)+
    scale_y_continuous(limits=c(0,1))+
    labs(title='Directionality under a constant true trend',
         subtitle=paste0('Lines = means; bands = 95% range across ',
                         N_REPLICATES,' simulated 29-year records; ',
                         'dotted line = 80% agreement'),
         x='Time-series length (years)',y='Proportion of windows matching reference sign',
         color='Reference',fill='Reference',linetype='Reference')+
    theme_bw(base_size=10)+theme(legend.position='bottom')
  ggsave(file.path(OUTPUT_DIR,'fig1_agreement.png'),p1,
         width=17,height=9,dpi=300)

  # FIGURE 2: precision, certainty and among-window SD of trends vs window
  # length. Rows = metric; columns = variability; colour = trend strength;
  # solid = independent years, dashed = autocorrelated. Mean lines only
  # (95% ranges are in 03_null_envelopes.csv) to keep 18 scenarios readable.
  b <- subset(envelopes, metric %in% c('mean_precision','mean_certainty',
                                       'slope_instability'))
  b$measure <- factor(b$metric,
    levels=c('mean_precision','mean_certainty','slope_instability'),
    labels=c('Precision (1 / 95% CI width)','Directional certainty',
             'SD of window trends (d/yr)'))
  p2 <- ggplot(b,aes(TSL,mean,color=trend_label,linetype=ar_label))+
    geom_line(linewidth=.8)+
    facet_grid(measure~variability_label,scales='free_y')+
    labs(title='Precision and certainty change with record length even though the true trend is constant',
         subtitle=paste0('Lines = means across ',N_REPLICATES,
                         ' simulated records per scenario'),
         x='Time-series length (years)',y=NULL,
         color='True trend',linetype='Annual variation')+
    theme_bw(base_size=11)+theme(legend.position='bottom',
                                 legend.box='vertical')
  ggsave(file.path(OUTPUT_DIR,'fig2_other_metrics.png'),p2,
         width=14,height=10,dpi=300)

  # FIGURE 3: how often windows LOOK like the trend changed although it did
  # not. Top row: 95% CI excludes the true trend. Bottom row: 'significant'
  # trend in the wrong direction (any significant trend when the true trend
  # is 0). Dotted line = nominal 5% expected with independent years.
  cc <- subset(envelopes, metric %in% c('apparent_change','spurious_significant'))
  cc$measure <- factor(cc$metric,
    levels=c('apparent_change','spurious_significant'),
    labels=c('95% CI excludes true trend',
             "'Significant' trend in wrong direction"))
  p3 <- ggplot(cc,aes(TSL,mean,color=trend_label,linetype=ar_label))+
    geom_line(linewidth=.8)+
    geom_hline(yintercept=.05,linetype='dotted')+
    facet_grid(measure~variability_label)+
    labs(title='Apparent changes in trend arising from annual variation alone',
         subtitle='Dotted line = nominal 5% expected with independent annual variation',
         x='Time-series length (years)',y='Proportion of windows',
         color='True trend',linetype='Annual variation')+
    theme_bw(base_size=11)+theme(legend.position='bottom',
                                 legend.box='vertical')
  ggsave(file.path(OUTPUT_DIR,'fig3_apparent_change.png'),p3,
         width=13,height=7,dpi=300)

  # FIGURE 4: how often the full 29-year reference itself has the wrong sign.
  # Undefined for the no-trend scenarios, so those are omitted.
  rr <- subset(reference_summaries, beta != 0)
  p4 <- ggplot(rr,aes(variability_label,Pr_full_wrong,fill=ar_label))+
    geom_col(position=position_dodge(width=.8),width=.7)+
    facet_wrap(~trend_label)+
    labs(title='How often is the full 29-year reference direction wrong?',
         x=NULL,y='Proportion of records with wrong full-record sign',
         fill='Annual variation')+
    theme_bw(base_size=11)+theme(legend.position='bottom',
      axis.text.x=element_text(angle=20,hjust=1))
  ggsave(file.path(OUTPUT_DIR,'fig4_reference_misclassification.png'),p4,
         width=10,height=5.5,dpi=300)
} else {
  message('ggplot2 not installed; tables saved, but PNG plots skipped.')
}

# --------------------------- 10. QUICK CHECKS --------------------------------
# Every proportion must lie in [0, 1], certainty in [0.5, 1], and each record
# must have the expected number of windows per TSL.
stopifnot(all(replicates$agreement_full >= 0 & replicates$agreement_full <= 1),
          all(is.na(replicates$agreement_truth) |
                (replicates$agreement_truth >= 0 & replicates$agreement_truth <= 1)),
          all(replicates$mean_certainty >= .5 & replicates$mean_certainty <= 1),
          all(replicates$agreement_independent >= 0 & replicates$agreement_independent <= 1),
          all(replicates$apparent_change >= 0 & replicates$apparent_change <= 1),
          all(replicates$spurious_significant >= 0 & replicates$spurious_significant <= 1),
          all(replicates$n_windows == N_YEARS-replicates$TSL+1L))

cat('\nAll simulations completed. Files saved in:',
    normalizePath(OUTPUT_DIR),'\n')
cat('Number of scenarios:',nrow(scenarios),'\n')
cat('Number of independent simulated records:',nrow(scenarios)*N_REPLICATES,'\n')
cat('Interpretation warning: these scenarios are illustrative, not data-calibrated.\n')
cat('The results alone CANNOT establish whether observed phenology departs from a constant-trend null.\n')
print(reference_summaries[order(-reference_summaries$beta,
                                reference_summaries$sigma,
                                reference_summaries$rho),
                          c('label','Pr_full_correct',
                            'Pr_inflation_over_10pp')],row.names=FALSE)
