# ============================================================================
# PHENOLOGY: FULLY SYNTHETIC NULL-MODEL SENSITIVITY ANALYSIS
# ============================================================================
# Reviewer question:
#   Can shorter-window trends disagree, and can precision improve with record
#   length, even when the TRUE underlying phenological trend is constant?
#   Does using the overlapping FULL RECORD as a reference artificially inflate
#   agreement relative to the known true slope?
#
# Approach:
#   1. Simulate independent 29-year records with a FIXED linear slope (including
#      a zero-slope control) and stationary Gaussian annual fluctuations.
#   2. Vary slope magnitude, noise SD, and AR(1) correlation systematically.
#   3. Analyse EVERY consecutive calendar-year window of length 5:28.
#   4. Compare window slopes with BOTH (a) the estimated full-record slope and
#      (b) the known generating slope (undefined for a true slope of zero).
#   5. Measure 95% interval width / its reciprocal, directional certainty,
#      among-window slope SD, and 80/90/95% agreement thresholds.
#   6. Obtain uncertainty bands across independent simulated records, NOT
#      across the overlapping windows (which are not independent).
#
# REQUIREMENTS: base R only for ALL calculations. ggplot2 is optional for plots.
# No observed Zackenberg data, Stan model, or fit files are required.
# NOTE: This is a GENERIC demonstration of the reviewer’s statistical point,
# NOT a test of whether observed Zackenberg patterns exceed a calibrated null.
# ============================================================================

# ------------------------- 0. USER SETTINGS ---------------------------------
set.seed(20261119)

N_YEARS <- 29L
CALENDAR_YEARS <- seq.int(1996L, length.out = N_YEARS)
WINDOW_LENGTHS <- 5L:(N_YEARS - 1L) # Full length is excluded: agreement = 1 by definition.

# PILOT: 100-200 simulations per scenario. For final figures try 1000-2000.
N_REPLICATES <- 200L

# Magnitudes in days/year; SD of annual variation in days.
# These values are deliberately illustrative, NOT taken from observed data.
SLOPES <- c(0, -0.1, -0.3, -0.6)
NOISE_SD <- c(3, 5, 8)
AR1_RHO <- c(0, 0.3, 0.6)

AGREEMENT_CUTOFFS <- c(0.80, 0.90, 0.95)
# A pre-specified range for a cross-length summary, avoiding post hoc selection.
SHORT_TSL_RANGE <- 5:15
# For inspecting the effect of overlap on per-record agreement.
MEANINGFUL_INFLATION <- 0.10

OUTPUT_DIR <- 'synthetic_null_results'
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

stopifnot(N_YEARS >= 6, length(WINDOW_LENGTHS) > 0,
          all(WINDOW_LENGTHS >= 4), all(WINDOW_LENGTHS < N_YEARS),
          all(NOISE_SD > 0), all(abs(AR1_RHO) < 1),
          all(AGREEMENT_CUTOFFS > 0 & AGREEMENT_CUTOFFS <= 1))

# ------------------------- 1. SIMULATION MODEL -------------------------------
# y(t) = peak_day + beta * (t - mean(t)) + epsilon(t)
# epsilon(t) = rho * epsilon(t-1) + eta(t)
# eta(t) ~ N(0, sigma^2 * (1-rho^2)); epsilon(1) ~ N(0, sigma^2).
# Thus epsilon is STATIONARY with marginal SD sigma even when rho != 0.
# beta is constant through the full 29 years: no time-varying biological slope.

simulate_record <- function(years, beta, sigma, rho, peak_day = 180) {
  n <- length(years)
  error <- numeric(n)
  error[1] <- rnorm(1L, sd = sigma)
  for (j in 2:n) {
    error[j] <- rho * error[j-1L] +
      rnorm(1L, sd = sigma * sqrt(1 - rho^2))
  }
  data.frame(year = years,
             peak_day = peak_day + beta * (years - mean(years)) + error)
}

# ----------------------- 2. PRECOMPUTE ALL WINDOWS ---------------------------
# These are consecutive CALENDAR-YEAR windows, NOT a random sample of years.
# Their substantial overlap is deliberately retained in all simulations.
window_grid <- do.call(rbind, lapply(WINDOW_LENGTHS, function(L) {
  s <- seq_len(N_YEARS - L + 1L)
  data.frame(TSL = L, first = s, last = s + L - 1L)
}))
N_WINDOWS <- nrow(window_grid)
window_grid$start_year <- CALENDAR_YEARS[window_grid$first]
window_grid$end_year <- CALENDAR_YEARS[window_grid$last]

# For efficiency, precompute the deterministic sums of years within windows.
# The same ordinary linear regression is fitted to every window.
# IMPORTANT: These standard slope SEs ASSUME independent residuals, even in
# AR(1) simulation scenarios. This deliberate sensitivity design demonstrates
# the effect of unmodeled autocorrelation on naive trend reliability; its
# 95% CI and 'certainty' should NOT be called AR(1)-corrected inference.
x <- CALENDAR_YEARS - mean(CALENDAR_YEARS)
Sx_cum <- c(0, cumsum(x))
Sxx_cum <- c(0, cumsum(x*x))
window_grid$sum_x <- Sx_cum[window_grid$last + 1L] - Sx_cum[window_grid$first]
window_grid$sum_x2 <- Sxx_cum[window_grid$last + 1L] - Sxx_cum[window_grid$first]
window_grid$Sxx <- window_grid$sum_x2 - window_grid$sum_x^2 / window_grid$TSL
stopifnot(all(window_grid$Sxx > 0))

# Closed-form OLS estimates. Equivalent to lm(peak_day ~ year), including
# the standard slope CI. Cumulative sums avoid millions of repeated lm() calls.
fit_all_windows <- function(y, wg = window_grid) {
  stopifnot(length(y) == N_YEARS)
  cy <- c(0, cumsum(y))
  cy2 <- c(0, cumsum(y*y))
  cxy <- c(0, cumsum(x*y))
  L <- wg$TSL
  sum_y <- cy[wg$last+1L] - cy[wg$first]
  sum_y2 <- cy2[wg$last+1L] - cy2[wg$first]
  sum_xy <- cxy[wg$last+1L] - cxy[wg$first]
  Sxy <- sum_xy - wg$sum_x * sum_y / L
  Syy <- pmax(0, sum_y2 - sum_y^2 / L)
  beta_hat <- Sxy / wg$Sxx
  SSE <- pmax(0, Syy - Sxy^2 / wg$Sxx)
  df <- L - 2L
  se_beta <- sqrt(SSE / df / wg$Sxx)
  # Use the t distribution to quantify evidence for the slope sign.
  # Under iid normal residuals and the usual noninformative regression prior,
  # this is the posterior Pr(beta > 0). Under AR(1) it is a *naive* estimate.
  Pr_positive <- pt(beta_hat / pmax(se_beta, 1e-12), df = df)
  CI_width <- 2 * qt(0.975, df = df) * se_beta
  data.frame(TSL = L, start_year = wg$start_year,
             end_year = wg$end_year, slope = beta_hat,
             precision = 1 / pmax(CI_width, 1e-12),
             certainty = pmax(Pr_positive, 1 - Pr_positive),
             Pr_positive = Pr_positive)
}

# Same OLS as above, but for the *entire* 29-year record.
fit_full_record <- function(y) {
  x_centered <- x - mean(x)
  y_centered <- y - mean(y)
  sum(x_centered * y_centered) / sum(x_centered^2)
}

# -------------------- 3. METRICS WITHIN EACH REPLICATE -----------------------
# First, compute each window's *point-estimated slope sign* (slope < 0 or >0).
# Compare to full-record sign (empirical reference) and true generating sign.
# The latter is undefined if the generating beta is exactly zero.
# Also calculate the SD of slopes across the overlapping windows for each TSL.

analyse_record <- function(rec, true_beta, scenario_id, replicate_id) {
  full_slope <- fit_full_record(rec$peak_day)
  full_sign <- sign(full_slope)
  true_sign <- sign(true_beta)
  fits <- fit_all_windows(rec$peak_day)
  fits$agree_full <- as.numeric(sign(fits$slope) == full_sign)
  fits$agree_truth <- if (true_sign == 0) NA_real_ else
    as.numeric(sign(fits$slope) == true_sign)

  out <- lapply(split(fits, fits$TSL), function(z) {
    data.frame(scenario_id = scenario_id, replicate = replicate_id,
               TSL = z$TSL[1], n_windows = nrow(z),
               agreement_full = mean(z$agree_full),
               agreement_truth = if (true_sign == 0) NA_real_ else
                 mean(z$agree_truth),
               # This is the within-record difference, NOT its absolute value.
               difference_full_minus_truth = if (true_sign == 0) NA_real_ else
                 mean(z$agree_full - z$agree_truth),
               # SD of estimated slopes among ALL starting windows of length L.
               slope_instability = if (nrow(z) > 1L) sd(z$slope) else NA_real_,
               mean_precision = mean(z$precision),
               mean_certainty = mean(z$certainty),
               full_correct = if (true_sign == 0) NA_real_ else
                 as.numeric(full_sign == true_sign),
               full_slope = full_slope)
  })
  do.call(rbind, out)
}

# ------------------------- 4. RUN PARAMETER GRID ----------------------------
scenarios <- expand.grid(beta = SLOPES, sigma = NOISE_SD, rho = AR1_RHO,
                         KEEP.OUT.ATTRS = FALSE)
scenarios$scenario_id <- seq_len(nrow(scenarios))
scenarios$signal_to_noise <- abs(scenarios$beta) * sd(CALENDAR_YEARS) /
                             scenarios$sigma
# Signal-to-noise is a dimensionless descriptive index; note it does not
# account for AR(1), which is represented separately by rho.

message('Scenarios: ', nrow(scenarios),
        ' | independent records/scenario: ', N_REPLICATES,
        ' | windows/record: ', N_WINDOWS)

results <- vector('list', nrow(scenarios) * N_REPLICATES)
i <- 0L
for (s in seq_len(nrow(scenarios))) {
  sc <- scenarios[s, ]
  message(sprintf('Scenario %d/%d: beta=%s, sigma=%s, rho=%s',
                  s, nrow(scenarios), sc$beta, sc$sigma, sc$rho))
  for (b in seq_len(N_REPLICATES)) {
    rec <- simulate_record(CALENDAR_YEARS, sc$beta, sc$sigma, sc$rho)
    i <- i + 1L
    results[[i]] <- analyse_record(rec, sc$beta, sc$scenario_id, b)
  }
}
replicates <- do.call(rbind, results)
row.names(replicates) <- NULL

# ----------------------- 5. SIMULATION ENVELOPES ----------------------------
# Critically: derive quantiles across independent REPLICATE-LEVEL summaries.
# Never treat overlapping windows as independent Monte Carlo replications.
metrics <- c('agreement_full', 'agreement_truth',
             'difference_full_minus_truth', 'slope_instability',
             'mean_precision', 'mean_certainty')
q_summarise <- function(v) {
  v <- v[is.finite(v)]
  if (!length(v)) return(c(mean=NA_real_,lo=NA_real_,hi=NA_real_))
  c(mean=mean(v), lo=unname(quantile(v,0.025)),
    hi=unname(quantile(v,0.975)))
}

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
envelopes <- merge(envelopes, scenarios, by='scenario_id', sort=FALSE)

# ----------------- 6. MINIMUM TSL (THRESHOLD SENSITIVITY) --------------------
# This threshold is DESCRIPTIVE for each independently simulated record:
# fraction of overlapping windows in that record sharing the reference sign.
# It is NOT statistical power for significant trends and NOT a universal TSL.
# Report both the first crossing and sustained crossing, and the proportion
# of simulated records that NEVER cross the threshold within 5:28 years.
threshold_for_curve <- function(L, value, target, sustained=FALSE) {
  ok <- is.finite(value) & value >= target
  if (!any(ok)) return(NA_integer_)
  if (!sustained) return(min(L[ok]))
  candidates <- which(vapply(seq_along(ok), function(j) all(ok[j:length(ok)]),
                             logical(1)))
  if (!length(candidates)) NA_integer_ else L[min(candidates)]
}

by_record <- split(replicates, interaction(replicates$scenario_id,
                                          replicates$replicate, drop=TRUE))
thresholds <- do.call(rbind, lapply(by_record, function(z) {
  z <- z[order(z$TSL), ]
  do.call(rbind, lapply(AGREEMENT_CUTOFFS, function(p) {
    do.call(rbind, lapply(c('agreement_full', 'agreement_truth'), function(ref) {
      data.frame(scenario_id=z$scenario_id[1], replicate=z$replicate[1],
                 cutoff=p, reference=ref,
                 first_TSL=threshold_for_curve(z$TSL,z[[ref]],p,FALSE),
                 sustained_TSL=threshold_for_curve(z$TSL,z[[ref]],p,TRUE))
    }))
  }))
}))
row.names(thresholds) <- NULL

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
# Full-reference accuracy is counted ONCE per simulated record (not once
# per TSL). In zero-trend scenarios a 'correct direction' is undefined.
# Compute the chance that using the full record inflates window agreement
# by >10 percentage points at a representative duration (15 years).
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

# A pre-specified summary of overall short-window directional DISagreement,
# avoiding significance claims based on many correlated TSL-by-TSL comparisons.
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

# ---------------------------- 8. EXPORT -------------------------------------
write.csv(scenarios,file.path(OUTPUT_DIR,'01_scenarios.csv'),row.names=FALSE)
write.csv(replicates,file.path(OUTPUT_DIR,'02_replicate_metrics.csv'),row.names=FALSE)
write.csv(envelopes,file.path(OUTPUT_DIR,'03_null_envelopes.csv'),row.names=FALSE)
write.csv(thresholds,file.path(OUTPUT_DIR,'04_thresholds_by_record.csv'),row.names=FALSE)
write.csv(threshold_summaries,file.path(OUTPUT_DIR,'05_threshold_summary.csv'),row.names=FALSE)
write.csv(reference_summaries,file.path(OUTPUT_DIR,'06_full_reference_accuracy.csv'),row.names=FALSE)
write.csv(short_summary,file.path(OUTPUT_DIR,'07_short_window_summary.csv'),row.names=FALSE)

# ---------------------------- 9. FIGURES ------------------------------------
# We plot a manageable selection of facets while the full grid remains in CSVs.
# These plots are NULL expectations, not comparisons to empirical observations.
if (requireNamespace('ggplot2', quietly=TRUE)) {
  library(ggplot2)
  selected <- subset(envelopes, sigma == 5 & beta %in% c(0,-0.1,-0.3))
  selected$trend <- factor(selected$beta,
    levels=c(0,-0.1,-0.3),labels=c('True slope = 0',
                                  'True slope = -0.1','True slope = -0.3'))
  selected$correlation <- factor(selected$rho,
    levels=sort(unique(selected$rho)),
    labels=paste0('AR(1) rho = ',sort(unique(selected$rho))))

  # FIGURE 1: overlapping full-record reference versus known truth.
  a <- subset(selected, metric %in% c('agreement_full','agreement_truth'))
  a$reference <- ifelse(a$metric=='agreement_full',
                        'Full-series reference','Known true slope')
  p1 <- ggplot(a,aes(TSL,mean,color=reference,fill=reference,
                     linetype=reference))+
    geom_ribbon(aes(ymin=lo,ymax=hi),alpha=.15,color=NA,linetype=0)+
    geom_line(linewidth=.85)+
    geom_hline(yintercept=.8,linetype='dotted')+
    facet_grid(trend~correlation)+
    scale_y_continuous(limits=c(0,1))+
    labs(title='Directional agreement under constant-trend null models',
         subtitle='Lines = simulation means; bands = 95% between-record envelopes',
         x='Time-series length (years)',y='Proportion of windows matching reference',
         color='Comparison',fill='Comparison',linetype='Comparison')+
    theme_bw(base_size=11)
  ggsave(file.path(OUTPUT_DIR,'fig1_agreement.png'),p1,
         width=13,height=9,dpi=300)

  # FIGURE 2: slope variability, precision, and direction certainty.
  b <- subset(selected, metric %in% c('slope_instability',
                                      'mean_precision','mean_certainty'))
  b$measure <- factor(b$metric,
    levels=c('slope_instability','mean_precision','mean_certainty'),
    labels=c('SD of window slopes','Inverse 95% CI width',
             'Directional certainty'))
  # Distinguish AR(1) sensitivities in this plot, rather than overplotting.
  p2 <- ggplot(b,aes(TSL,mean,color=correlation,fill=correlation))+
    geom_ribbon(aes(ymin=lo,ymax=hi),alpha=.07,color=NA)+
    geom_line(linewidth=.8)+facet_grid(measure~trend,scales='free_y')+
    labs(title='Null expectations for window-to-window trend metrics',
         x='Time-series length (years)',y='Mean across windows',
         color='Noise process',fill='Noise process')+theme_bw(base_size=11)
  ggsave(file.path(OUTPUT_DIR,'fig2_other_metrics.png'),p2,
         width=13,height=10,dpi=300)

  # FIGURE 3: risk of agreement inflation with an incorrect full-series sign.
  rr <- subset(reference_summaries, sigma==5)
  rr$rho <- factor(rr$rho)
  p3 <- ggplot(rr,aes(x=factor(beta),y=Pr_full_wrong,group=rho,color=rho))+
    geom_point(size=2)+geom_line()+facet_wrap(~sigma)+
    labs(title='How often is the full 29-year reference direction wrong?',
         subtitle='No-trend case is undefined: there is no true slope sign',
         x='True underlying slope (days/year)',y='Proportion of full records with wrong sign',
         color='AR(1) rho')+theme_bw(base_size=11)
  ggsave(file.path(OUTPUT_DIR,'fig3_reference_misclassification.png'),p3,
         width=9,height=5,dpi=300)

  # FIGURE 4: threshold sensitivity. Means of *conditional medians* are not
  # taken; display median TSL only among replicates reaching the threshold.
  th <- subset(threshold_summaries, sigma==5 & rho==0 &
                 reference=='agreement_full')
  p4 <- ggplot(th,aes(factor(beta),median_sustained_if_reached,
                     color=factor(cutoff),group=factor(cutoff)))+
    geom_point(size=2)+geom_line()+
    labs(title='Sensitivity of the estimated minimum monitoring duration',
         subtitle='Sustained threshold; medians conditional on crossing by year 28',
         x='True slope (days/year)',y='Median minimum TSL (years)',
         color='Agreement cutoff')+theme_bw(base_size=11)
  ggsave(file.path(OUTPUT_DIR,'fig4_threshold_sensitivity.png'),p4,
         width=9,height=5,dpi=300)
} else {
  message('ggplot2 not installed; tables saved, but PNG plots skipped.')
}

# --------------------------- 10. QUICK CHECKS --------------------------------
stopifnot(all(replicates$agreement_full >= 0 & replicates$agreement_full <= 1),
          all(is.na(replicates$agreement_truth) |
                (replicates$agreement_truth >= 0 & replicates$agreement_truth <= 1)),
          all(replicates$mean_certainty >= .5 & replicates$mean_certainty <= 1),
          all(replicates$n_windows == N_YEARS-replicates$TSL+1L))

cat('\nAll simulations completed. Files saved in:',
    normalizePath(OUTPUT_DIR),'\n')
cat('Number of scenarios:',nrow(scenarios),'\n')
cat('Number of independent simulated records:',nrow(scenarios)*N_REPLICATES,'\n')
cat('Interpretation warning: these scenarios are illustrative, not data-calibrated.\n')
cat('The results alone CANNOT establish whether observed phenology departs from a constant-trend null.\n')
print(reference_summaries[c('beta','sigma','rho','Pr_full_correct',
                            'Pr_inflation_over_10pp')],row.names=FALSE)
