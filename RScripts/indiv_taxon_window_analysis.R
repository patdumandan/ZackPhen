#sample analysis script for individual group: Muscidae

source("~/plant_functions.R") #important for running arthropod analysis too
source("~/arthropod_functions.R")
#use Year for arth, year for plant
#use HoyeTaxon for arth, species for plant

#data####
#data curation
muscidae_slide=make_sliding_windows(dat=arth_datA, "Muscidae")

#models####
#modelling
arth_mod=cmdstan_model("~/arth_phen2.stan")
muscidae_slide_models=lapply(muscidae_slide, fit_arth_mod,model=arth_mod)

#locate folder where RDS files are stored
mus_list=list.files(path="C:\\pdumandanSLU\\PatD-SLU\\SLU\\phenology-project\\ZackPhen\\arth_models",
                     pattern = "\\.rds$", full.names=TRUE)

#extract global trend parameter form each window
muscidae_betamu <- extract_beta_mu_win(mus_list, species_name="Muscidae")

mus_betamu <- lapply(muscidae_betamu, function(x) {
  data.frame(
    draw     = seq_along(x$beta_mu),
    beta_mu  = x$beta_mu,
    start_yr = x$start_yr,
    end_yr   = x$end_yr,
    tsl      = (x$end_yr-x$start_yr)+1,
    species  =x$species)
})

#readRDS(mus_slopes_draws_rev.RDS)

mus_betamu <- do.call(rbind, mus_betamu)

#readcsv(mus_slopes_v2.csv)

muscidae_slope_all=mus_betamu%>%
  group_by(start_yr, end_yr, tsl) %>%
  summarise(
    slope_median = median(beta_mu, na.rm = TRUE),
    slope_mean   = mean(beta_mu, na.rm = TRUE),
    slope_sd     = sd(beta_mu, na.rm = TRUE),
    CI_low       = quantile(beta_mu, 0.025, na.rm = TRUE),
    CI_high      = quantile(beta_mu, 0.975, na.rm = TRUE),
    CI_width     = CI_high - CI_low,

    # Posterior probabilities of direction
    prob_positive = mean(beta_mu > 0, na.rm = TRUE),
    prob_negative = mean(beta_mu < 0, na.rm = TRUE),

    # Direction certainty: high if most draws agree on sign
    direction_certainty = pmax(prob_positive, prob_negative),

    # CI-based certainty: high when CI is narrow
    trend_precision = 1 / CI_width,

    taxon = "Muscidae",
    .groups = "drop") %>%
  mutate(
    trend_direction = case_when(
      slope_mean < 0 ~ "Earlier",
      slope_mean > 0 ~ "Later",
      TRUE ~ "No change" )) #}

#drection####

plot_direction <- function(df) {

  df_taxon <- df

  max_abs_slope <- max(abs(df_taxon$slope_mean), na.rm = TRUE)

  ggplot(df_taxon, aes(x = tsl, y = start_yr, fill = slope_mean)) +
    geom_tile(color = "grey90", linewidth = 0.2) +
    scale_fill_gradient2(
      low = "blue",
      mid = "white",
      high = "red",
      midpoint = 0,
      limits = c(-max_abs_slope, max_abs_slope),
      name = "Slope"
    ) +
    scale_x_continuous(breaks = scales::pretty_breaks()) +
    scale_y_continuous(breaks = scales::pretty_breaks()) +
    coord_equal() +
    theme_classic(base_size = 11) +
    labs(
      x = NULL,
      y = NULL,
      title = "Muscidae") +
    theme(
      plot.title = element_text(face = "bold"),
      panel.grid = element_blank(),
      legend.position = "right"
    )
}
plot_direction(muscidae_slope_all)

#certainty####
plot_certainty <- function(df) {

  df_taxon <- df

  ggplot(df_taxon, aes(x = tsl, y = start_yr, fill = direction_certainty)) +
    geom_tile(color = "grey90", linewidth = 0.2) +
    scale_fill_viridis_c(
      option = "magma",
      limits = c(0.5, 1),
      name = "Certainty",
      labels = scales::percent_format(accuracy = 1)
    ) +
    scale_x_continuous(breaks = scales::pretty_breaks()) +
    scale_y_continuous(breaks = scales::pretty_breaks()) +
    coord_equal() +
    theme_classic(base_size = 11) +
    labs(
      x = NULL,
      y = NULL,
      title = "Muscidae") +
    theme(
      plot.title = element_text(face = "bold"),
      panel.grid = element_blank(),
      legend.position = "right"
    )
}

plot_certainty(muscidae_slope_all)

#precision####
plot_precision <- function(df) {

  df_taxon <- df

  ggplot(df_taxon, aes(x = tsl, y = start_yr, fill = trend_precision)) +
    geom_tile(color = "grey90", linewidth = 0.2) +
    scale_fill_viridis_c(
      option = "magma",
      name = "1 / CI width"
    ) +
    scale_x_continuous(breaks = scales::pretty_breaks()) +
    scale_y_continuous(breaks = scales::pretty_breaks()) +
    coord_equal() +
    theme_classic(base_size = 11) +
    labs(
      x = NULL,
      y = NULL,
      title = "Muscidae"
    ) +
    theme(
      plot.title = element_text(face = "bold"),
      panel.grid = element_blank(),
      legend.position = "right"
    )
}

plot_precision(muscidae_slope_all)
