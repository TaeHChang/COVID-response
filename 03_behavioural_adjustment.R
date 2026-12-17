source("02_policy_behaviour.R")

behaviour_terms <- function(lag, indicators = primary_indicators) {
  paste0(indicators, "_L", lag, "_z")
}

common_panel <- function(weekly) {
  fields <- unlist(lapply(0:2, function(k) paste0(primary_indicators, "_L", k)))
  d <- eligible_countries(weekly[complete.cases(weekly[fields]), ])
  d$policy <- centre(d$S_lag2, d$code)
  for (id in primary_indicators) {
    scale_sd <- sd(centre(d[[paste0(id, "_L1")]], d$code))
    stopifnot(is.finite(scale_sd), scale_sd > 0)
    for (lag in 0:2) {
      x <- d[[paste0(id, "_L", lag)]]
      d[[behaviour_terms(lag, id)]] <- centre(x, d$code) / scale_sd
    }
  }
  d
}

compare_models <- function(models) {
  reference <- models$contrast[1L]
  models$attenuation_pct <- if (reference == 0) NA_real_ else {
    100 * (1 - abs(models$contrast) / abs(reference))
  }
  models$sd_reduction_pct <- 100 * (1 - models$slope_sd / models$slope_sd[1L])
  models$variance_reduction_pct <- 100 * (1 - (models$slope_sd / models$slope_sd[1L])^2)
  models$delta_waic <- models$waic - models$waic[1L]
  models
}

run_analysis_3 <- function() {
  d <- common_panel(add_behaviour(transmission_panel(), primary_indicators))
  design <- list(M0 = character(),
                 M1 = behaviour_terms(2L, "mobility_retail"),
                 M2 = behaviour_terms(2L, "contact"),
                 M3 = behaviour_terms(2L, "mask"),
                 M4 = behaviour_terms(2L),
                 joint_lag0 = behaviour_terms(0L),
                 joint_lag1 = behaviour_terms(1L))
  estimates <- countries <- list()
  for (model in names(design)) {
    fit <- fit_transmission(d, extra = design[[model]], family = "gaussian")
    estimates[[model]] <- model_summary(fit, d, model)
    if (model %in% c("M0", "M1", "M2", "M3", "M4")) {
      countries[[model]] <- data.frame(model, country_estimates(fit, d))
    }
  }
  comparison <- compare_models(do.call(rbind, estimates))
  before <- countries$M0$contrast
  after <- countries$M4$contrast
  stopifnot(identical(countries$M0$code, countries$M4$code))
  stability <- data.frame(Pearson = cor(before, after),
                          Spearman = cor(before, after, method = "spearman"))
  write_result(comparison, "03_adjustment_models.csv")
  write_result(do.call(rbind, countries), "03_country_estimates.csv")
  write_result(stability, "03_country_correlations.csv")
}

if (sys.nframe() == 0L) run_analysis_3()
