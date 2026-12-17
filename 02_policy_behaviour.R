source("01_policy_transmission.R")

primary_indicators <- c("mobility_retail", "contact", "mask")
all_indicators <- c(primary_indicators, "large_event_1d")

add_behaviour <- function(d, indicators = all_indicators) {
  mobility <- read_input("mobility_country_weekly_study.csv")
  survey <- read_input("ctis_selected_weekly_preserved.csv")
  for (id in indicators) {
    retail <- id == "mobility_retail"
    src <- if (retail) mobility else survey
    src <- src[src$indicator == id, ]
    start <- as.Date(src$week_start)
    value <- if (retail) src$weekly_mean else src$estimate_weighted_daily_mean
    valid <- as.logical(src$complete_study_week) & is.finite(value)
    if (retail) {
      valid <- valid & src$n_valid_days == 7 & start >= as.Date("2020-03-02")
    } else {
      valid <- valid & src$valid_days >= 4 & start >= as.Date("2020-04-20") &
        value >= 0 & value <= 1
    }
    last <- if (id %in% c("contact", "large_event_1d")) "2021-05-10" else "2021-11-22"
    valid <- valid & start <= as.Date(last)
    value[is.na(valid) | !valid] <- NA_real_
    keys <- week_key(src$iso3, start)
    stopifnot(!anyDuplicated(keys))
    for (lag in 0:2) {
      index <- match(week_key(d$code, d$week - 7L * lag), keys)
      d[[paste0(id, "_L", lag)]] <- value[index]
    }
  }
  d
}

behaviour_panel <- function(d, id, lag = 0L) {
  current <- paste0(id, "_L0")
  previous <- paste0(id, "_L1")
  needed <- c(current, previous, "S", "S_lag1", "S_lag2")
  d <- eligible_countries(d[complete.cases(d[needed]), ])
  policy <- c("S", "S_lag1", "S_lag2")[lag + 1L]
  d$policy <- centre(d[[policy]], d$code)
  d$raw <- d[[current]]
  d$y <- d$raw
  d$y_lag1 <- d[[previous]]
  if (id != "mobility_retail") {
    stopifnot(all(d$y > 0 & d$y < 1), all(d$y_lag1 > 0 & d$y_lag1 < 1))
    d$y <- qlogis(d$y)
    d$y_lag1 <- qlogis(d$y_lag1)
  }
  d
}

behaviour_contrast <- function(d, id) {
  if (id == "mobility_retail") return(function(beta) 0.1 * beta)
  reference <- median(d$raw)
  function(beta) 100 * (plogis(qlogis(reference) + 0.1 * beta) - reference)
}

pc_precision <- function(upper, start) {
  list(prec = list(prior = "pc.prec", param = c(upper, 0.1), initial = log(1 / start^2)))
}

fit_behaviour <- function(d, id, extra = character(), random_slope = TRUE) {
  retail <- id == "mobility_retail"
  adjust <- if (retail) 20 else 2
  policy_sd <- if (retail) 100 else 5
  fixed_sd <- c(default = if (retail) 100 else 10, policy = policy_sd, y_lag1 = 2,
                cases_lag_z = adjust, vaccine_z = adjust, logRt_lag1 = adjust)
  if (length(extra)) fixed_sd[extra] <- policy_sd
  family <- if (retail) "T" else "gaussian"
  obs <- if (retail) pc_precision(20, 5) else pc_precision(0.5, if (id == "mask") 0.15 else 0.1)
  region <- if (retail) pc_precision(10, 2) else pc_precision(0.5, 0.05)
  slope <- if (retail) pc_precision(50, 10) else pc_precision(2, 0.5)
  terms <- c("y_lag1", "cases_lag_z", "vaccine_z", "logRt_lag1", extra)
  fit_panel(d, "y", terms, family, random_slope = random_slope,
            fixed_precision = as.list(1 / fixed_sd^2), residual_prior = obs,
            region_prior = region, slope_prior = slope)
}

concordance <- function(transmission, behaviour, id, n = 4000L) {
  b <- behaviour[behaviour$indicator == id, c("code", "contrast")]
  stopifnot(!anyDuplicated(b$code), !anyDuplicated(transmission$code))
  matched <- merge(b, transmission[c("code", "contrast")], by = "code",
                   suffixes = c("_behaviour", "_transmission"))
  x <- if (id == "mask") matched$contrast_behaviour else -matched$contrast_behaviour
  y <- -matched$contrast_transmission
  stopifnot(length(x) >= 3L, sd(x) > 0, sd(y) > 0)
  correlations <- function(i) {
    c(Pearson = cor(x[i], y[i]), Spearman = cor(x[i], y[i], method = "spearman"))
  }
  point <- correlations(seq_along(x))
  samples <- replicate(n, correlations(sample.int(length(x), replace = TRUE)))
  ci <- apply(samples, 1L, quantile, probs = c(0.025, 0.975), na.rm = TRUE)
  data.frame(indicator = id, countries = nrow(matched), method = names(point),
             estimate = point, lower = ci[1, ], upper = ci[2, ], row.names = NULL)
}

run_analysis_2 <- function() {
  transmission <- read.csv("results/01_country_estimates.csv")
  weekly <- add_behaviour(transmission_panel())
  models <- countries <- list()
  for (id in all_indicators) {
    d <- behaviour_panel(weekly, id)
    change <- behaviour_contrast(d, id)
    varying <- fit_behaviour(d, id)
    models[[id]] <- model_summary(varying, d, "country_specific", change)
    countries[[id]] <- data.frame(indicator = id, country_estimates(varying, d, change))
    if (id %in% primary_indicators) {
      common <- fit_behaviour(d, id, random_slope = FALSE)
      models[[id]] <- rbind(models[[id]], model_summary(common, d, "common", change))
    }
    models[[id]]$indicator <- id
  }
  countries <- do.call(rbind, countries)
  set.seed(391206L)
  paired <- lapply(primary_indicators, function(id) concordance(transmission, countries, id))
  write_result(do.call(rbind, models), "02_behaviour_models.csv")
  write_result(countries, "02_country_estimates.csv")
  write_result(do.call(rbind, paired), "02_concordance.csv")
}

if (sys.nframe() == 0L) run_analysis_2()
