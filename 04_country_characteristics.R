source("03_behavioural_adjustment.R")

core <- c("median_age", "pop_density", "gov_effectiveness")

country_variables <- function(extended = FALSE) {
  x <- read_input("D1_country_lookup_strict_2019.csv")
  stopifnot(!anyDuplicated(x$code))
  if (extended) {
    latest <- read_input("D1_country_lookup_latest_2015_2019.csv")
    stopifnot(!anyDuplicated(latest$code))
    for (v in c("gini", "beds", "internet_pct", "trust_wgm")) {
      x[[v]] <- latest[[v]][match(x$code, latest$code)]
    }
  }
  for (v in intersect(c("pop_density", "gdp_ppp"), names(x))) {
    x[[v]][!is.finite(x[[v]]) | x[[v]] <= 0] <- NA_real_
    x[[v]] <- log(x[[v]])
  }
  x
}

interaction_panel <- function(d, x, variables) {
  x <- x[x$code %in% d$code & complete.cases(x[variables]), c("code", variables)]
  d <- d[d$code %in% x$code, ]
  stopifnot(nrow(x) > 1L, all(vapply(x[variables], sd, numeric(1)) > 0))
  index <- match(d$code, x$code)
  for (v in variables) {
    z <- standardise(x[[v]])
    d[[paste0("policy_", v)]] <- d$policy * z[index]
  }
  d
}

interaction_estimates <- function(fit, variables, model) {
  do.call(rbind, lapply(variables, function(v) {
    marginal <- fit$marginals.fixed[[paste0("policy_", v)]]
    q <- INLA::inla.qmarginal(c(0.025, 0.5, 0.975), marginal)
    data.frame(model, variable = v, coefficient = q[2], lower = q[1], upper = q[3],
               row.names = NULL)
  }))
}

age_contrasts <- function(fit, model) {
  draws <- joint_draws(fit, list(policy = 1L, policy_median_age = 1L), seed = 391207L)
  do.call(rbind, lapply(-1:1, function(z) {
    beta <- draws[, "policy:1"] + z * draws[, "policy_median_age:1"]
    q <- quantile(rt_contrast(beta), c(0.025, 0.5, 0.975), names = FALSE)
    data.frame(model, median_age_z = z, rt_pct = q[2], lower = q[1], upper = q[3])
  }))
}

matched_interactions <- function(panel, x, variables, outcome, specification) {
  d <- interaction_panel(panel, x, variables)
  terms <- paste0("policy_", variables)
  if (outcome == "transmission") {
    reference <- fit_transmission(d)
    modified <- fit_transmission(d, terms)
    change <- rt_contrast
  } else {
    reference <- fit_behaviour(d, outcome)
    modified <- fit_behaviour(d, outcome, terms)
    change <- behaviour_contrast(d, outcome)
  }
  models <- rbind(model_summary(reference, d, "reference", change),
                  model_summary(modified, d, "interaction", change))
  models$variance_reduction_pct <- 100 * (1 - (models$slope_sd / models$slope_sd[1L])^2)
  effects <- interaction_estimates(modified, variables, "interaction")
  list(models = data.frame(outcome, specification, models),
       effects = data.frame(outcome, specification, countries = models$countries[2], effects))
}

combined_models <- function(panel, x, prior) {
  d <- interaction_panel(panel, x, core)
  terms <- paste0("policy_", core)
  behaviour <- behaviour_terms(2L)
  design <- list(M0 = character(), M1 = behaviour, M2 = terms, M3 = c(behaviour, terms))
  models <- effects <- age <- list()
  for (model in names(design)) {
    fit <- fit_transmission(d, design[[model]], family = "gaussian", slope_prior = prior)
    models[[model]] <- model_summary(fit, d, model)
    if (model %in% c("M2", "M3")) {
      effects[[model]] <- interaction_estimates(fit, core, model)
      age[[model]] <- age_contrasts(fit, model)
    }
  }
  list(models = compare_models(do.call(rbind, models)),
       effects = do.call(rbind, effects), age = do.call(rbind, age))
}

run_analysis_4 <- function(sensitivity = FALSE) {
  weekly <- add_behaviour(transmission_panel())
  x <- country_variables(sensitivity)
  panels <- list(transmission = weekly)
  for (id in all_indicators) panels[[id]] <- behaviour_panel(weekly, id)
  sets <- list(CORE = core)
  priors <- list(loggamma = gamma_precision)
  if (sensitivity) {
    individual <- c("gdp_ppp", "gini", core, "urban_pct", "trust_wgm",
                    "beds", "health_exp_gdp", "internet_pct")
    sets <- c(sets, setNames(as.list(individual), individual))
    sets$EXTENDED <- c(core, "trust_wgm")
    sets$GDP_ALT <- c("median_age", "pop_density", "gdp_ppp")
    priors$PC_REG <- list(prec = list(prior = "pc.prec", param = c(0.20, 0.05)))
    priors$PC_BROAD <- list(prec = list(prior = "pc.prec", param = c(0.10, 0.50)))
  }

  matched <- list()
  for (spec in names(sets)) {
    for (id in names(panels)) {
      key <- paste(spec, id, sep = "_")
      matched[[key]] <- matched_interactions(panels[[id]], x, sets[[spec]], id, spec)
    }
  }
  for (item in c("models", "effects")) {
    tab <- do.call(rbind, lapply(matched, "[[", item))
    write_result(tab, paste0("04_interaction_", item, ".csv"))
  }

  common <- common_panel(weekly)
  combined <- lapply(priors, function(p) combined_models(common, x, p))
  for (item in c("models", "effects", "age")) {
    tab <- lapply(names(combined), function(p) data.frame(prior = p, combined[[p]][[item]]))
    write_result(do.call(rbind, tab), paste0("04_combined_", item, ".csv"))
  }
}

if (sys.nframe() == 0L) run_analysis_4("--sensitivity" %in% commandArgs(TRUE))
