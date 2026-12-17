read_input <- function(file) {
  path <- file.path("data", file)
  if (!file.exists(path)) stop("Missing input file: ", path)
  read.csv(path, na.strings = c("", "NA"), stringsAsFactors = FALSE)
}

write_result <- function(x, file) {
  dir.create("results", showWarnings = FALSE)
  write.csv(x, file.path("results", file), row.names = FALSE, na = "")
}

week_key <- function(code, week) paste(code, as.integer(week), sep = "_")
centre <- function(x, code) x - ave(x, code, FUN = mean)
standardise <- function(x) as.numeric(scale(x))

log_rate <- function(x) {
  x[!is.finite(x) | x < 0] <- NA_real_
  log(0.1 + x)
}

impute_monthly <- function(x, d) {
  month <- format(d$week + 3L, "%Y-%m")
  group_median <- function(group) {
    ave(x, interaction(group, month, drop = TRUE), FUN = function(z) median(z, na.rm = TRUE))
  }
  local <- group_median(d$code)
  regional <- group_median(d$continent)
  x[is.na(x)] <- local[is.na(x)]
  x[is.na(x)] <- regional[is.na(x)]
  x
}

eligible_countries <- function(d, minimum = 40L) {
  counts <- table(d$code)
  d[d$code %in% names(counts)[counts >= minimum], , drop = FALSE]
}

reporting_flags <- function(d) {
  keys <- week_key(d$code, d$week)
  stopifnot(!anyDuplicated(keys))
  future_cases <- function(k) {
    current <- match(week_key(d$code, d$week + 7L * k), keys)
    following <- match(week_key(d$code, d$week + 7L * (k + 1L)), keys)
    x <- d$cases_pm[current]
    fallback <- d$cases_pm_lag1[following]
    x[is.na(x)] <- fallback[is.na(x)]
    is.finite(x) & x > 0
  }
  rebound <- Reduce("|", lapply(1:3, future_cases))
  flagged <- d$cases_pm == 0 & d$cases_pm_lag1 * d$population / 1e6 >= 20 & rebound
  flagged[is.na(flagged)] <- FALSE
  flagged | week_key(d$code, d$week - 7L) %in% keys[flagged]
}

transmission_panel <- function() {
  input <- if (file.exists("data/dat_stage1_model.csv")) {
    "dat_stage1_model.csv"
  } else {
    "corrected_before_exclusion.csv"
  }
  fields <- c("code", "continent", "week", "population", "logRt", "logRt_lag1",
              "S", "S_lag1", "S_lag2", "S_lag3", "S_lag4", "tests_pm",
              "positivity", "cases_pm", "cases_pm_lag1", "fully_vaccinated_lag2")
  d <- read_input(input)[fields]
  d$week <- as.Date(d$week)
  d <- d[order(d$code, d$week), ]
  stopifnot(!anyNA(d[c("code", "continent", "week")]), all(format(d$week, "%u") == "1"))
  d$exclude <- reporting_flags(d)
  positivity <- d$positivity / 100
  positivity[!is.finite(positivity) | positivity < 0 | positivity > 1] <- NA_real_
  d$positivity_missing <- as.integer(is.na(positivity))
  d$tests_log <- impute_monthly(log_rate(d$tests_pm), d)
  d$cases_log <- impute_monthly(log_rate(d$cases_pm_lag1), d)
  d$positive <- impute_monthly(positivity, d)
  d$fully_vaccinated_lag2[is.na(d$fully_vaccinated_lag2)] <- 0
  required <- c("logRt", "logRt_lag1", "S_lag1", "S_lag2", "S_lag3", "S_lag4",
                "tests_log", "cases_log", "positive", "fully_vaccinated_lag2")
  d <- d[complete.cases(d[required]), ]
  d$tests_z <- standardise(d$tests_log)
  d$cases_lag_z <- standardise(d$cases_log)
  d$positivity_z <- standardise(d$positive)
  d$vaccine_z <- standardise(d$fully_vaccinated_lag2)
  d <- eligible_countries(d[!d$exclude, ])
  d$policy <- centre(d$S_lag2, d$code)
  d
}

gamma_precision <- list(prec = list(prior = "loggamma", param = c(1, 0.00005)))
rt_adjustment <- c("logRt_lag1", "tests_z", "positivity_z", "vaccine_z",
                   "cases_lag_z", "positivity_missing")

fit_panel <- function(d, outcome, terms, family, random_slope = TRUE,
                      fixed_precision = 0.001, residual_prior = gamma_precision,
                      region_prior = gamma_precision, slope_prior = gamma_precision) {
  suppressPackageStartupMessages(library(INLA))
  d$country <- factor(d$code)
  d$slope_id <- as.integer(d$country)
  d$region_week <- as.integer(interaction(d$continent, d$week, drop = TRUE))
  fixed <- c("country", "policy", terms)
  stopifnot(nrow(d) > 0L, !anyNA(d[c(outcome, fixed, "region_week")]))
  effects <- "f(region_week, model = 'iid', hyper = region_prior, constr = FALSE)"
  if (random_slope) {
    effects <- c(effects, "f(slope_id, policy, model = 'iid', hyper = slope_prior, constr = FALSE)")
  }
  formula <- reformulate(c(fixed, effects), response = outcome, intercept = FALSE)
  if (family == "T") residual_prior$dof <- list(prior = "pc.dof", param = c(15, 0.5))
  fit <- inla(formula, data = d, family = family, scale = rep(1, nrow(d)),
              control.family = list(link = "identity", hyper = residual_prior),
              control.fixed = list(mean = 0, prec = fixed_precision),
              control.compute = list(waic = TRUE, dic = TRUE, config = TRUE),
              control.predictor = list(compute = TRUE), num.threads = "1:1")
  stopifnot(isTRUE(fit$ok), is.finite(fit$waic$waic), all(is.finite(fit$summary.fixed$mean)))
  fit
}

fit_transmission <- function(d, extra = character(), family = "T",
                             random_slope = TRUE, slope_prior = gamma_precision) {
  fit_panel(d, "logRt", c(rt_adjustment, extra), family,
            random_slope = random_slope, slope_prior = slope_prior)
}

rt_contrast <- function(beta) 100 * expm1(0.1 * beta)

model_summary <- function(fit, d, model, contrast = rt_contrast) {
  probs <- c(0.025, 0.5, 0.975)
  effect <- contrast(INLA::inla.qmarginal(probs, fit$marginals.fixed$policy))
  sd_q <- rep(NA_real_, 3L)
  if ("slope_id" %in% names(fit$summary.random)) {
    internal <- fit$internal.marginals.hyperpar
    j <- grep("precision.*slope_id", names(internal), ignore.case = TRUE)
    stopifnot(length(j) == 1L)
    sd_q <- exp(-0.5 * INLA::inla.qmarginal(rev(probs), internal[[j]]))
  }
  data.frame(model, countries = length(unique(d$code)), country_weeks = nrow(d),
             contrast = effect[2], lower = effect[1], upper = effect[3],
             slope_sd = sd_q[2], sd_lower = sd_q[1], sd_upper = sd_q[3],
             waic = fit$waic$waic, row.names = NULL)
}

joint_draws <- function(fit, selection, seed, n = 8000L) {
  labels <- unlist(Map(function(term, ids) paste0(term, ":", ids),
                       names(selection), selection), use.names = FALSE)
  batches <- split(seq_len(n), ceiling(seq_len(n) / 500))
  draws <- lapply(seq_along(batches), function(i) {
    samples <- INLA::inla.posterior.sample(length(batches[[i]]), fit, selection = selection,
                                          seed = seed + i, num.threads = "1:1",
                                          parallel.configs = FALSE)
    idx <- match(labels, rownames(samples[[1]]$latent))
    stopifnot(!anyNA(idx))
    t(vapply(samples, function(s) as.numeric(s$latent)[idx], numeric(length(idx))))
  })
  x <- do.call(rbind, draws)
  colnames(x) <- labels
  x
}

country_estimates <- function(fit, d, contrast = rt_contrast, seed = 391206L) {
  codes <- levels(factor(d$code))
  ids <- seq_along(codes)
  draws <- joint_draws(fit, list(policy = 1L, slope_id = ids), seed)
  beta <- sweep(draws[, -1L, drop = FALSE], 1L, draws[, 1L], "+")
  q <- apply(contrast(beta), 2L, quantile, probs = c(0.025, 0.5, 0.975))
  data.frame(code = codes, contrast = q[2, ], lower = q[1, ], upper = q[3, ],
             row.names = NULL)
}

run_analysis_1 <- function() {
  d <- transmission_panel()
  common <- fit_transmission(d, random_slope = FALSE)
  varying <- fit_transmission(d)
  models <- rbind(model_summary(common, d, "common"),
                  model_summary(varying, d, "country_specific"))
  write_result(models, "01_transmission_models.csv")
  write_result(country_estimates(varying, d), "01_country_estimates.csv")
}

if (sys.nframe() == 0L) run_analysis_1()
