# One record per randomized participant. Time zero is registration.
trial_data <- function(x) {
  fields <- c("id", "time", "status", "trt", "age", "bili", "albumin")
  stopifnot(is.data.frame(x), all(fields %in% names(x)),
            all(vapply(x[fields], is.numeric, logical(1))),
            !anyDuplicated(x$id))
  d <- x[!is.na(x$trt), fields, drop = FALSE]
  d <- d[order(d$id), ]
  stopifnot(setequal(d$id, seq_len(312)), all(is.finite(as.matrix(d))),
            all(d$time > 0), all(d$status %in% 0:2), all(d$trt %in% 1:2),
            all(d$age > 0), all(d$bili > 0), all(d$albumin > 0))
  rownames(d) <- NULL
  transform(d,
    active = as.integer(trt == 1),
    year = time / 365.25,
    composite = status != 0,
    death = status == 2,
    state = factor(status, levels = 0:2, labels = c("Censored", "Transplant", "Death")),
    age10 = age / 10,
    log_bili = log2(bili)
  )
}

arm_summary <- function(d, horizon) {
  stopifnot(max(d$year) >= horizon)
  # Logical event -> Kaplan-Meier. Factor with censoring first -> Aalen-Johansen.
  km <- survfit(Surv(year, composite) ~ 1, data = d, conf.type = "log-log")
  aj <- survfit(Surv(year, state) ~ 1, data = d)
  area <- summary(km, rmean = horizon)$table
  list(km = km, aj = aj, rmst = area[["rmean"]], se = area[["se(rmean)"]],
       counts = table(d$state))
}

analyze <- function(d) {
  horizon <- 5
  arms <- list(drug = arm_summary(d[d$active == 1, ], horizon),
               placebo = arm_summary(d[d$active == 0, ], horizon))
  # Use the full observed follow-up here, not just the first five years.
  # The death model removes transplant recipients at their transplant times.
  fit <- function(formula) coxph(formula, data = d, ties = "efron", x = TRUE,
                                  na.action = na.fail)
  models <- list(
    crude = fit(Surv(year, composite) ~ active),
    adjusted = fit(Surv(year, composite) ~ active + age10 + log_bili + albumin),
    cause = fit(Surv(year, death) ~ active)
  )
  diff_days <- (arms$drug$rmst - arms$placebo$rmst) * 365.25
  se_days <- sqrt(arms$drug$se^2 + arms$placebo$se^2) * 365.25
  list(arms = arms, horizon = horizon, models = models,
       ph = lapply(models, cox.zph, transform = "km"),
       logrank = survdiff(Surv(year, composite) ~ active, data = d),
       contrast = c(estimate = diff_days, se = se_days,
                    lower = diff_days - qnorm(.975) * se_days,
                    upper = diff_days + qnorm(.975) * se_days))
}

# One source of estimates for the report and the forest plot.
cox_rows <- function(a) {
  terms <- c(active = "D-penicillamine vs placebo", age10 = "Age, per 10 years",
             log_bili = "Bilirubin, per doubling", albumin = "Albumin, per 1 g/dL")
  do.call(rbind, lapply(names(a$models), function(key) {
    fit <- a$models[[key]]
    b <- coef(fit)
    delta <- qnorm(.975) * sqrt(diag(vcov(fit)))
    data.frame(model = key, term = unname(terms[names(b)]), hr = exp(b),
               lower = exp(b - delta), upper = exp(b + delta),
               p = summary(fit)$coefficients[, "Pr(>|z|)"], row.names = NULL)
  }))
}
