#!/usr/bin/env Rscript
# Run from the repository root. References below use direct risk-set arithmetic.
library(survival)
source("R/analysis.R")

checks <- 0L
check <- function(label, code) {
  tryCatch(force(code), error = function(e) {
    stop(sprintf("FAIL [%s]: %s", label, conditionMessage(e)), call. = FALSE)
  })
  checks <<- checks + 1L
  cat(sprintf("ok %02d - %s\n", checks, label))
}
close_to <- function(actual, expected, tolerance = 1e-8) {
  stopifnot(length(actual) == length(expected),
            all(is.finite(actual)), all(is.finite(expected)))
  if (!isTRUE(all.equal(as.numeric(actual), as.numeric(expected),
                       tolerance = tolerance))) {
    stop(sprintf("numeric mismatch: actual %s; expected %s",
                 paste(signif(actual, 9), collapse = ", "),
                 paste(signif(expected, 9), collapse = ", ")))
  }
}
reject <- function(code) {
  failed <- inherits(tryCatch({ force(code); NULL }, error = identity), "error")
  if (!failed) stop("invalid input was accepted")
}

# Independent product-limit and two-cause Aalen-Johansen recursion. All tied
# events use the risk set immediately before that time, including tied censors.
direct_curve <- function(z) {
  times <- sort(unique(z$year))
  out <- data.frame(time = times, risk = 0, tx = 0, death = 0,
                    survival = 0, transplant = 0, mortality = 0)
  s <- 1; ft <- 0; fd <- 0
  for (i in seq_along(times)) {
    t <- times[i]
    n <- sum(z$year >= t)
    dt <- sum(z$year == t & z$status == 1)
    dd <- sum(z$year == t & z$status == 2)
    ft <- ft + s * dt / n
    fd <- fd + s * dd / n
    s <- s * (1 - (dt + dd) / n)
    out[i, -1] <- c(n, dt, dd, s, ft, fd)
  }
  out
}
step_value <- function(curve, at, column, initial = 1) {
  c(initial, curve[[column]])[findInterval(at, curve$time) + 1L]
}
direct_rmst <- function(curve, tau) {
  stopifnot(tau > 0, tau <= max(curve$time))
  grid <- c(0, curve$time[curve$time > 0 & curve$time < tau], tau)
  left <- head(grid, -1); right <- tail(grid, -1)
  s <- step_value(curve, left, "survival")
  area <- sum((right - left) * s)
  variance <- 0
  for (i in which(curve$time <= tau & curve$tx + curve$death > 0)) {
    # Delta-method covariance of integrated KM: squared remaining area times
    # the Greenwood increment, not the variance of S(tau) times tau squared.
    remaining <- sum(pmax(0, right - pmax(left, curve$time[i])) * s)
    n <- curve$risk[i]; events <- curve$tx[i] + curve$death[i]
    if (n == events) {
      close_to(remaining, 0)
    } else {
      variance <- variance + remaining^2 * events / (n * (n - events))
    }
  }
  c(mean = area, se = sqrt(variance))
}

check("independent reference handles tied censoring and both event types", {
  tiny <- data.frame(year = c(1, 1, 2, 3), status = c(2, 0, 1, 0))
  ref <- direct_curve(tiny)
  close_to(ref$risk, c(4, 2, 1))
  close_to(ref$survival, c(.75, .375, .375))
  close_to(ref$transplant, c(0, .375, .375))
  close_to(ref$mortality, c(.25, .25, .25))
  close_to(direct_rmst(ref, 3), c(2.125, sqrt(.17578125)))
})

d <- trial_data(survival::pbc)
a <- analyze(d)
tau <- 5
check("randomized cohort and event coding", {
  stopifnot(is.data.frame(d), nrow(d) == 312L, !anyDuplicated(d$id),
            identical(sort(as.integer(d$id)), 1:312),
            all(d$trt %in% c(1, 2)), is.integer(d$active),
            is.logical(d$composite), is.logical(d$death),
            identical(levels(d$state), c("Censored", "Transplant", "Death")))
  close_to(d$active, as.integer(d$trt == 1))
  close_to(as.integer(d$composite), as.integer(d$status != 0))
  close_to(as.integer(d$death), as.integer(d$status == 2))
  close_to(as.integer(d$state), d$status + 1)
  close_to(d$year, d$time / 365.25)
  original <- survival::pbc[match(d$id, survival::pbc$id), ]
  for (v in c("time", "status", "trt", "age", "bili", "albumin")) {
    close_to(d[[v]], original[[v]])
  }
})
check("source row order cannot change the analytic cohort", {
  reversed <- trial_data(survival::pbc[nrow(survival::pbc):1, ])
  x <- d[order(d$id), ]; y <- reversed[order(reversed$id), ]
  rownames(x) <- rownames(y) <- NULL
  stopifnot(isTRUE(all.equal(x, y, check.attributes = TRUE)))
})
check("ineligible IDs, duplicate IDs, and malformed coding are rejected", {
  bad <- survival::pbc; bad$id[1] <- 99999; reject(trial_data(bad))
  bad <- survival::pbc; bad$id[1] <- 313
  bad <- bad[-which(survival::pbc$id == 313), ]; reject(trial_data(bad))
  reject(trial_data(rbind(survival::pbc, survival::pbc[1, ])))
  bad <- survival::pbc; bad$status[1] <- 3; reject(trial_data(bad))
  bad <- survival::pbc; bad$trt[1] <- 0; reject(trial_data(bad))
  for (v in c("time", "bili")) {
    bad <- survival::pbc; bad[[v]][1] <- 0; reject(trial_data(bad))
    bad[[v]][1] <- -1; reject(trial_data(bad))
  }
})
check("missing modeled inputs in randomized patients are not silently dropped", {
  for (v in c("id", "time", "status", "trt", "age", "bili", "albumin")) {
    bad <- survival::pbc; bad[[v]][1] <- NA; reject(trial_data(bad))
  }
  reject(trial_data(survival::pbc[, names(survival::pbc) != "albumin"]))
})

stopifnot(identical(sort(names(a$arms)), c("drug", "placebo")))
for (arm in names(a$arms)) {
  z <- d[d$active == as.integer(arm == "drug"), ]
  ref <- direct_curve(z)
  arm_fit <- a$arms[[arm]]
  check(paste(arm, "KM risk sets, event counts, and product-limit arithmetic"), {
    stopifnot(inherits(arm_fit$km, "survfit"), max(z$year) >= tau)
    close_to(arm_fit$km$time, ref$time)
    close_to(arm_fit$km$n.risk, ref$risk)
    close_to(arm_fit$km$n.event, ref$tx + ref$death)
    close_to(arm_fit$km$surv, ref$survival)
    close_to(summary(arm_fit$km, times = tau)$surv,
             step_value(ref, tau, "survival"))
    stopifnot(all(diff(arm_fit$km$surv) <= 1e-12),
              all(arm_fit$km$lower <= arm_fit$km$surv + 1e-12, na.rm = TRUE),
              all(arm_fit$km$upper >= arm_fit$km$surv - 1e-12, na.rm = TRUE))
  })
  check(paste(arm, "AJ separates transplant and death and conserves probability"), {
    fit <- arm_fit$aj
    stopifnot(inherits(fit, "survfitms"), length(fit$states) == 3L)
    causes <- match(c("Transplant", "Death"), fit$states)
    stopifnot(!anyNA(causes))
    initial <- setdiff(seq_along(fit$states), causes)
    close_to(fit$time, ref$time)
    close_to(fit$n.risk[, initial], ref$risk)
    close_to(fit$pstate[, initial], ref$survival)
    close_to(fit$pstate[, causes[1]], ref$transplant)
    close_to(fit$pstate[, causes[2]], ref$mortality)
    close_to(rowSums(fit$pstate), rep(1, nrow(ref)))
    at_five <- summary(fit, times = tau)$pstate
    close_to(at_five[1, c(initial, causes)],
             c(step_value(ref, tau, "survival"),
               step_value(ref, tau, "transplant", 0),
               step_value(ref, tau, "mortality", 0)))
    naive <- z; naive$status[naive$status == 1] <- 0
    naive_death <- 1 - step_value(direct_curve(naive), tau, "survival")
    stopifnot(step_value(ref, tau, "mortality", 0) <= naive_death + 1e-12)
  })
  check(paste(arm, "five-year RMST and its SE match direct integration"), {
    expected <- direct_rmst(ref, tau)
    close_to(arm_fit$rmst, expected["mean"])
    close_to(arm_fit$se, expected["se"])
    stopifnot(arm_fit$rmst > 0, arm_fit$rmst <= tau, arm_fit$se > 0)
  })
}

model_data <- transform(d, age10 = age / 10, log_bili = log2(bili))
formulas <- list(crude = Surv(year, composite) ~ active,
                 adjusted = Surv(year, composite) ~ active + age10 + log_bili + albumin,
                 cause = Surv(year, death) ~ active)
stopifnot(setequal(names(a$models), names(formulas)),
          setequal(names(a$ph), names(formulas)))
for (name in names(formulas)) {
  fit <- a$models[[name]]
  stopifnot(identical(fit$method, "efron"))
  expected <- coxph(formulas[[name]], data = model_data, ties = "efron", x = TRUE)
  check(paste(name, "Cox outcome, coefficient direction, covariance, and Wald CI"), {
    stopifnot(inherits(fit, "coxph"), fit$n == nrow(d),
              identical(names(coef(fit)), names(coef(expected))))
    close_to(fit$nevent, if (name == "cause") sum(d$death) else sum(d$composite))
    close_to(coef(fit), coef(expected))
    close_to(vcov(fit), vcov(expected))
    close_to(fit$loglik, expected$loglik)
    b <- coef(expected)["active"]; se <- sqrt(vcov(expected)["active", "active"])
    close_to(summary(fit)$conf.int["active", c("exp(coef)", "lower .95", "upper .95")],
             exp(c(b, b - qnorm(.975) * se, b + qnorm(.975) * se)))
    flipped <- model_data; flipped$active <- 1 - flipped$active
    reverse_fit <- coxph(formulas[[name]], data = flipped, ties = "efron")
    close_to(exp(coef(fit)["active"]), 1 / exp(coef(reverse_fit)["active"]))
  })
  check(paste(name, "PH diagnostics correspond to the fitted endpoint and model"), {
    ph <- a$ph[[name]]
    stopifnot(inherits(ph, "cox.zph"), "GLOBAL" %in% rownames(ph$table),
              all(is.finite(ph$table)), all(ph$table[, "p"] >= 0),
              all(ph$table[, "p"] <= 1), all(ph$table[, "df"] > 0))
    ref_ph <- cox.zph(expected, transform = ph$transform)
    close_to(ph$table, ref_ph$table, tolerance = 1e-7)
  })
}
check("log-rank statistic matches independent tied-risk-set score and variance", {
  score <- variance <- 0
  for (t in sort(unique(d$year[d$composite]))) {
    at_risk <- d$year >= t
    n <- sum(at_risk); n_drug <- sum(at_risk & d$active == 1)
    event <- d$year == t & d$composite
    events <- sum(event); drug_events <- sum(event & d$active == 1)
    score <- score + drug_events - events * n_drug / n
    if (n > 1) variance <- variance + events * (n_drug / n) *
      (1 - n_drug / n) * (n - events) / (n - 1)
  }
  stopifnot(inherits(a$logrank, "survdiff"), variance > 0)
  close_to(a$logrank$chisq, score^2 / variance)
  close_to(sum(a$logrank$obs), sum(d$composite))
  close_to(sum(a$logrank$n), nrow(d))
})
check("analytic results are invariant to participant row order", {
  reversed <- analyze(d[nrow(d):1, ])
  for (arm in names(a$arms)) {
    close_to(a$arms[[arm]]$rmst, reversed$arms[[arm]]$rmst)
    close_to(a$arms[[arm]]$se, reversed$arms[[arm]]$se)
  }
  for (name in names(a$models)) close_to(coef(a$models[[name]]), coef(reversed$models[[name]]))
  close_to(a$logrank$chisq, reversed$logrank$chisq)
})
cat(sprintf("PASS: %d validation groups; no participant-level records written.\n", checks))
