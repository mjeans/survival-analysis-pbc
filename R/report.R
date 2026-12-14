# Generate aggregate-only Markdown from the same fitted objects as the figures.
report_lines <- function(a) {
  fmt <- function(x, digits = 1) {
    formatC(x, format = "f", digits = digits, decimal.mark = ".")
  }
  p_text <- function(x) ifelse(x < 0.001, "<0.001", fmt(x, 3))
  interval <- function(lower, upper, digits = 1) {
    paste(fmt(lower, digits), "to", fmt(upper, digits))
  }
  arm_names <- c(drug = "D-penicillamine", placebo = "Placebo")
  model_names <- c(crude = "Composite, unadjusted",
                   adjusted = "Composite, adjusted",
                   cause = "Death cause-specific")
  term_names <- c(active = "Treatment assignment", age10 = "Age, per 10 years",
                  log_bili = "Bilirubin, per doubling", albumin = "Albumin, per 1 g/dL",
                  GLOBAL = "Global")
  keys <- names(arm_names)
  n_total <- sum(vapply(a$arms, function(x) sum(x$counts), numeric(1)))

  counts <- vapply(keys, function(key) {
    z <- a$arms[[key]]$counts
    paste0("| ", arm_names[[key]], " | ", sum(z), " | ", z[["Censored"]],
           " | ", z[["Transplant"]], " | ", z[["Death"]], " | ",
           z[["Transplant"]] + z[["Death"]], " |")
  }, character(1))

  km_rows <- unlist(lapply(keys, function(key) {
    z <- summary(a$arms[[key]]$km, times = c(1, 3, a$horizon), extend = FALSE)
    paste0("| ", arm_names[[key]], " | ", fmt(z$time, 0), " | ", z$n.risk,
           " | ", fmt(100 * z$surv), "% | ",
           interval(100 * z$lower, 100 * z$upper), "% |")
  }), use.names = FALSE)

  rmst_rows <- vapply(keys, function(key) {
    z <- a$arms[[key]]
    paste0("| ", arm_names[[key]], " | ", fmt(365.25 * z$rmst),
           " | ", fmt(365.25 * z$se), " |")
  }, character(1))

  aj_rows <- vapply(keys, function(key) {
    z <- summary(a$arms[[key]]$aj, times = a$horizon, extend = FALSE)$pstate
    stopifnot(nrow(z) == 1L, all(c("(s0)", "Transplant", "Death") %in% colnames(z)))
    paste0("| ", arm_names[[key]], " | ", fmt(100 * z[1, "(s0)"]),
           "% | ", fmt(100 * z[1, "Transplant"]), "% | ",
           fmt(100 * z[1, "Death"]), "% |")
  }, character(1))

  cr <- cox_rows(a)
  model_rows <- paste0("| ", unname(model_names[cr$model]), " | ", cr$term,
                       " | ", fmt(cr$hr, 2), " | ", interval(cr$lower, cr$upper, 2),
                       " | ", p_text(cr$p), " |")
  ph_rows <- unlist(lapply(names(a$ph), function(key) {
    z <- a$ph[[key]]$table
    paste0("| ", model_names[[key]], " | ", unname(term_names[rownames(z)]),
           " | ", fmt(z[, "chisq"], 2), " | ", fmt(z[, "df"], 0),
           " | ", p_text(z[, "p"]), " |")
  }), use.names = FALSE)
  lr_df <- length(a$logrank$n) - 1L
  lr_p <- pchisq(a$logrank$chisq, df = lr_df, lower.tail = FALSE)

  c(
    "# PBC survival and competing risks results", "",
    "This historical randomized-cohort reanalysis separates three questions: time alive without transplant, the probability of death before transplant, and the instantaneous death hazard among participants still alive without transplant. It is a reproducible methods case study, not a new clinical trial or treatment recommendation.", "",
    "## Cohort and recorded endpoints", "",
    paste0("The analysis includes all ", n_total,
           " participants with a recorded randomized assignment. Nonrandomized participants are excluded. The selected baseline covariates are complete in this cohort; no imputation or covariate-based exclusions are used."), "",
    "| Assignment | Participants | Censored | Transplant first | Death first | Death or transplant |",
    "|---|---:|---:|---:|---:|---:|", counts, "",
    "Endpoint counts use the full recorded follow-up. Time starts at registration and ends at the first recorded death, transplant, or censoring. One year is 365.25 days.", "",
    "## Transplant-free survival", "",
    "Kaplan-Meier treats either death or transplant as an event. Numbers at risk are those still under observation and event-free just before the landmark. Intervals are pointwise 95% log-log confidence intervals, not simultaneous bands.", "",
    "![Kaplan-Meier transplant-free survival by randomized assignment](kaplan-meier.svg)", "",
    "| Assignment | Years | At risk | Event-free probability | 95% CI |",
    "|---|---:|---:|---:|---|", km_rows, "",
    paste0("The full-follow-up log-rank test gives chi-square ", fmt(a$logrank$chisq, 3),
           " on ", lr_df, " degree of freedom (p = ", p_text(lr_p),
           "). This test is not restricted to the five-year horizon used below."), "",
    "## Restricted mean transplant-free time", "",
    paste0("Restricted mean survival time integrates the event-free curve through ",
           fmt(a$horizon, 0), " years (", fmt(a$horizon * 365.25, 2),
           " days). It summarizes expected time alive without transplant within that window."), "",
    "| Assignment | RMST, days | Standard error, days |",
    "|---|---:|---:|", rmst_rows, "",
    paste0("**D-penicillamine minus placebo: ", fmt(a$contrast[["estimate"]]),
           " days** (SE ", fmt(a$contrast[["se"]]), "; normal 95% CI ",
           interval(a$contrast[["lower"]], a$contrast[["upper"]]),
           " days). The difference variance adds the two independent-arm variances."), "",
    "The interval is compatible with both shorter and longer transplant-free time. These results do not establish treatment benefit or equivalence.", "",
    "## Competing endpoints at five years", "",
    "Aalen-Johansen estimates separate death before transplant from transplant before death. The event-free probability and the two cumulative incidences sum to one before rounding.", "",
    "| Assignment | Alive without transplant | Transplant first | Death first |",
    "|---|---:|---:|---:|", aj_rows, "",
    "These are first-event probabilities. The dataset does not follow mortality after transplantation, so the death column is not overall mortality. Treating transplantation as ordinary censoring in a death-only Kaplan-Meier curve would not estimate this observed death cumulative incidence.", "",
    "## Cox models over full follow-up", "",
    "All models use Efron handling of tied event times. The adjusted composite model includes assignment, age per 10 years, bilirubin on a log2 scale, and albumin per 1 g/dL. Each reported interval is a model-based 95% Wald interval.", "",
    "![Cox model hazard ratios and confidence intervals](cox-models.svg)", "",
    "| Model | Contrast | Hazard ratio | 95% CI | p-value |",
    "|---|---|---:|---|---:|", model_rows, "",
    "The cause-specific death model removes participants from the risk set at transplantation. Its hazard ratio compares death rates among participants still alive without transplant; it is not a risk ratio or a ratio of cumulative incidences. Baseline biomarker coefficients are adjusted associations, not effects of changing a biomarker or diet.", "",
    "## Proportional hazards checks", "",
    "Scaled Schoenfeld residual score tests use the Kaplan-Meier time transform. Global rows test the model jointly; the other rows test individual terms.", "",
    "| Model | Term | Chi-square | df | p-value |",
    "|---|---|---:|---:|---:|", ph_rows, "",
    "Nonsignificant tests do not prove proportional hazards. They also do not check the assumed linear age and albumin effects or the log-linear bilirubin effect.", "",
    "## Interpretation and limits", "",
    "- This is a historical single-center cohort. Results are not automatically transportable to current patients, treatments, or transplantation practices.",
    "- KM, RMST, and cumulative-incidence interpretation rely on appropriate independent observation/censoring assumptions. Modeling a competing event explicitly does not remove ordinary loss-to-follow-up concerns.",
    "- Five-year summaries and full-follow-up hazard models target different quantities. Their treatment contrasts need not point in the same direction.",
    "- This compact specification is a transparent secondary analysis, not an externally preregistered confirmatory protocol. Intervals and p-values are unadjusted for multiple summaries.", "",
    "## Reproduction", "",
    "The report contains aggregate results only and is generated from the same fitted objects as the figures. See the [project README](../README.md) for data provenance, commands, and checks, and the [analysis source](../R/analysis.R) for endpoint construction and model specifications."
  )
}
