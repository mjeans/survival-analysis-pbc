#!/usr/bin/env Rscript
# Run from the repository root. --check never overwrites the published results.
library(survival)
source("R/analysis.R")
source("R/figures.R")
source("R/report.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(!length(args) || identical(args, "--check"))
message(R.version.string, " | survival ", packageVersion("survival"))
a <- analyze(trial_data(survival::pbc))
files <- list("kaplan-meier.svg" = km_figure(a), "cox-models.svg" = cox_figure(a),
              "results.md" = report_lines(a))

if (!length(args)) dir.create("outputs", showWarnings = FALSE)
for (name in names(files)) {
  path <- file.path("outputs", name)
  lines <- enc2utf8(files[[name]])
  stopifnot(!anyNA(lines))
  if (length(args)) {
    saved <- readLines(path, encoding = "UTF-8")
    if (!identical(unname(lines), saved)) stop("Output mismatch: ", path)
    message("Verified ", path)
  } else {
    writeLines(lines, path, useBytes = TRUE)
    message("Wrote ", path)
  }
}
