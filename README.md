# Transplant-free survival in the Mayo PBC trial

**What changes when a liver transplant happens before death?** In this historical trial, follow-up ends at the first of those two events or at censoring. Counting transplants as events answers a different question from counting deaths before transplant.

[Results and diagnostics](outputs/results.md) · [Analysis in R](R/analysis.R) · [Methods and data](METHODS.md) · [Validation tests](tests/validate.R)

## Who was alive without a transplant at five years?

Among 312 randomized participants with primary biliary cholangitis (PBC), the estimated probability was **67.0% with D-penicillamine and 67.5% with placebo**. The curves separate slightly early on and nearly meet at five years.

![Kaplan–Meier curves of transplant-free survival with pointwise confidence bands and yearly risk sets. At five years, 82 and 77 participants remain at risk.](outputs/kaplan-meier.svg)

A single time point misses what happened earlier. Integrating the curves over five years gives **1,536 versus 1,504 days** alive without transplant on average. The estimated difference was **+32 days** (95% CI: −84 to +148). The data are compatible with both less and more time without a transplant on treatment. They do not establish equivalence.

## What happened to the other third?

In the D-penicillamine arm, the estimated five-year probability of **either** event was 33.0%. It would be misleading to call that a 33% mortality risk. The Aalen–Johansen estimates separate the two possible first events:

| At five years | D-penicillamine | Placebo |
|:---|---:|---:|
| Alive without transplant | 67.0% | 67.5% |
| Death before transplant | 28.4% | 28.2% |
| Transplant before death | 4.6% | 4.2% |

These are estimated probabilities, not raw counts divided by enrollment. Rounding can leave a column just short of 100%. The data do not tell us how long participants survived after transplantation.

## How does adjustment change the comparison?

Over all recorded follow-up, the treatment hazard ratio for death or transplant was **1.06** (95% CI 0.76–1.47). With baseline age, bilirubin and albumin in the model, it was **0.93** (0.66–1.30). Both intervals include 1. Moving across 1 after adjustment does not establish a reversal in treatment effect.

![Cox regression forest plot. All treatment intervals span one, including the cause-specific death model.](outputs/cox-models.svg)

The last row asks about the hazard of death among participants who are still alive without a transplant. It does not estimate the probability of dying by five years. The [full results](outputs/results.md) include the log-rank test, proportional hazards diagnostics and model limitations.

## Reproduce the results

The only package needed beyond base R is [survival](https://cran.r-project.org/package=survival), which includes the [Mayo Clinic PBC dataset](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/pbc.html). Reference run: R 4.6.2 and survival 3.8-12. From the repository root:

~~~sh
Rscript --vanilla tests/validate.R
Rscript --vanilla run.R --check
~~~

The first command independently reconstructs risk sets, survival curves, cumulative incidence, restricted means and their standard errors. It also checks each Cox fit against an explicit Efron-ties refit. The second rebuilds both figures and the report in memory and compares them with the published files. To regenerate the files, run `Rscript --vanilla run.R` without `--check`.

[Continuous validation](.github/workflows/validate.yml) runs both commands on the frozen Windows reference (R 4.6.2 with its bundled survival 3.8-12 and Matrix 1.7-6) and the current R release on Linux. The first checks reproducibility; the second detects compatibility changes.

[Review the checks on GitHub Actions](https://github.com/mjeans/survival-analysis-pbc/actions/workflows/validate.yml) · [Cite this project](CITATION.cff) · [MIT license](LICENSE)

This is an independent methods demonstration using historical data, not a new clinical trial or treatment recommendation. The license covers this project's code and documentation. The underlying data remain with their source and are not redistributed here.
