# Analysis decisions

[Overview](README.md) · [Numerical results](outputs/results.md) · [R implementation](R/analysis.R)

## From 418 records to 312 randomized participants

The [Mayo Clinic PBC data dictionary](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/pbc.html) describes recruitment in 1974–1984. Of 424 eligible patients, 312 entered the trial. The file also contains 106 of 112 nonparticipants. They have no randomized assignment and are **not** additional placebo recipients.

Use the baseline `survival::pbc` file only. Including visits from [pbcseq](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/pbcseq.html) would change the follow-up and require a different data structure. The code filters on observed assignment, checks the expected participant IDs independently of row order and stops on invalid or missing analysis fields.

| Field | Definition used here |
|---|---|
| `trt` | Compare assignment to D-penicillamine (1) with placebo (2), regardless of adherence. |
| `time` | Days since registration to the first recorded event or censoring; divide by 365.25. The analysis cutoff was July 1986. |
| `status` | 0 = censored, 1 = transplant first, 2 = death first. |
| `age`, `bili`, `albumin` | Baseline age in years, serum bilirubin in mg/dL and serum albumin in g/dL. |

## One transplant, three roles

Suppose a participant receives a transplant at year three. Until that moment, they contribute time at risk to every analysis.

1. **Transplant-free survival:** they have an event at year three. The Kaplan–Meier curve steps down. For the five-year restricted mean, they contribute three event-free years.
2. **Death before transplant:** they enter the transplant state at year three. The Aalen–Johansen estimator assigns probability to transplantation, not to death. The two first-event probabilities and the probability of neither event sum to one.
3. **Cause-specific death hazard:** at year three they leave the risk set without a death. This is coded like censoring in the Cox model. Applying one minus Kaplan–Meier to this death-only coding would not give the observed cumulative incidence of death before transplant.

None of these approaches recovers survival after transplantation.

## Estimation and uncertainty

- **Five years** is a common reporting window for this example, not a claim about the original protocol. At that point 82 of 158 and 77 of 154 participants remain at risk. A longer window would rely more on sparse late risk sets.
- **Kaplan–Meier and Aalen–Johansen:** use [survfit](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/survfit.formula.html) with a logical event indicator and a factor endpoint, respectively. Risk sets are taken immediately before each event time. Ordinary censoring is assumed independent of subsequent outcomes within arms. Kaplan–Meier intervals use Greenwood variance and the log-log transformation.
- **Restricted mean survival time:** integrate the step function from registration to year five. For independent arms, add the variances and use a normal interval for the difference. The [tests](tests/validate.R) also compute the variance directly by weighting each Greenwood increment by the squared area remaining under the curve.
- **Full follow-up:** compare the composite outcome using an unweighted log-rank test and [Cox regression](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/coxph.html) with Efron ties. The adjusted model illustrates a small, interpretable set of baseline predictors. Age and albumin enter linearly on the log-hazard scale; log base 2 transforms bilirubin so that one unit means a doubling. No stepwise selection or post-baseline predictors are used.
- **Diagnostics:** [scaled Schoenfeld residual tests](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/cox.zph.html) assess time trends in coefficients. They cannot prove proportionality or validate functional form. The restricted mean provides a comparison that does not rely on proportional hazards.

The composite combines events with different clinical meanings. Transplant availability and selection can also change over time. Use this historical single-center reanalysis to study methods, not to infer current treatment effectiveness.

**Source credit:** T. Therneau and P. Grambsch, *Modeling Survival Data: Extending the Cox Model* (Springer, 2000), as credited in the R data documentation. Use `citation("survival")` for the installed software reference.
