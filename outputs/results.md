# PBC survival and competing risks results

This historical randomized-cohort reanalysis separates three questions: time alive without transplant, the probability of death before transplant, and the instantaneous death hazard among participants still alive without transplant. It is a reproducible methods case study, not a new clinical trial or treatment recommendation.

## Cohort and recorded endpoints

The analysis includes all 312 participants with a recorded randomized assignment. Nonrandomized participants are excluded. The selected baseline covariates are complete in this cohort; no imputation or covariate-based exclusions are used.

| Assignment | Participants | Censored | Transplant first | Death first | Death or transplant |
|---|---:|---:|---:|---:|---:|
| D-penicillamine | 158 | 83 | 10 | 65 | 75 |
| Placebo | 154 | 85 | 9 | 60 | 69 |

Endpoint counts use the full recorded follow-up. Time starts at registration and ends at the first recorded death, transplant, or censoring. One year is 365.25 days.

## Transplant-free survival

Kaplan-Meier treats either death or transplant as an event. Numbers at risk are those still under observation and event-free just before the landmark. Intervals are pointwise 95% log-log confidence intervals, not simultaneous bands.

![Kaplan-Meier transplant-free survival by randomized assignment](kaplan-meier.svg)

| Assignment | Years | At risk | Event-free probability | 95% CI |
|---|---:|---:|---:|---|
| D-penicillamine | 1 | 149 | 94.3% | 89.3 to 97.0% |
| D-penicillamine | 3 | 124 | 79.7% | 72.5 to 85.2% |
| D-penicillamine | 5 | 82 | 67.0% | 58.8 to 73.9% |
| Placebo | 1 | 141 | 91.6% | 85.9 to 95.0% |
| Placebo | 3 | 116 | 77.2% | 69.7 to 83.0% |
| Placebo | 5 | 77 | 67.5% | 59.3 to 74.5% |

The full-follow-up log-rank test gives chi-square 0.121 on 1 degree of freedom (p = 0.728). This test is not restricted to the five-year horizon used below.

## Restricted mean transplant-free time

Restricted mean survival time integrates the event-free curve through 5 years (1826.25 days). It summarizes expected time alive without transplant within that window.

| Assignment | RMST, days | Standard error, days |
|---|---:|---:|
| D-penicillamine | 1535.9 | 39.9 |
| Placebo | 1504.1 | 43.6 |

**D-penicillamine minus placebo: 31.8 days** (SE 59.1; normal 95% CI -84.0 to 147.7 days). The difference variance adds the two independent-arm variances.

The interval is compatible with both shorter and longer transplant-free time. These results do not establish treatment benefit or equivalence.

## Competing endpoints at five years

Aalen-Johansen estimates separate death before transplant from transplant before death. The event-free probability and the two cumulative incidences sum to one before rounding.

| Assignment | Alive without transplant | Transplant first | Death first |
|---|---:|---:|---:|
| D-penicillamine | 67.0% | 4.6% | 28.4% |
| Placebo | 67.5% | 4.2% | 28.2% |

These are first-event probabilities. The dataset does not follow mortality after transplantation, so the death column is not overall mortality. Treating transplantation as ordinary censoring in a death-only Kaplan-Meier curve would not estimate this observed death cumulative incidence.

## Cox models over full follow-up

All models use Efron handling of tied event times. The adjusted composite model includes assignment, age per 10 years, bilirubin on a log2 scale, and albumin per 1 g/dL. Each reported interval is a model-based 95% Wald interval.

![Cox model hazard ratios and confidence intervals](cox-models.svg)

| Model | Contrast | Hazard ratio | 95% CI | p-value |
|---|---|---:|---|---:|
| Composite, unadjusted | D-penicillamine vs placebo | 1.06 | 0.76 to 1.47 | 0.728 |
| Composite, adjusted | D-penicillamine vs placebo | 0.93 | 0.66 to 1.30 | 0.670 |
| Composite, adjusted | Age, per 10 years | 1.25 | 1.07 to 1.47 | 0.005 |
| Composite, adjusted | Bilirubin, per doubling | 1.96 | 1.73 to 2.21 | <0.001 |
| Composite, adjusted | Albumin, per 1 g/dL | 0.35 | 0.23 to 0.52 | <0.001 |
| Death cause-specific | D-penicillamine vs placebo | 1.06 | 0.75 to 1.50 | 0.749 |

The cause-specific death model removes participants from the risk set at transplantation. Its hazard ratio compares death rates among participants still alive without transplant; it is not a risk ratio or a ratio of cumulative incidences. Baseline biomarker coefficients are adjusted associations, not effects of changing a biomarker or diet.

## Proportional hazards checks

Scaled Schoenfeld residual score tests use the Kaplan-Meier time transform. Global rows test the model jointly; the other rows test individual terms.

| Model | Term | Chi-square | df | p-value |
|---|---|---:|---:|---:|
| Composite, unadjusted | Treatment assignment | 0.29 | 1 | 0.587 |
| Composite, unadjusted | Global | 0.29 | 1 | 0.587 |
| Composite, adjusted | Treatment assignment | 0.25 | 1 | 0.620 |
| Composite, adjusted | Age, per 10 years | 1.07 | 1 | 0.301 |
| Composite, adjusted | Bilirubin, per doubling | 0.34 | 1 | 0.561 |
| Composite, adjusted | Albumin, per 1 g/dL | 1.97 | 1 | 0.160 |
| Composite, adjusted | Global | 4.09 | 4 | 0.393 |
| Death cause-specific | Treatment assignment | 0.61 | 1 | 0.434 |
| Death cause-specific | Global | 0.61 | 1 | 0.434 |

Nonsignificant tests do not prove proportional hazards. They also do not check the assumed linear age and albumin effects or the log-linear bilirubin effect.

## Interpretation and limits

- This is a historical single-center cohort. Results are not automatically transportable to current patients, treatments, or transplantation practices.
- KM, RMST, and cumulative-incidence interpretation rely on appropriate independent observation/censoring assumptions. Modeling a competing event explicitly does not remove ordinary loss-to-follow-up concerns.
- Five-year summaries and full-follow-up hazard models target different quantities. Their treatment contrasts need not point in the same direction.
- This compact specification is a transparent secondary analysis, not an externally preregistered confirmatory protocol. Intervals and p-values are unadjusted for multiple summaries.

## Reproduction

The report contains aggregate results only and is generated from the same fitted objects as the figures. See the [project README](../README.md) for data provenance, commands, and checks, and the [analysis source](../R/analysis.R) for endpoint construction and model specifications.
