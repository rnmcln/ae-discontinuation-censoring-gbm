# Incomplete survival follow-up after treatment discontinuation in glioblastoma trials

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24534426.svg)](https://doi.org/10.5281/zenodo.24534426)

Simulation code, results and audit data for a study of what happens to survival estimates and efficacy decisions in small glioblastoma trials when some patients are no longer followed for survival after they stop treatment.

## Contents

**Simulation.** A treatment cohort (60 patients in the reference setting) is compared with an external control cohort (180 patients) or with a 12-month survival benchmark. Median survival is 9 months, as in recurrent glioblastoma. Patients can stop treatment during the first 12 months. Stopping can mark a poorer prognosis that was already present (`link`), and mortality can change after stopping (`psi`). A proportion of patients who stop are lost to survival follow-up (`cond_loss`). The estimand follows the treatment-policy strategy of ICH E9(R1).

**Audit.** Reporting of toxicity-related treatment stops and survival follow-up in 80 phase II trials in adults with high-grade glioma (2015 to 2025), with registry records for 67 trials and posted protocols for 20.

## Main results

| Mortality multiplier after stopping | Cohort loss at which median survival is overestimated by 1 month | Cohort loss at which 5% of external-control comparisons falsely declare benefit | ... 10% |
|---|---|---|---|
| 1.5 | 26.6% | 13.7% | 28.0% |
| 2 | 18.9% | 9.9% | 19.9% |
| 3 | 13.4% | 7.8% | 15.2% |

- Vital status of the whole cohort could be derived for 24 of 80 trials; the median proportion with unknown status was 2.9% (range 0% to 23.2%).
- Survival follow-up after a toxicity-related stop was planned in 16 of 20 posted protocols and stated in 2 of the 20 corresponding reports.
- Weighting by retention after stopping removed the bias when comparable patients remained under follow-up, but could not be computed in 32% of trials when 10% stopped and half of them were lost.

## Structure

```
src/engine.cpp                 trial generator, Cox and Kaplan-Meier estimators, weighting, imputation
R/helpers.R                    parameters, calibration, true values
R/00_validate_engine.R         comparison of the compiled estimators with the survival package
R/01_simulate.R                reference scenarios, sensitivity surface, prognostic link, unequal stopping, cohort sizes
R/02_weighting.R               retention weighting on common subsets, support, bootstrap
R/03_imputation.R              delta-adjusted imputation, bounds for 12-month survival, worked example
R/04_benchmark.R               known and estimated 12-month benchmarks
R/05_thresholds.R              loss thresholds and position of the audited trials on the surface
R/06_figures.R                 figure code
results/                       aggregate results (CSV)
audit/audit_trials.csv         trial-level classifications with supporting passages
audit/definitions.csv          classification rules
audit/audit_changes.csv        classifications revised on re-reading the sources
audit/audit_summary.csv        proportions with Wilson intervals, overall and by stratum
audit/registry_ids.csv, registry_flow.csv, fetch_registry.py   ClinicalTrials.gov linkage and participant flow
audit/search_*.py, search_*.csv                                 literature searches and screening decisions
audit/evidence_passages.csv    passages extracted from the reports in the first extraction
```

Trials T1 to T76 come from the systematic search and A01 to A04 from supplementary checks; `search` in `audit_trials.csv` separates them. There was no independent duplicate assessment. An item recorded as "Not identified" or "Not stated" describes the available report and does not show that follow-up was absent.

## Reproduction

R 4.3 or later with `Rcpp`, `survival`, `ggplot2` and `patchwork`, a C++ compiler, and Python 3.

```
./run_all.sh 2        # number of cores
```

Seeds are fixed by scenario and replicate, so results do not depend on the number of cores.

## Licence

MIT. See `LICENSE` and `CITATION.cff`.
