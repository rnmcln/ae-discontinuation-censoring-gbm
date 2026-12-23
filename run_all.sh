#!/bin/sh
# Full reproduction; about 70 minutes on two cores. Seeds are fixed per scenario and replicate.
set -e
C=${1:-2}
Rscript R/00_validate_engine.R
Rscript R/01_simulate.R 10000 $C
Rscript R/02_weighting.R 10000 1000 500 $C
Rscript R/03_imputation.R 2000 30 $C
Rscript R/04_benchmark.R 10000 $C
Rscript R/07_robustness.R 10000 $C
Rscript R/08_empirical.R 2000 $C
(cd audit && python3 summarise_audit.py)
Rscript R/05_thresholds.R
Rscript R/06_figures.R
