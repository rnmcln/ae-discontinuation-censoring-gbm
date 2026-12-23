## Timing of loss, survival distribution and median, imputation when treatment is effective, absolute effects with unequal stopping.
## Usage: Rscript R/07_robustness.R [replicates = 10000] [cores = 2]
source("R/helpers.R"); a <- as.integer(commandArgs(TRUE)); REPS <- if (length(a)) a[1] else 10000L; CORES <- if (length(a) > 1) a[2] else 2L
par_run <- function(sc, f, file) { r <- parallel::mclapply(seq_len(nrow(sc)), function(i) f(sc[i, , drop = FALSE], i), mc.cores = CORES, mc.preschedule = FALSE)
  bad <- vapply(r, inherits, TRUE, "try-error"); if (any(bad)) stop(file, ": ", r[[which(bad)[1]]]); write.csv(do.call(rbind, r), file.path("results", file), row.names = FALSE); message(file, " done") }
decide <- function(p, tv, reps, seed) { x <- run(p, reps, seed); f <- function(m) mean(x[[paste0(m, ".b")]] + Z * x[[paste0(m, ".se")]] < 0, na.rm = TRUE)
  b <- function(m) mean(x[[paste0(m, ".s12")]] - Z * x[[paste0(m, ".s12se")]] > tv$s12_c, na.rm = TRUE)
  data.frame(hr = exp(mean(x$conventional.b, na.rm = TRUE)), favourable = f("conventional"), favourable_complete = f("complete"), benchmark = b("conventional"), benchmark_complete = b("complete"), n = reps) }
lim <- function(L) data.frame(cohort_lost = L[["lost"]], median_bias = L[["med_c"]] - L[["med"]], s12_bias = L[["s12_c"]] - L[["s12"]], rmst_bias = L[["rmst_c"]] - L[["rmst"]])

## 1. Same proportion of the cohort lost, with loss at stopping or after 3 or 6 further months of ascertainment
timing <- expand.grid(lag = c(0, 3, 6), target = c(.10, .20), psi = c(2, 3))
par_run(timing, function(d, i) { p <- modifyList(base_par, list(psiT = d$psi, psiC = d$psi, lag = d$lag)); lost <- function(st) limits(set_loss(calibrate(p, st), 1), 1, 1e6, 17)[["lost"]]
  st <- if (d$lag == 0) d$target else uniroot(function(z) lost(z) - d$target, c(d$target, .80), tol = 1e-3)$root; q <- set_loss(calibrate(p, st), 1); tv <- truth(q)
  cbind(d, stop = st, lim(tv$limit), decide(q, tv, REPS, 11000 + i), row.names = NULL) }, "timing.csv")

## 2. Weibull shape (1 = exponential) and median survival (16 months for newly diagnosed glioblastoma)
shape <- merge(data.frame(setting = c("Exponential, median 9 months", "Shape 1.6, median 9 months", "Shape 1.3, median 16 months"), k = c(1, 1.6, 1.3), med = c(9, 9, 16)),
               expand.grid(stop = c(0, .05, .10, .15, .20, .25, .30, .35), psi = c(1, 1.5, 2, 3)))
par_run(shape, function(d, i) { p <- modifyList(base_par, list(psiT = d$psi, psiC = d$psi, k = d$k)); q <- set_loss(calibrate(p, d$stop, med = d$med), 1)
  tv <- truth(q); cbind(d, lim(tv$limit), decide(q, tv, REPS, 12000 + i), row.names = NULL) }, "distribution.csv")

## 3. Delta-adjusted imputation when the experimental treatment improves survival
GRID <- c(1, 1.5, 2, 2.5, 3, 4, 5); eff <- expand.grid(hr_direct = c(.5, .6, .7), stop = c(.10, .20), psi = 2); R2 <- min(REPS, 2000L)
par_run(eff, function(d, i) { p <- modifyList(base_par, list(psiT = d$psi, psiC = d$psi, bA = log(d$hr_direct))); q <- set_loss(calibrate(p, d$stop), 1); tv <- truth(q)
  x <- run(q, R2, 13000 + i); m <- sim_impute(q, R2, 13000 + i, GRID, 30); ok <- is.finite(m[, 1]); fc <- (x$complete.b + Z * x$complete.se < 0)[ok]; fn <- (x$conventional.b + Z * x$conventional.se < 0)[ok]
  do.call(rbind, c(list(data.frame(d, true_hr = exp(tv$loghr), analysis = "conventional", n = sum(ok), hr = exp(mean(x$conventional.b[ok])), favourable = mean(fn), complete_favourable = mean(fc), retained = mean(fn[fc]), agreement = mean(fn == fc))),
    lapply(seq_along(GRID), function(j) { b <- m[ok, 4 * j - 3]; f <- b + Z * m[ok, 4 * j - 2] < 0; data.frame(d, true_hr = exp(tv$loghr), analysis = paste("delta", GRID[j]), n = sum(ok), hr = exp(mean(b)), favourable = mean(f), complete_favourable = mean(fc), retained = mean(f[fc]), agreement = mean(f == fc)) }))) }, "imputation_effective.csv")

## 4. Unequal stopping on absolute scales (large samples): treatment cohort minus control cohort, all who stopped lost
abs_ <- expand.grid(hr_direct = c(.6, .7, .8, 1, 1.25), stop = c(.10, .20, .30), psi = c(1, 2))
par_run(abs_, function(d, i) { p <- modifyList(base_par, list(psiT = d$psi, psiC = d$psi, bA = log(d$hr_direct))); q <- set_loss(calibrate(p, d$stop, .05), 1); tv <- truth(q); l <- lim(tv$limit)
  big <- sim_trials(modifyList(q, list(nT = 4e5, nC = 4e5)), 1, 17); colnames(big) <- cols
  data.frame(d, true_hr = exp(big[, "complete.b"]), estimated_hr = exp(big[, "conventional.b"]), true_s12_diff = tv$s12 - tv$s12_c, estimated_s12_diff = tv$s12 - tv$s12_c + l$s12_bias,
    true_rmst_diff = tv$rmst, estimated_rmst_diff = tv$rmst + l$rmst_bias, true_median_diff = tv$med - tv$med_c, estimated_median_diff = tv$med - tv$med_c + l$median_bias, row.names = NULL) }, "differential_absolute.csv")
