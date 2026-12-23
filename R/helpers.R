## Shared settings and helpers. Time unit: months.
suppressPackageStartupMessages({library(Rcpp); library(survival)})
sourceCpp("src/engine.cpp", cacheDir = file.path(tempdir(), "cpp"))

base_par <- list(pX = 0.4, bX = log(1.6), bU = 0.4, k = 1.3, b = 9, window = 12,
                 fmin = 12, fmax = 36, gX = log(1.5), gU = 0.5, aX = 0, aU = 0,
                 a0 = 1e9, lamT = 0, lamC = 0, psiT = 2, psiC = 2, bA = 0,
                 nT = 60, nC = 180, nH = 0, loseC = 0, lag = 0)
MEDIAN_C <- 9; TAU <- 12; Z <- qnorm(0.975)

## Calibrate the Weibull scale (control median) and the discontinuation constants
## (12-month cumulative incidence, death as competing event) for each cohort.
calibrate <- function(p, stopT, stopC = stopT, n = 4e5, seed = 11, med = MEDIAN_C) {
  root <- function(f, lo, hi) uniroot(f, log(c(lo, hi)), tol = 2e-4)$root
  p$b <- med; p$lamC <- if (stopC > 0) -log(1 - stopC) / 9 else 0
  for (i in 1:8) {
    b_old <- p$b
    p$b <- exp(root(function(l) med_cif(modifyList(p, list(b = exp(l))), n, seed, 0)[1] - med, 3, max(40, 3.5 * med)))
    if (stopC > 0) p$lamC <- exp(root(function(l) med_cif(modifyList(p, list(lamC = exp(l))), n, seed, 0)[2] - stopC, 1e-5, 2))
    if (abs(p$b - b_old) < 2e-3) break
  }
  p$lamT <- if (stopT > 0) exp(root(function(l) med_cif(modifyList(p, list(lamT = exp(l))), n, seed, 1)[2] - stopT, 1e-5, 3)) else 0
  p
}
## Intercept of the loss model for a target mean conditional probability of loss
set_loss <- function(p, target) {
  p$a0 <- if (target >= 1) 1e9 else if (target <= 0) -1e9 else if (p$aX == 0 && p$aU == 0) qlogis(target) else
    uniroot(function(a) mean_loss(p, 4e5, 13, a) - target, c(-15, 15), tol = 1e-6)$root
  p
}
METHODS <- c("complete", "conventional", "pooled", "stratified")
COLS <- c("b", "se", "s12", "s12se", "med", "rmst", "rmstse")
cols <- c(as.vector(outer(COLS, METHODS, function(a, m) paste(m, a, sep = "."))),
          "ndisc", "nlost", "pooled.ess", "stratified.ess", "pooled.maxw", "stratified.maxw",
          "alive12", "unknown12", "hist.s12", "hist.se",
          paste0("pooled.boot_", c("se", "s12se", "lo", "hi", "fail")),
          paste0("stratified.boot_", c("se", "s12se", "lo", "hi", "fail")))
run <- function(p, reps, seed, boot = 0) {
  m <- sim_trials(p, reps, seed, TAU, boot); colnames(m) <- cols; as.data.frame(m)
}
## True treatment-policy values: marginal HR under complete follow-up, survival summaries
truth <- function(p, n = 2e6, seed = 17) {
  T1 <- limits(p, 1, n, seed); T0 <- limits(p, 0, n, seed)
  same <- p$bA == 0 && p$psiT == p$psiC && abs(p$lamT - p$lamC) < 1e-9
  lhr <- if (same) 0 else { q <- modifyList(p, list(nT = 4e5, nC = 4e5, nH = 0)); sim_trials(q, 1, seed)[1, 1] }
  list(loghr = lhr, s12 = T1[["s12"]], med = T1[["med"]], s12_c = T0[["s12"]], med_c = T0[["med"]],
       rmst = T1[["rmst"]] - T0[["rmst"]], rmst_t = T1[["rmst"]], limit = T1)
}
mcse <- function(p, n) sqrt(p * (1 - p) / n)
