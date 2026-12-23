## All simulation experiments. Usage: Rscript R/01_simulate.R [replicates = 10000] [cores = 2]
source("R/helpers.R")
a <- commandArgs(TRUE); REPS <- if (length(a)) as.integer(a[1]) else 10000L; CORES <- if (length(a) > 1) as.integer(a[2]) else 2L
dir.create("results", showWarnings = FALSE)
CACHE <- "cache"; dir.create(CACHE, showWarnings = FALSE)

summarise <- function(x, tv, bench = tv$s12_c) {
  do.call(rbind, lapply(METHODS, function(m) {
    g <- function(v) x[[paste(m, v, sep = ".")]]
    ok <- is.finite(g("b")) & is.finite(g("se")); b <- g("b")[ok]; se <- g("se")[ok]; n <- sum(ok)
    if (n < 50) return(data.frame(method = m, n = n, hr = NA, bias_loghr = NA, empse = NA, modse = NA, rmse = NA, coverage = NA, ci_width = NA,
      favourable = NA, favourable_mcse = NA, harmful = NA, benchmark = NA, benchmark_mcse = NA, s12 = NA, s12_bias = NA, s12_empse = NA, s12_rmse = NA, s12_cover = NA,
      median = NA, median_bias = NA, rmst_bias = NA, rmst_empse = NA, rmst_cover = NA, rmst_favourable = NA))
    s <- g("s12")[ok]; ss <- g("s12se")[ok]; r <- g("rmst")[ok]; rs <- g("rmstse")[ok]
    fav <- mean(b + Z * se < 0); bm <- mean(s - Z * ss > bench)
    data.frame(method = m, n = n, hr = exp(mean(b)), bias_loghr = mean(b) - tv$loghr, empse = sd(b), modse = sqrt(mean(se^2)),
      rmse = sqrt(mean((b - tv$loghr)^2)), coverage = mean(abs(b - tv$loghr) < Z * se), ci_width = mean(2 * Z * se),
      favourable = fav, favourable_mcse = mcse(fav, n), harmful = mean(b - Z * se > 0), benchmark = bm, benchmark_mcse = mcse(bm, n),
      s12 = mean(s), s12_bias = mean(s) - tv$s12, s12_empse = sd(s), s12_rmse = sqrt(mean((s - tv$s12)^2)), s12_cover = mean(abs(s - tv$s12) < Z * ss),
      median = mean(g("med")[ok], na.rm = TRUE), median_bias = mean(g("med")[ok], na.rm = TRUE) - tv$med,
      rmst_bias = mean(r) - tv$rmst, rmst_empse = sd(r), rmst_cover = mean(abs(r - tv$rmst) < Z * rs), rmst_favourable = mean(r - Z * rs > 0))
  }))
}
## d: one row of scenario settings; returns performance and large-sample limits
scenario <- function(d, seed, reps = REPS, boot = 0, keep = FALSE) {
  gv <- function(n, default) if (!is.null(d[[n]]) && !is.na(d[[n]])) d[[n]] else default
  k <- gv("link", 1); psi <- gv("psi", 2)
  p <- modifyList(base_par, list(psiT = psi, psiC = gv("psiC", psi), gX = k * log(1.5), gU = k * 0.5, aX = gv("aX", 0), aU = gv("aU", 0),
                                 bA = log(gv("hr_direct", 1)), nT = gv("nT", 60), nC = gv("nC", 180), nH = gv("nH", 0), loseC = gv("loseC", 0)))
  ## Calibration and true values depend only on the data-generating process, so they are cached
  key <- file.path(CACHE, paste0(paste(sprintf("%.4g", c(psi, p$psiC, k, p$aX, p$aU, exp(p$bA), d$stop, gv("stopC", d$stop), d$cond_loss)), collapse = "_"), ".rds"))
  if (file.exists(key)) { z <- readRDS(key) } else {
    q <- set_loss(calibrate(p, d$stop, gv("stopC", d$stop)), d$cond_loss); z <- list(q = q[c("b", "lamT", "lamC", "a0")], tv = truth(q)); saveRDS(z, key) }
  p <- modifyList(p, z$q); tv <- z$tv; x <- run(p, reps, seed, boot)
  L <- tv$limit
  info <- data.frame(d, true_hr = exp(tv$loghr), true_s12 = tv$s12, true_median = tv$med, true_s12_control = tv$s12_c, true_median_control = tv$med_c,
    cohort_lost = L[["lost"]], limit_median_bias = L[["med_c"]] - L[["med"]], limit_s12_bias = L[["s12_c"]] - L[["s12"]],
    limit_rmst_bias = L[["rmst_c"]] - L[["rmst"]], row.names = NULL)
  out <- list(perf = cbind(info, summarise(x, tv), row.names = NULL), p = p, tv = tv)
  if (keep) out$x <- x
  out
}
experiment <- function(name, design, base_seed) {
  res <- parallel::mclapply(seq_len(nrow(design)), function(i) scenario(as.list(design[i, , drop = FALSE]), base_seed + i)$perf, mc.cores = CORES, mc.preschedule = FALSE)
  bad <- vapply(res, inherits, TRUE, "try-error"); if (any(bad)) stop(name, ": ", res[[which(bad)[1]]])
  write.csv(do.call(rbind, res), file.path("results", paste0(name, ".csv")), row.names = FALSE); message(name, " done")
}

## 1. Reference scenarios
ref <- data.frame(label = c("No loss", "Infrequent loss", "Low loss", "Partial loss, 10% stop", "Partial loss, 20% stop", "All lost, unchanged hazard",
                            "All lost, doubled hazard", "Severe", "Loss related to measured prognosis", "Loss related to unmeasured prognosis"),
  stop = c(.10, .05, .10, .10, .20, .20, .20, .30, .20, .20), cond_loss = c(0, .10, .25, .50, .50, 1, 1, 1, .50, .50),
  psi = c(2, 2, 2, 2, 2, 1, 2, 3, 2, 2), aX = c(rep(0, 8), log(3), 0), aU = c(rep(0, 9), 2))
experiment("reference", ref, 1000)

## 2. Sensitivity surface: proportion of the cohort lost by mortality multiplier (every participant who stops is lost)
experiment("surface", expand.grid(stop = c(0, .025, .05, .075, .10, .15, .20, .25, .30, .35), psi = c(.5, .75, 1, 1.5, 2, 3, 4), cond_loss = 1), 2000)
## Same cohort loss from different combinations of stopping and conditional loss
experiment("decomposition", merge(data.frame(stop = c(.10, .20, .40, .20, .40), cond_loss = c(1, .5, .25, 1, .5)), data.frame(psi = c(1, 2, 3))), 3000)

## 3. Link between baseline prognosis, stopping and loss
experiment("link_stop", expand.grid(link = c(0, 1, 2), psi = c(.5, 1, 2, 3), stop = c(.10, .20), cond_loss = 1), 4000)
experiment("link_loss", expand.grid(link = c(0, 1, 2), aU = c(0, 1, 2), psi = c(1, 2), stop = .20, cond_loss = .5), 4500)

## 4. Different stopping frequencies in the two cohorts, with benefit, no effect and harm
experiment("differential", expand.grid(hr_direct = c(.6, .7, .8, 1, 1.25), stop = c(.10, .20, .30), stopC = .05, cond_loss = c(0, .5, 1), psi = c(1, 2)), 5000)

## 5. Cohort sizes
experiment("size", expand.grid(nT = c(20, 40, 60, 100), nC = c(60, 180, 500), stop = c(0, .10, .20), cond_loss = 1, psi = 2), 6000)

## 6. Incomplete ascertainment in the external cohort as well
experiment("both_cohorts", expand.grid(loseC = c(0, 1), stop = c(.10, .20), psi = c(1, 2, 3), cond_loss = 1), 7000)
