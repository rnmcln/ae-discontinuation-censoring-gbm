## Delta-adjusted imputation evaluated against complete ascertainment, bounds for 12-month survival, and the worked example.
## Usage: Rscript R/03_imputation.R [replicates = 2000] [imputations = 30] [cores = 2]
source("R/helpers.R"); a <- as.integer(commandArgs(TRUE)); g <- function(i, d) if (length(a) >= i) a[i] else d
REPS <- g(1, 2000L); K <- g(2, 30L); CORES <- g(3, 2L); GRID <- c(1, 1.25, 1.5, 2, 2.5, 3, 4, 5)
sc <- expand.grid(psi = c(1, 2, 3), stop = c(.10, .20, .30), cond_loss = 1); sc <- rbind(sc, data.frame(psi = c(2, 2), stop = .20, cond_loss = .5)); sc$link <- 1; sc$aU <- c(rep(0, 10), 2)
sc <- rbind(sc, data.frame(psi = c(1, 2), stop = .20, cond_loss = 1, link = 0, aU = 0))
one <- function(i) {
  d <- sc[i, ]; p <- set_loss(calibrate(modifyList(base_par, list(psiT = d$psi, psiC = d$psi, gX = d$link * log(1.5), gU = d$link * .5, aU = d$aU)), d$stop), d$cond_loss); tv <- truth(p)
  x <- run(p, REPS, 9000 + i); m <- sim_impute(p, REPS, 9000 + i, GRID, K); ok <- is.finite(m[, 1])
  favc <- x$complete.b + Z * x$complete.se < 0; favn <- x$conventional.b + Z * x$conventional.se < 0
  B <- m[, 4 * seq_along(GRID) - 3]; S <- m[, 4 * seq_along(GRID) - 2]; Y <- m[, 4 * seq_along(GRID) - 1]; M <- m[, 4 * seq_along(GRID)]
  row <- function(lab, b, se, y, md, fav) data.frame(d, analysis = lab, n = sum(ok), hr = exp(mean(b[ok])), bias = mean(b[ok]), diff_complete = mean((b - x$complete.b)[ok]), rms_complete = sqrt(mean((b - x$complete.b)[ok]^2)),
    empse = sd(b[ok]), coverage = mean(abs(b[ok]) < Z * se[ok]), favourable = mean(fav[ok]), s12_bias = mean(y[ok]) - tv$s12, median_bias = mean(md[ok], na.rm = TRUE) - tv$med, row.names = NULL)
  t1 <- rbind(row("complete", x$complete.b, x$complete.se, x$complete.s12, x$complete.med, favc), row("conventional", x$conventional.b, x$conventional.se, x$conventional.s12, x$conventional.med, favn),
              do.call(rbind, lapply(seq_along(GRID), function(j) row(paste0("delta ", GRID[j]), B[, j], S[, j], Y[, j], M[, j], B[, j] + Z * S[, j] < 0))))
  up <- B + Z * S; first <- apply(up >= 0, 1, function(z) if (anyNA(z)) NA else if (any(z)) GRID[which(z)[1]] else Inf)
  n <- p$nT; lo <- x$alive12 / n; hi <- (x$alive12 + x$unknown12) / n; bn <- x$conventional.s12 - Z * x$conventional.s12se > tv$s12_c
  ex <- function(k) pbinom(k - 1, n, tv$s12_c, lower.tail = FALSE) < .025
  t2 <- data.frame(d, trials = REPS, evaluable = sum(ok), conventional_favourable = sum(favn & ok), conventional_favourable_not_complete = sum(favn & !favc & ok), delta1_favourable = sum(is.finite(up[, 1]) & up[, 1] < 0),
    of_conventional_lost_at_1 = sum(favn & ok & first == 1), lost_by_1.5 = sum(favn & ok & first <= 1.5), lost_by_2 = sum(favn & ok & first <= 2), lost_by_3 = sum(favn & ok & first <= 3), lost_by_5 = sum(favn & ok & first <= 5), never_lost = sum(favn & ok & is.infinite(first)),
    mean_unknown12 = mean(x$unknown12), bound_width = mean(hi - lo), bounds_contain_complete = mean(lo <= x$complete.s12 + 1e-9 & x$complete.s12 <= hi + 1e-9),
    benchmark_favourable = sum(bn), benchmark_favourable_lower_bound_below = sum(bn & lo <= tv$s12_c), exact_favourable_complete_unknown_dead = mean(ex(x$alive12)), exact_favourable_unknown_alive = mean(ex(x$alive12 + x$unknown12)), row.names = NULL)
  list(t1, t2)
}
r <- parallel::mclapply(seq_len(nrow(sc)), one, mc.cores = CORES, mc.preschedule = FALSE)
bad <- vapply(r, inherits, TRUE, "try-error"); if (any(bad)) stop(r[[which(bad)[1]]])
write.csv(do.call(rbind, lapply(r, `[[`, 1)), "results/imputation.csv", row.names = FALSE); write.csv(do.call(rbind, lapply(r, `[[`, 2)), "results/imputation_decisions.csv", row.names = FALSE)

## Worked example: first replicate in the reference scenario (20% stop, all lost, doubled hazard) with a favourable conventional
## result, an unfavourable complete-ascertainment result, and 12 participants lost
p <- set_loss(calibrate(base_par, .20), 1); tv <- truth(p); x <- run(p, 5000, 424242)
r0 <- which(x$conventional.b + Z * x$conventional.se < 0 & x$complete.b + Z * x$complete.se > 0 & x$nlost == 12)[1]; e <- x[r0, ]
fine <- c(1, 1.25, 1.5, 1.75, 2, 2.5, 3, 4, 5); m <- sim_impute(p, r0, 424242, fine, 200)[r0, ]
q <- 4 * seq_along(fine); write.csv(data.frame(delta = fine, hr = exp(m[q - 3]), lower = exp(m[q - 3] - Z * m[q - 2]), upper = exp(m[q - 3] + Z * m[q - 2]), s12 = m[q - 1], median = m[q]), "results/example_grid.csv", row.names = FALSE)
f <- sim_impute(p, r0, 424242, seq(1, 5, .01), 200)[r0, ]; k <- 4 * seq_along(seq(1, 5, .01)); u <- f[k - 3] + Z * f[k - 2]; n <- p$nT
need <- which(pbinom(0:(n - 1), n, tv$s12_c, lower.tail = FALSE) < .025)[1]
write.csv(data.frame(replicate = r0 - 1, n = n, lost = e$nlost, conventional_hr = exp(e$conventional.b), conventional_lower = exp(e$conventional.b - Z * e$conventional.se), conventional_upper = exp(e$conventional.b + Z * e$conventional.se),
  complete_hr = exp(e$complete.b), complete_lower = exp(e$complete.b - Z * e$complete.se), complete_upper = exp(e$complete.b + Z * e$complete.se), tipping_delta = seq(1, 5, .01)[which(u >= 0)[1]],
  alive12 = e$alive12, unknown12 = e$unknown12, dead12 = n - e$alive12 - e$unknown12, bound_lower = e$alive12 / n, bound_upper = (e$alive12 + e$unknown12) / n, conventional_s12 = e$conventional.s12, complete_s12 = e$complete.s12,
  benchmark = tv$s12_c, needed_point = floor(n * tv$s12_c) + 1 - e$alive12, needed_exact = need - e$alive12), "results/example_trial.csv", row.names = FALSE)
