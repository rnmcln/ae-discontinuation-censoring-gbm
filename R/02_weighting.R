## Retention weighting on common subsets of trials, consequences of method failure, and bootstrap intervals.
## Usage: Rscript R/02_weighting.R [replicates = 10000] [bootstrap trials = 1000] [bootstrap samples = 500] [cores = 2]
source("R/helpers.R"); a <- as.integer(commandArgs(TRUE)); g <- function(i, d) if (length(a) >= i) a[i] else d
REPS <- g(1, 10000L); BT <- g(2, 1000L); B <- g(3, 500L); CORES <- g(4, 2L)
sc <- data.frame(label = c("10% stop, half lost", "20% stop, half lost", "30% stop, half lost", "20% stop, 80% lost", "20% stop, half lost, measured prognosis", "20% stop, half lost, unmeasured prognosis"),
                 stop = c(.10, .20, .30, .20, .20, .20), cond_loss = c(.5, .5, .5, .8, .5, .5), aX = c(0, 0, 0, 0, log(3), 0), aU = c(0, 0, 0, 0, 0, 2))
one <- function(i) {
  d <- sc[i, ]; p <- set_loss(calibrate(modifyList(base_par, list(aX = d$aX, aU = d$aU)), d$stop), d$cond_loss); tv <- truth(p)
  x <- run(p, REPS, 8000 + i)
  av <- function(m) is.finite(x[[paste0(m, ".b")]])
  sets <- list(`all trials` = rep(TRUE, nrow(x)), `pooled available` = av("pooled"), `stratified available` = av("stratified"),
               `stratified unavailable` = !av("stratified"))
  met <- do.call(rbind, lapply(names(sets), function(s) do.call(rbind, lapply(METHODS, function(m) {
    k <- sets[[s]] & av(m); if (sum(k) < 50) return(NULL); v <- function(q) x[[paste(m, q, sep = ".")]][k]; b <- v("b"); se <- v("se"); y <- v("s12"); ys <- v("s12se")
    data.frame(d, subset = s, method = m, n = sum(k), hr = exp(mean(b)), bias = mean(b) - tv$loghr, empse = sd(b), modse = sqrt(mean(se^2)), rmse = sqrt(mean((b - tv$loghr)^2)),
      coverage = mean(abs(b - tv$loghr) < Z * se), ci_width = mean(2 * Z * se), favourable = mean(b + Z * se < 0), s12_bias = mean(y) - tv$s12, s12_empse = sd(y), s12_rmse = sqrt(mean((y - tv$s12)^2)),
      s12_cover = mean(abs(y - tv$s12) < Z * ys), benchmark = mean(y - Z * ys > tv$s12_c), median_bias = mean(v("med"), na.rm = TRUE) - tv$med, rmst_bias = mean(v("rmst")), row.names = NULL) }))))
  ## Fallback rule: stratified weights where available, otherwise the conventional analysis
  fb <- ifelse(av("stratified"), x$stratified.b, x$conventional.b); fs <- ifelse(av("stratified"), x$stratified.se, x$conventional.se)
  q <- function(v, pr) unname(quantile(v, pr, na.rm = TRUE)); L <- x$nlost > 0
  wt <- data.frame(d, trials_with_loss = sum(L), mean_retained = mean(x$ndisc - x$nlost), no_retained = mean(L & x$ndisc == x$nlost), stratum_gap = mean(av("pooled") & !av("stratified")),
    pooled_available = mean(av("pooled")), stratified_available = mean(av("stratified")),
    pooled_max_median = q(x$pooled.maxw, .5), pooled_max_p90 = q(x$pooled.maxw, .9), pooled_max_p99 = q(x$pooled.maxw, .99),
    stratified_max_median = q(x$stratified.maxw, .5), stratified_max_p90 = q(x$stratified.maxw, .9), stratified_max_p99 = q(x$stratified.maxw, .99),
    ess_p10 = q(x$stratified.ess, .1), ess_median = q(x$stratified.ess, .5), ess_p90 = q(x$stratified.ess, .9),
    fallback_hr = exp(mean(fb)), fallback_favourable = mean(fb + Z * fs < 0), fallback_coverage = mean(abs(fb - tv$loghr) < Z * fs), row.names = NULL)
  y <- run(p, BT, 8500 + i, boot = B)
  bt <- do.call(rbind, lapply(c("pooled", "stratified"), function(m) { v <- function(q) y[[paste(m, q, sep = ".")]]; k <- is.finite(v("b")) & is.finite(v("boot_se"))
    b <- v("b")[k]; se <- v("se")[k]; bs <- v("boot_se")[k]
    data.frame(d, method = m, trials = BT, evaluable = sum(k), empse = sd(b), robust_se = sqrt(mean(se^2)), boot_se = sqrt(mean(bs^2)), cover_robust = mean(abs(b - tv$loghr) < Z * se),
      cover_boot_normal = mean(abs(b - tv$loghr) < Z * bs), cover_boot_percentile = mean(v("boot_lo")[k] < tv$loghr & v("boot_hi")[k] > tv$loghr), width_robust = mean(2 * Z * se), width_boot = mean(v("boot_hi")[k] - v("boot_lo")[k]),
      mean_failed_resamples = mean(v("boot_fail")[k]), p90_failed_resamples = q(v("boot_fail")[k], .9), row.names = NULL) }))
  list(met, wt, bt)
}
r <- parallel::mclapply(seq_len(nrow(sc)), one, mc.cores = CORES, mc.preschedule = FALSE)
bad <- vapply(r, inherits, TRUE, "try-error"); if (any(bad)) stop(r[[which(bad)[1]]])
for (j in 1:3) write.csv(do.call(rbind, lapply(r, `[[`, j)), file.path("results", c("weighting_subsets.csv", "weighting_support.csv", "weighting_bootstrap.csv")[j]), row.names = FALSE)
