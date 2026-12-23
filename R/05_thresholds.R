## Cohort loss at which prespecified distortions are reached, by mortality multiplier; smooth surface for plotting.
s <- subset(read.csv("results/surface.csv"), method == "conventional"); psis <- sort(unique(s$psi)); G <- seq(0, .35, .0005)
fitp <- function(d, y) { d$k <- round(d[[y]] * d$n); m <- glm(cbind(k, n - k) ~ stop + I(stop^2), binomial, d); predict(m, data.frame(stop = G), type = "response") }
fits <- function(d, y) predict(lm(d[[y]] ~ 0 + stop + I(stop^2) + I(stop^3), d), data.frame(stop = G))
cross <- function(v, t) { i <- which(v >= t); if (length(i)) 100 * G[i[1]] else NA }
grid <- NULL; th <- NULL
for (q in psis) { d <- s[s$psi == q, ]; ex <- fitp(d, "favourable"); be <- fitp(d, "benchmark"); md <- fits(d, "limit_median_bias"); s12 <- fits(d, "limit_s12_bias")
  grid <- rbind(grid, data.frame(psi = q, lost = G, external = ex, benchmark = be, median = md, s12 = s12))
  th <- rbind(th, data.frame(psi = q, median_1mo = cross(md, 1), s12_5pp = cross(s12, .05), external_5 = cross(ex, .05), external_10 = cross(ex, .10), benchmark_5 = cross(be, .05), benchmark_10 = cross(be, .10))) }
write.csv(grid[grid$lost %in% G[seq(1, length(G), 10)], ], "results/surface_smooth.csv", row.names = FALSE); write.csv(th, "results/thresholds.csv", row.names = FALSE); print(round(th, 1))
## Audited trials placed on the surface: explicit status only, explicit or inferred, and without loss known to be after 12 months
a <- read.csv("audit/audit_trials.csv"); a <- a[!is.na(a$status_unknown_n), ]; a$loss <- a$status_unknown_n / a$status_cohort_n; a$loss12 <- (a$status_unknown_n - a$lost_after_12_months) / a$status_cohort_n
place <- function(set, x) do.call(rbind, lapply(c(1, 1.5, 2, 3), function(q) { g <- grid[grid$psi == q, ]; i <- vapply(x, function(v) which.min(abs(g$lost - v)), 1L)
  data.frame(set = set, psi = q, trials = length(x), median_of_median_bias = median(g$median[i]), max_median_bias = max(g$median[i]), trials_median_1mo = sum(g$median[i] >= 1), trials_s12_5pp = sum(g$s12[i] >= .05), trials_external_5 = sum(g$external[i] >= .05), trials_external_10 = sum(g$external[i] >= .10), median_external = median(g$external[i]), max_external = max(g$external[i])) }))
pl <- rbind(place("explicit", a$loss[a$status_class == "Explicit"]), place("explicit or inferred", a$loss), place("explicit or inferred, late loss removed", a$loss12))
write.csv(pl, "results/audit_on_surface.csv", row.names = FALSE); print(pl)
## Thresholds with other survival distributions
if (file.exists("results/distribution.csv")) { d0 <- read.csv("results/distribution.csv"); o <- NULL
  for (st in unique(d0$setting)) for (q in c(1.5, 2, 3)) { d <- d0[d0$setting == st & d0$psi == q, ]; o <- rbind(o, data.frame(setting = st, psi = q, median_1mo = cross(fits(d, "median_bias"), 1), median_11pct = cross(fits(d, "median_bias"), d$med[1] / 9), s12_5pp = cross(fits(d, "s12_bias"), .05), external_5 = cross(fitp(d, "favourable"), .05), external_10 = cross(fitp(d, "favourable"), .10))) }
  write.csv(o, "results/thresholds_distribution.csv", row.names = FALSE); print(o, digits = 3) }
