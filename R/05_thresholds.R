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
## Audited trials placed on the surface
a <- read.csv("audit/audit_trials.csv"); a <- a[!is.na(a$status_unknown_n), ]; a$loss <- a$status_unknown_n / a$status_cohort_n
pl <- do.call(rbind, lapply(c(1, 1.5, 2, 3), function(q) { g <- grid[grid$psi == q, ]; i <- vapply(a$loss, function(x) which.min(abs(g$lost - x)), 1L)
  data.frame(psi = q, trials = nrow(a), median_of_median_bias = median(g$median[i]), max_median_bias = max(g$median[i]), trials_median_1mo = sum(g$median[i] >= 1), trials_s12_5pp = sum(g$s12[i] >= .05), trials_external_5 = sum(g$external[i] >= .05), trials_external_10 = sum(g$external[i] >= .10), median_external = median(g$external[i]), max_external = max(g$external[i])) }))
write.csv(pl, "results/audit_on_surface.csv", row.names = FALSE); print(pl)
