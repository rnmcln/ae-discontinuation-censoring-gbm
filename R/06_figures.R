## Figures. Greyscale, vector output; run after all analyses.
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
dir.create("figures", showWarnings = FALSE); F <- "Liberation Sans"; W <- 7.0
th <- theme_classic(base_size = 8.5, base_family = F) + theme(axis.line = element_line(linewidth = .3), axis.ticks = element_line(linewidth = .3), axis.text = element_text(colour = "grey15", size = 7.5),
  axis.title = element_text(size = 8.5), plot.tag = element_text(size = 10), legend.position = "none", strip.background = element_blank(), strip.text = element_text(size = 8.5, hjust = 0), plot.margin = margin(5, 8, 4, 4)); theme_set(th)
tx <- function(...) geom_text(..., family = F, size = 2.65)
out <- function(p, n, h) { ggsave(sprintf("figures/%s.pdf", n), p, width = W, height = h, device = cairo_pdf); ggsave(sprintf("figures/%s.eps", n), p, width = W, height = h, device = cairo_ps, fallback_resolution = 600)
  ggsave(sprintf("figures/%s.tiff", n), p, width = W, height = h, dpi = 600, compression = "lzw", bg = "white"); ggsave(sprintf("figures/%s.png", n), p, width = W, height = h, dpi = 220, bg = "white") }
A <- read.csv("audit/audit_trials.csv"); S <- read.csv("audit/audit_summary.csv")

## Figure 1: what reports and protocols document
g <- function(i, lev = "All trials") S[S$level == lev & S$item == i, ]
r <- rbind(g("No count identified"), g("No toxicity-related stop"), g("Component stopped"), g("Complete regimen stopped"), g("Report: survival follow-up stated for all patients or after stopping"), g("Vital status of the whole cohort derivable"),
           g("Among trials with a toxicity stop: vital status after the stop documented"), g("Among trials with a toxicity stop: censoring at the stop documented"))
r$lab <- c("No count of toxicity stops", "No toxicity stop occurred", "Component stopped", "Complete regimen stopped", "Survival follow-up policy stated", "Vital status of all patients derivable", "Vital status after stop documented", "Censoring at stop documented")
r$y <- c(10, 9, 8, 7, 5, 4, 2, 1); hd <- data.frame(y = c(11, 6, 3), l = c("Toxicity-related stops (80 trials)", "Survival follow-up (80 trials)", "Trials with at least one toxicity stop (29 trials)"))
p1 <- ggplot(r, aes(percent, y)) + geom_segment(aes(x = lower, xend = upper, yend = y), linewidth = .4, colour = "grey45") + geom_point(size = 1.7) +
  tx(aes(x = 78, label = sprintf("%d/%d", n, denominator)), hjust = 1) + geom_text(data = hd, aes(x = -72, y = y, label = l), hjust = 0, family = F, size = 2.65, colour = "grey35", inherit.aes = FALSE) +
  tx(aes(x = -70, label = lab), hjust = 0) + scale_x_continuous(breaks = seq(0, 60, 20), limits = c(-72, 79)) + scale_y_continuous(limits = c(.5, 11.4), expand = c(0, 0)) + labs(x = "Trials, % (95% CI)", y = NULL) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(), axis.title.x = element_text(hjust = .73), axis.line.x = element_blank()) + annotate("segment", x = 0, xend = 62, y = .5, yend = .5, linewidth = .3)
q <- data.frame(x = c(1, 2), k = c(g("Protocol: survival follow-up applies after a toxicity stop")$n, g("Same trials, report: follow-up stated")$n)); q <- merge(q, data.frame(i = 1:20)); q$on <- q$i <= q$k
p2 <- ggplot(q, aes(x + ((i - 1) %% 4 - 1.5) * .12, 5 - (i - 1) %/% 4)) + geom_point(aes(fill = on), shape = 21, size = 3, stroke = .35) + scale_fill_manual(values = c("white", "grey20")) +
  annotate("text", x = c(1, 2), y = 5.95, label = c("Posted protocol", "Published report"), family = F, size = 2.75) + annotate("text", x = c(1, 2), y = .25, label = c("16/20", "2/20"), family = F, size = 2.75) +
  scale_x_continuous(limits = c(.6, 2.4)) + scale_y_continuous(limits = c(0, 6.2)) + theme_void(base_family = F) + theme(legend.position = "none", plot.tag = element_text(size = 10), plot.margin = margin(5, 5, 8, 5))
a <- A[!is.na(A$status_unknown_n), ]; a$l <- 100 * a$status_unknown_n / a$status_cohort_n; a <- a[order(a$l), ]; a$b <- round(a$l); a$k <- ave(a$b, a$b, FUN = seq_along)
p3 <- ggplot(a, aes(b, k)) + geom_point(size = 1.6, shape = 21, fill = "grey55", stroke = .3) + geom_vline(xintercept = median(a$l), linetype = "22", linewidth = .3) + annotate("text", x = median(a$l) + .7, y = 9.6, label = sprintf("median %.1f%%", median(a$l)), hjust = 0, family = F, size = 2.65) +
  scale_x_continuous(limits = c(-.8, 25), breaks = seq(0, 25, 5)) + scale_y_continuous(limits = c(.3, 11.5), breaks = c(1, 5, 10)) + labs(x = "Patients with unknown vital status, % of cohort", y = "Trials")
out(p1 + (p2 / p3 + plot_layout(heights = c(1.15, 1))) + plot_layout(widths = c(1.55, 1)) + plot_annotation(tag_levels = "A"), "Figure_1", 3.9)

## Figure 2: sensitivity surface
z <- read.csv("results/surface_smooth.csv"); z <- z[z$psi >= 1, ]; ps <- sort(unique(z$psi)); lo <- unique(z$lost)
fine <- do.call(rbind, lapply(lo, function(L) { d <- z[z$lost == L, ]; o <- exp(seq(log(1), log(4), length.out = 80)); f <- function(v) spline(log(d$psi), v, xout = log(o), method = "natural")$y; data.frame(lost = 100 * L, psi = o, median = f(d$median), s12 = 100 * f(d$s12), external = 100 * f(d$external), benchmark = 100 * f(d$benchmark)) }))
pan <- function(v, br, lab, ttl, top) { cs <- lapply(br, function(t) { o <- do.call(rbind, lapply(split(fine, fine$psi), function(d) { i <- which(d[[v]] >= t); if (length(i) && i[1] > 1) { j <- i[1]; data.frame(psi = d$psi[1], lost = approx(d[[v]][(j - 1):j], d$lost[(j - 1):j], t)$y) } })); if (is.null(o)) NULL else cbind(o, t = t) }); cs <- do.call(rbind, cs)
  e <- do.call(rbind, lapply(split(cs, cs$t), function(d) d[which.min(abs(d$psi - 3.55)), ])); e$lab <- lab[match(e$t, br)]
  ggplot(fine, aes(lost, psi)) + geom_raster(aes(fill = pmin(.data[[v]], top)), interpolate = TRUE) + scale_fill_gradient(low = "white", high = "grey45", limits = c(min(0, min(fine[[v]])), top)) +
    geom_path(data = cs, aes(lost, psi, group = t), linewidth = .45, inherit.aes = FALSE) + geom_label(data = e, aes(lost, psi, label = lab), family = F, size = 2.5, label.size = 0, label.padding = unit(.08, "lines"), fill = "white", inherit.aes = FALSE) +
    scale_y_continuous(trans = "log", breaks = c(1, 1.5, 2, 3, 4), expand = c(0, 0)) + scale_x_continuous(breaks = seq(0, 30, 10), expand = c(0, 0)) + coord_cartesian(ylim = c(1, 4), xlim = c(0, 35)) + labs(x = NULL, y = NULL, subtitle = ttl) + theme(plot.subtitle = element_text(size = 8.5)) }
rug <- function() ggplot(a, aes(l, 1)) + geom_linerange(aes(ymin = 0, ymax = 1), linewidth = .35, colour = "grey25") + scale_x_continuous(breaks = seq(0, 30, 10), expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0)) + coord_cartesian(xlim = c(0, 35), clip = "off") + labs(x = "Cohort lost, %", y = NULL) + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(), plot.margin = margin(0, 8, 2, 4))
yl <- "Hazard multiplier after stopping"; notop <- theme(axis.text.x = element_blank(), plot.margin = margin(5, 8, 2, 4))
P <- list(pan("median", c(.5, 1, 2), c("0.5", "1", "2"), "Median survival\noverestimate, months", 4) + labs(y = yl) + notop, pan("s12", c(2, 5, 10), c("2", "5", "10"), "12-month survival\noverestimate, percentage points", 16) + notop, pan("external", c(5, 10, 20), c("5", "10", "20"), "False declaration of benefit\nagainst external control, %", 45) + notop)
out(P[[1]] + P[[2]] + P[[3]] + rug() + rug() + rug() + plot_layout(ncol = 3, heights = c(1, .09)) + plot_annotation(tag_levels = list(c("A", "B", "C", "", "", ""))), "Figure_2", 3.2)

## Figure 3: unequal stopping frequencies, with benefit, no effect and harm
d <- read.csv("results/differential.csv"); d <- d[d$psi == 2 & d$stop == .20 & d$method %in% c("complete", "conventional"), ]
k <- rbind(data.frame(d[d$cond_loss == 0 & d$method == "complete", c("hr_direct", "true_hr", "favourable")], set = "Complete follow-up"), data.frame(d[d$cond_loss == .5 & d$method == "conventional", c("hr_direct", "true_hr", "favourable")], set = "Half lost after stopping"), data.frame(d[d$cond_loss == 1 & d$method == "conventional", c("hr_direct", "true_hr", "favourable")], set = "All lost after stopping"))
k$y <- as.numeric(factor(-k$true_hr)); tv <- tapply(d$true_hr, d$hr_direct, mean); k$true_hr <- tv[as.character(k$hr_direct)]; k$y <- match(k$hr_direct, rev(sort(unique(k$hr_direct))))
lb <- unique(k[, c("hr_direct", "true_hr", "y")]); lb$l <- sprintf("%.2f", lb$true_hr); k$set <- factor(k$set, c("Complete follow-up", "Half lost after stopping", "All lost after stopping")); w <- reshape(k[, c("y", "set", "favourable")], idvar = "y", timevar = "set", direction = "wide"); names(w) <- c("y", "a", "b", "c")
p <- ggplot(k, aes(100 * favourable, y)) + geom_segment(data = w, aes(x = 100 * a, xend = 100 * c, yend = y), linewidth = .35, colour = "grey55") + geom_point(aes(shape = set, fill = set), size = 2.1, stroke = .4) + scale_shape_manual(values = c(21, 22, 21)) + scale_fill_manual(values = c("white", "grey65", "grey10")) + scale_y_continuous(breaks = lb$y, labels = lb$l, limits = c(.6, 5.75)) + scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
  labs(x = "Trials declaring benefit, %", y = "True hazard ratio\n(all effects of treatment)")
t5 <- k[k$y == 5, ]; p <- p + geom_text(data = t5, aes(x = 100 * favourable, y = 5, label = c("complete", "half lost", "all lost"), vjust = c(-1.1, 2, -1.1), hjust = c(1, .5, .1)), family = F, size = 2.6)
b <- read.csv("results/differential.csv"); b <- b[b$psi == 2 & b$cond_loss == 1 & b$method == "conventional", ]; b$tv <- b$true_hr
p4 <- ggplot(b, aes(tv, hr, shape = factor(stop))) + geom_abline(linewidth = .3, linetype = "22", colour = "grey40") + geom_line(aes(group = stop), linewidth = .35, colour = "grey55") + geom_point(size = 2, fill = "white", stroke = .4) + scale_shape_manual(values = c(21, 22, 24)) + scale_x_continuous(breaks = seq(.6, 1.4, .2)) + scale_y_continuous(breaks = seq(.6, 1.4, .2)) + labs(x = "True hazard ratio", y = "Estimated hazard ratio, all lost")
p4 <- p4 + annotate("text", x = .81, y = .84, label = "10% stop", hjust = 1, family = F, size = 2.6) + annotate("text", x = 1, y = .74, label = "30% stop", hjust = 0, family = F, size = 2.6) + annotate("text", x = 1.02, y = 1.16, label = "no bias", hjust = 1, family = F, size = 2.6, colour = "grey30") + coord_cartesian(xlim = c(.55, 1.42), ylim = c(.55, 1.42))
out(p + p4 + plot_layout(widths = c(1.35, 1)) + plot_annotation(tag_levels = "A"), "Figure_3", 2.7)

## Figure 4: worked example
ex <- read.csv("results/example_trial.csv"); gr <- read.csv("results/example_grid.csv")
q1 <- ggplot(gr, aes(delta, hr)) + geom_hline(yintercept = 1, linewidth = .3, linetype = "22") + geom_linerange(aes(ymin = lower, ymax = upper), linewidth = .4, colour = "grey45") + geom_point(size = 1.7) +
  annotate("pointrange", x = .2, y = ex$conventional_hr, ymin = ex$conventional_lower, ymax = ex$conventional_upper, shape = 21, fill = "white", size = .3, linewidth = .4) + annotate("pointrange", x = 5.8, y = ex$complete_hr, ymin = ex$complete_lower, ymax = ex$complete_upper, shape = 22, fill = "white", size = .3, linewidth = .4) +
  annotate("segment", x = ex$tipping_delta, xend = ex$tipping_delta, y = 1.13, yend = 1.02, linewidth = .3, arrow = arrow(length = unit(.05, "in"))) + annotate("text", x = ex$tipping_delta, y = 1.19, label = sprintf("decision changes at %.2f", ex$tipping_delta), hjust = .3, family = F, size = 2.65) +
  scale_x_continuous(breaks = c(.2, 1, 2, 3, 4, 5, 5.8), labels = c("lost\ncensored", "1", "2", "3", "4", "5", "true\noutcomes"), limits = c(-.1, 6.1)) + scale_y_continuous(trans = "log", breaks = c(.4, .6, .8, 1, 1.2), limits = c(.42, 1.22)) + labs(x = sprintf("Mortality hazard multiplier applied to the %d lost patients", ex$lost), y = "Hazard ratio (95% CI)")
q2 <- ggplot() + annotate("segment", x = 100 * ex$benchmark, xend = 100 * ex$benchmark, y = .5, yend = 3.5, linewidth = .3, linetype = "22") + annotate("text", x = 100 * ex$benchmark, y = 3.72, label = "benchmark", family = F, size = 2.65) +
  annotate("segment", x = 100 * ex$bound_lower, xend = 100 * ex$bound_upper, y = 2, yend = 2, linewidth = .5) + annotate("segment", x = 100 * c(ex$bound_lower, ex$bound_upper), xend = 100 * c(ex$bound_lower, ex$bound_upper), y = 1.88, yend = 2.12, linewidth = .5) + annotate("point", x = 100 * c(ex$conventional_s12, ex$complete_s12), y = c(3, 1), shape = c(21, 22), fill = "white", size = 2) +
  scale_x_continuous(limits = c(28, 58), breaks = seq(30, 50, 10)) + scale_y_continuous(limits = c(.5, 3.85), breaks = 1:3, labels = c("True\noutcomes", "Unknown dead\nto unknown alive", "Lost patients\ncensored"), expand = c(0, 0)) + labs(x = "12-month survival, %", y = NULL) + theme(axis.line.y = element_blank(), axis.ticks.y = element_blank())
out(q1 + q2 + plot_layout(widths = c(1.6, 1)) + plot_annotation(tag_levels = "A"), "Figure_4", 2.8)
