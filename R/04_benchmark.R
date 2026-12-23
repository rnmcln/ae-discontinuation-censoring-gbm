## Single-arm decision against a 12-month survival benchmark that is known, or estimated from a finite historical cohort.
## Usage: Rscript R/04_benchmark.R [replicates = 10000] [cores = 2]
source("R/helpers.R"); a <- as.integer(commandArgs(TRUE)); REPS <- if (length(a)) a[1] else 10000L; CORES <- if (length(a) > 1) a[2] else 2L
g <- expand.grid(nH = c(50, 100, 200, 500), nT = c(20, 40, 60, 100), stop = c(.001, .10, .20)); DP <- lapply(c(.001, .10, .20), function(s) { p <- set_loss(calibrate(base_par, s), 1); list(p = p, tv = truth(p)) })
## shift: difference between the historical population and the trial population in 12-month survival (percentage points / 100)
one <- function(i) { d <- g[i, ]; z <- DP[[match(d$stop, c(.001, .10, .20))]]; x <- run(modifyList(z$p, list(nT = d$nT, nC = 2, nH = d$nH)), REPS, 10000 + i)
  do.call(rbind, lapply(c("complete", "conventional"), function(m) { s <- x[[paste0(m, ".s12")]]; se <- x[[paste0(m, ".s12se")]]; h <- x$hist.s12; f <- function(b) mean(s - Z * se > b, na.rm = TRUE)
    data.frame(d, method = m, known = f(z$tv$s12_c), estimated_as_fixed = f(h), two_sample = mean((s - h) / sqrt(se^2 + x$hist.se^2) > Z, na.rm = TRUE), shift_minus5 = f(h - .05), shift_plus5 = f(h + .05), row.names = NULL) })) }
write.csv(do.call(rbind, parallel::mclapply(seq_len(nrow(g)), one, mc.cores = CORES)), "results/benchmark.csv", row.names = FALSE)
