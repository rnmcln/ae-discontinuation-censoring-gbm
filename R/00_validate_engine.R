## Compare the compiled estimators with the survival package on individual simulated trials.
source("R/helpers.R")
p <- set_loss(calibrate(modifyList(base_par, list(psiT = 2, psiC = 2)), 0.20), 0.5)
mx <- 0
for (r in 0:199) {
  d <- one_trial(p, 5, r); x <- run(p, r + 1, 5)[r + 1, ]
  d$id <- seq_len(nrow(d)); tr <- d[d$A == 1, ]
  chk <- function(a, b) mx <<- max(mx, abs(a - b))
  f <- coxph(Surv(time, status) ~ A, d, ties = "breslow", eps = 1e-12, iter.max = 50); k <- survfit(Surv(time, status) ~ 1, tr)
  s <- summary(k, times = 12, extend = TRUE); chk(coef(f), x$conventional.b); chk(sqrt(vcov(f)), x$conventional.se)
  chk(s$surv, x$conventional.s12); chk(s$std.err, x$conventional.s12se); chk(quantile(k, .5, conf.int = FALSE), x$conventional.med)
  k0 <- survfit(Surv(time, status) ~ 1, d[d$A == 0, ])
  rm <- function(k) summary(k, rmean = 12)$table[["rmean"]]; chk(rm(k) - rm(k0), x$conventional.rmst)
  if (!is.na(x$stratified.b) && sum(d$lost) > 0) {
    ret <- d$A == 1 & d$disc == 1 & d$lost == 0; nr <- tabulate(d$X[ret] + 1, 2); nl <- tabulate(d$X[d$lost == 1] + 1, 2)
    d$w <- 1; d$start <- 0; a <- b <- d[ret, ]; a$time <- a$D; a$status <- 0; b$start <- b$D; b$w <- ((nr + nl) / nr)[b$X + 1]
    e <- rbind(d[!ret, ], a, b)
    g <- coxph(Surv(start, time, status) ~ A, e, weights = w, cluster = id, ties = "breslow", eps = 1e-12, iter.max = 50)
    h <- summary(survfit(Surv(start, time, status) ~ 1, e[e$A == 1, ], weights = w, id = id, robust = TRUE), times = 12, extend = TRUE)
    chk(coef(g), x$stratified.b); chk(sqrt(vcov(g)), x$stratified.se); chk(h$surv, x$stratified.s12); chk(h$std.err, x$stratified.s12se)
  }
}
dir.create("results", showWarnings = FALSE)
cat("largest absolute difference over 200 trials:", format(mx, digits = 3), "\n")
stopifnot(mx < 1e-6)
write.csv(data.frame(trials = 200, max_abs_difference = signif(mx, 3)), "results/engine_validation.csv", row.names = FALSE)
