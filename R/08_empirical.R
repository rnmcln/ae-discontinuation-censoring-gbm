## Artificial loss of follow-up in an observed cohort (TCGA glioblastoma, public clinical data), compared with the simulation model.
## Observed survival times are kept. A subset of patients is censored at a time within the first 12 months. Patients are chosen at random,
## by age, or so that their observed mortality after that time is psi times that of the patients who stay under observation.
## Usage: Rscript R/08_empirical.R [replicates = 2000] [cores = 2]
source("R/helpers.R"); a <- as.integer(commandArgs(TRUE)); REPS <- if (length(a)) a[1] else 2000L; CORES <- if (length(a) > 1) a[2] else 2L
SRC <- "https://media.githubusercontent.com/media/cBioPortal/datahub/d5f07cdbc33a25089222f91c6ec07a972da783a4/public/gbm_tcga/data_clinical_patient.txt"
f <- "cache/tcga_gbm.txt"; dir.create("cache", showWarnings = FALSE); if (!file.exists(f)) download.file(SRC, f, quiet = TRUE)
z <- read.delim(f, comment.char = "#", quote = ""); num <- function(v) suppressWarnings(as.numeric(v))
d <- data.frame(t = num(z$OS_MONTHS), s = as.integer(substr(z$OS_STATUS, 1, 1) == "1"), age = num(z$AGE)); d <- d[complete.cases(d) & d$t > 0, ]
km <- survfit(Surv(t, s) ~ 1, d); med <- unname(summary(km)$table["median"]); w <- survreg(Surv(t, s) ~ 1, d)
base <- data.frame(patients = nrow(d), deaths = sum(d$s), censored_before_12_months = sum(d$s == 0 & d$t < 12), median_os = med, os12 = summary(km, times = 12)$surv, median_age = median(d$age), weibull_shape = 1 / w$scale,
  hr_age_65 = unname(exp(coef(coxph(Surv(t, s) ~ I(age >= 65), d)))))
write.csv(base, "results/empirical_cohort.csv", row.names = FALSE); print(base)
H <- stepfun(km$time, c(0, -log(pmax(km$surv, 1e-4))))                      # cumulative hazard of the whole cohort
lose <- function(x, frac, mech, phi, mark = FALSE) {                                      # returns censored copy of x with about frac of patients lost
  n <- nrow(x); D <- runif(n, 0, 12); el <- D < x$t; m <- min(sum(el), rbinom(1, n, frac)); if (m == 0) return(x)
  p <- rep(1, n); if (mech == "age") p <- ifelse(x$age >= 65, 3, 1); if (mech == "mortality") p <- phi^x$s * exp(-(phi - 1) * (H(x$t) - H(D)))
  e <- which(el); i <- e[order(rexp(length(e)) / p[e])[seq_len(m)]]; if (mark) { x$D <- D; x$L <- 0; x$L[i] <- 1; return(x[el, ]) }; x$t[i] <- D[i]; x$s[i] <- 0L; x }
ratio <- function(phi, frac) { set.seed(99); y <- lose(d[sample(nrow(d), 1e5, TRUE), ], frac, "mortality", phi, TRUE); unname(exp(coef(coxph(Surv(D, t, s) ~ L, y)))) }
find_phi <- function(psi, frac) { hi <- 12; if (ratio(hi, frac) < psi) return(hi); exp(uniroot(function(l) ratio(exp(l), frac) - psi, log(c(1, hi)), tol = 5e-3)$root) }   # selection weight that gives the stated ratio
summ <- function(x) { k <- survfit(Surv(t, s) ~ 1, x); c(med = unname(summary(k)$table["median"]), s12 = summary(k, times = 12, extend = TRUE)$surv, rmst = unname(summary(k, rmean = 12)$table["rmean"])) }
sc <- rbind(data.frame(mech = "random", psi = 1, frac = c(.10, .20, .30)), data.frame(mech = "age", psi = 1, frac = c(.10, .20, .30)), expand.grid(mech = "mortality", psi = c(1.5, 2, 3), frac = c(.10, .20, .30)))
one <- function(i) { q <- sc[i, ]; phi <- if (q$mech == "mortality") find_phi(q$psi, q$frac) else 1; achieved <- if (q$mech == "mortality") ratio(phi, q$frac) else NA; set.seed(15000 + i); L <- d[sample(nrow(d), 2e5, TRUE), ]; big <- summ(lose(L, q$frac, q$mech, phi)) - summ(L)
  dec <- t(vapply(seq_len(REPS), function(r) { tr <- d[sample(nrow(d), 60, TRUE), ]; co <- d[sample(nrow(d), 180, TRUE), ]; co$A <- 0; g <- function(x) { x$A <- 1; h <- summary(coxph(Surv(t, s) ~ A, rbind(x, co)))$coefficients; c(h[1], h[1] + Z * h[3] < 0) }
    c(g(tr), g(lose(tr, q$frac, q$mech, phi))) }, numeric(4)))
  out <- data.frame(q, achieved_ratio = achieved, replicates = REPS, median_bias = big[["med"]], s12_bias = big[["s12"]], rmst_bias = big[["rmst"]], hr_complete = exp(mean(dec[, 1])), hr = exp(mean(dec[, 3])), favourable_complete = mean(dec[, 2]), favourable = mean(dec[, 4]), row.names = NULL)
  if (q$mech != "age") { p <- set_loss(calibrate(modifyList(base_par, list(psiT = q$psi, psiC = q$psi, gX = 0, gU = 0)), q$frac, med = med), 1); l <- limits(p, 1, 1e6, 17); x <- run(p, 10000, 16000 + i)
    out$model_median_bias <- l[["med_c"]] - l[["med"]]; out$model_s12_bias <- l[["s12_c"]] - l[["s12"]]; out$model_rmst_bias <- l[["rmst_c"]] - l[["rmst"]]; out$model_hr <- exp(mean(x$conventional.b)); out$model_favourable <- mean(x$conventional.b + Z * x$conventional.se < 0)
  } else out[c("model_median_bias", "model_s12_bias", "model_rmst_bias", "model_hr", "model_favourable")] <- NA
  out }
r <- parallel::mclapply(seq_len(nrow(sc)), one, mc.cores = CORES, mc.preschedule = FALSE); bad <- vapply(r, inherits, TRUE, "try-error"); if (any(bad)) stop(r[[which(bad)[1]]])
r <- do.call(rbind, r); write.csv(r, "results/empirical_loss.csv", row.names = FALSE); print(r, digits = 3)
