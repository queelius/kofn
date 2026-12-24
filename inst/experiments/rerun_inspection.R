#!/usr/bin/env Rscript
# Reruns every stored result that uses the periodic inspection (Scheme 1)
# likelihood, which was wrong before kofn 0.5.0, and writes it back into
# inst/precomputed. Run from the package root with kofn >= 0.5.0 installed:
#
#   Rscript inst/experiments/rerun_inspection.R [cores]
#
# The exponential and four-component Weibull experiments use the seeds of the
# original scripts, so their component lifetimes are the original ones. The code
# behind scheme_comparison.rds and quick.rds is lost, so those use new samples.
library(kofn)
library(flexhaz)
source("inst/experiments/helpers.R")

args <- commandArgs(trailingOnly = TRUE)
cores <- if (length(args)) as.integer(args[1]) else 2L
stored <- function(...) file.path("inst/precomputed", ...)
over <- function(x, f, ...) {
  out <- parallel::mclapply(x, f, ..., mc.cores = cores)
  failed <- vapply(out, inherits, logical(1), "try-error")
  if (any(failed)) stop("replicate failed: ", out[[which(failed)[1]]])
  out
}
rows <- function(x, f, ...) do.call(rbind, over(x, f, ...))

kth_smallest <- function(comp_times, k) apply(comp_times, 1, function(x) sort(x)[k])

# Mean absolute error of the sorted estimates, NA if the fit did not converge
inspection_mae <- function(model, comp_times, delta, truth) {
  df <- build_scheme1_df(kth_smallest(comp_times, model$k), comp_times, delta)
  fit <- fit_scheme1(model)(df, n_starts = 5L)
  if (fit$converged) get_mae(fit, sort(truth)) else NA_real_
}

exponential_mae <- function(rep, k, rates, delta = 0.5, n = 300) {
  set.seed(2026 + rep)
  comp_times <- vapply(rates, function(rate) rexp(n, rate), numeric(n))
  inspection_mae(kofn(k = k, m = length(rates)), comp_times, delta, rates)
}

# --- Experiments 1, 2, 3, 5: exponential components ---
rates <- c(0.4, 0.6, 0.8, 1.0)

exp1 <- readRDS(stored("paper/exp1_main_comparison.rds"))
exp1$periodic <- unlist(over(exp1$rep, exponential_mae, k = 2, rates = rates))
saveRDS(exp1, stored("paper/exp1_main_comparison.rds"))

exp2 <- readRDS(stored("paper/exp2_k_spectrum.rds"))
exp2$periodic <- unlist(over(seq_len(nrow(exp2)), function(i) {
  exponential_mae(exp2$rep[i], exp2$k[i], rates)
}))
saveRDS(exp2, stored("paper/exp2_k_spectrum.rds"))

exp3 <- readRDS(stored("paper/exp3_scaling.rds"))
exp3_rates <- list(c(0.4, 0.7, 1.0), rates, c(rates, 1.2))
exp3$periodic_median <- mapply(function(k, rates) {
  median(unlist(over(1:50, exponential_mae, k = k, rates = rates)), na.rm = TRUE)
}, exp3$k, exp3_rates)
saveRDS(exp3, stored("paper/exp3_scaling.rds"))

exp5 <- do.call(rbind, lapply(c(0.1, 0.5, 1, 2), function(delta) {
  mae <- unlist(over(1:50, function(rep) {
    set.seed(2026 + rep)
    comp_times <- attr(rdata_scheme1(kofn(k = 2, m = 4))(rates, 300), "comp_times")
    inspection_mae(kofn(k = 2, m = 4), comp_times, delta, rates)
  }))
  data.frame(delta = delta, median_mae = median(mae, na.rm = TRUE),
             mean_mae = mean(mae, na.rm = TRUE), conv = sum(!is.na(mae)))
}))
saveRDS(exp5, stored("paper/exp5_inspection_delta.rds"))

# --- Experiment 7: four Weibull components ---
exp7 <- readRDS(stored("paper/exp7_weibull.rds"))
exp7_par <- c(1.5, 2.5, 1.5, 1.7, 1.5, 1.25, 1.5, 1.0)
mae <- unlist(over(1:50, function(rep) {
  set.seed(2026 + rep)
  comp_times <- vapply(1:4, function(j) {
    rweibull(300, exp7_par[2 * j - 1], exp7_par[2 * j])
  }, numeric(300))
  inspection_mae(kofn(k = 2, m = 4, component = dfr_weibull()), comp_times, 0.5,
                 exp7_par)
}))
periodic <- exp7$mechanism == "periodic"
exp7$median_mae[periodic] <- median(mae, na.rm = TRUE)
exp7$conv[periodic] <- sum(!is.na(mae))
saveRDS(exp7, stored("paper/exp7_weibull.rds"))

# --- Two Weibull components: scheme_comparison.rds and quick.rds ---
truth <- c(1.5, 2, 2, 3)
model <- kofn(k = 2, m = 2, component = dfr_weibull())
estimate <- function(fit) {
  if (!fit$converged) return(rep(NA_real_, 9))
  c(coef(fit), sqrt(diag(vcov(fit))), 0)
}
inspected <- function(seed, n, delta) {
  set.seed(seed)
  estimate(fit_scheme1(model)(rdata_scheme1(model)(truth, n, delta = delta)))
}
as_s1 <- function(x) {
  list(ests = unname(x[, 1:4]), ses = unname(x[, 5:8]),
       conv = as.integer(is.na(x[, 9])), source = "rerun_inspection.R, kofn 0.5.0")
}

comparison <- readRDS(stored("scheme_comparison.rds"))
for (name in names(comparison)) {
  config <- comparison[[name]]$config
  comparison[[name]]$s1 <- as_s1(
    rows(seq_len(config$n_rep), inspected, n = config$n, delta = config$delta))
}
saveRDS(comparison, stored("scheme_comparison.rds"))

quick <- readRDS(stored("quick.rds"))
quick$s1 <- as_s1(rows(seq_len(quick$config$n_rep), inspected,
                       n = quick$config$n, delta = quick$config$delta))
saveRDS(quick, stored("quick.rds"))

# --- Table "Scheme 0 vs Scheme 1" of inst/notes/weibull-em ---
# The same 200 samples of component lifetimes under every scheme. System lifetimes
# do not name the components, so there the one with the smaller scale comes first.
by_scale <- function(x) {
  if (isTRUE(x[2] > x[4])) x[c(3, 4, 1, 2, 7, 8, 5, 6, 9)] else x
}
schemes <- c(system_only = Inf, delta_0.1 = 0.1, delta_0.5 = 0.5, delta_1 = 1,
             delta_2 = 2)
by_sample <- over(1:200, function(seed) {
  vapply(schemes, function(delta) {
    set.seed(seed)
    if (is.infinite(delta)) {
      by_scale(estimate(fit(model)(rdata(model)(truth, 300))))
    } else {
      estimate(fit_scheme1(model)(rdata_scheme1(model)(truth, 300, delta = delta)))
    }
  }, numeric(9))
})
table_of <- function(summary) {
  t(vapply(names(schemes), function(s) {
    ests <- vapply(by_sample, function(x) x[1:4, s], numeric(4))
    summary(ests - truth)
  }, numeric(4)))
}
weibull_em <- list(
  rmse = table_of(function(e) sqrt(rowMeans(e^2, na.rm = TRUE))),
  median_abs_error = table_of(function(e) apply(abs(e), 1, median, na.rm = TRUE)),
  converged = vapply(names(schemes), function(s) {
    mean(vapply(by_sample, function(x) !is.na(x[9, s]), logical(1)))
  }, numeric(1)),
  n = 300, reps = 200, truth = truth, source = "rerun_inspection.R, kofn 0.5.0")
for (what in c("rmse", "median_abs_error")) {
  colnames(weibull_em[[what]]) <- c("shape1", "scale1", "shape2", "scale2")
}
saveRDS(weibull_em, stored("weibull_em_schemes.rds"))

print(round(colMeans(exp1[, -1], na.rm = TRUE), 4))
print(aggregate(cbind(scheme0, periodic) ~ k, exp2, median))
print(exp3)
print(exp5)
print(exp7)
print(weibull_em)
