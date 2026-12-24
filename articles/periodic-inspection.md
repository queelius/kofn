# Observation Schemes: Resolving Information Asymmetry via Periodic Inspection

## Introduction

When we observe only the lifetime of a parallel system — the time until
the *last* component fails — the system lifetime
$T = \max\left( T_{1},\ldots,T_{m} \right)$ is a single number, but we
want to recover $m$ individual component lifetime distributions.
Components that fail quickly (“fast” components) have $F_{j}(T)$ close
to 1 at the system failure time, contributing little curvature to the
likelihood. Slow components dominate the system density and are
estimated better. This **information asymmetry** is the central
practical obstacle.

This vignette shows how **periodic inspection** — checking which
components have failed at regular intervals — resolves this asymmetry at
surprisingly low cost.

## 1. The observation scheme hierarchy

The `kofn` package defines three observation schemes, ordered from least
to most informative (**Scheme 2 \> Scheme 1 \> Scheme 0**):

| Scheme   | What is observed                                 | Simulate with                                                                                                      |
|----------|--------------------------------------------------|--------------------------------------------------------------------------------------------------------------------|
| Scheme 0 | System lifetime only (black box)                 | [`rdata()`](https://queelius.github.io/likelihood.model/reference/rdata.html)                                      |
| Scheme 1 | System lifetime + periodic component inspections | [`rdata_scheme1()`](https://queelius.github.io/kofn/reference/rdata_scheme1.md)                                    |
| Scheme 2 | All component lifetimes exactly (complete data)  | the `comp_times` attribute of [`rdata_scheme1()`](https://queelius.github.io/kofn/reference/rdata_scheme1.md) data |

Scheme 1 occupies the practical middle ground. At each inspection time
$\ell\delta$, we record which components have already failed. This
requires only periodic access to the system.

Under Scheme 0 the system lifetime itself can be censored. The
`observe_*()` functions describe that. They act on the system lifetime
and say nothing about individual components.

``` r
# System lifetime, right-censored at tau
obs0 <- observe_right_censor(tau = 100)
obs0(42.7)    # exact observation
#> $t
#> [1] 42.7
#> 
#> $omega
#> [1] "exact"
#> 
#> $t_upper
#> [1] NA
obs0(150.0)   # right-censored at tau = 100
#> $t
#> [1] 100
#> 
#> $omega
#> [1] "right"
#> 
#> $t_upper
#> [1] NA

# System checked only every 5 time units
obs1 <- observe_periodic(delta = 5, tau = 100)
obs1(42.7)    # failure in interval [40, 45)
#> $t
#> [1] 40
#> 
#> $omega
#> [1] "interval"
#> 
#> $t_upper
#> [1] 45
obs1(150.0)   # right-censored
#> $t
#> [1] 100
#> 
#> $omega
#> [1] "right"
#> 
#> $t_upper
#> [1] NA

# System lifetime recorded exactly
obs2 <- observe_exact()
obs2(42.7)    # exact observation, always
#> $t
#> [1] 42.7
#> 
#> $omega
#> [1] "exact"
#> 
#> $t_upper
#> [1] NA
```

## 2. The information asymmetry problem

To see why Scheme 0 struggles, consider a two-component Weibull parallel
system with parameters:

- Component 1 (fast): shape $\alpha_{1} = 1.5$, scale $\beta_{1} = 2.0$
- Component 2 (slow): shape $\alpha_{2} = 2.0$, scale $\beta_{2} = 3.0$

Component 1 has a median lifetime of about 1.6 time units; Component 2’s
median is about 2.5. At the system failure time
$T = \max\left( T_{1},T_{2} \right)$, the fast component is the more
likely to have failed earlier. Its CDF $F_{1}(T)$ is then close to 1, so
the likelihood changes little with Component 1’s parameters.

``` r
set.seed(42)

# True parameters: (shape_1, scale_1, shape_2, scale_2)
theta_true <- c(1.5, 2.0, 2.0, 3.0)

# Create the Weibull parallel system model (EM for Scheme 0)
model_em <- kofn(k = 2, m = 2, component = dfr_weibull(), method = "em")

# Generate Scheme 0 data (system lifetimes only)
gen <- rdata(model_em)
df0 <- gen(theta_true, n = 100)

cat("System lifetime summary:\n")
#> System lifetime summary:
summary(df0$t)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>  0.5859  1.9135  2.8543  3.0707  3.9466  8.2247

# At the median system lifetime, how much has each component's CDF accumulated?
t_med <- median(df0$t)
cat(sprintf("\nAt median system time %.2f:\n", t_med))
#> 
#> At median system time 2.85:
cat(sprintf("  F_1(t) = %.4f  (fast component)\n",
            pweibull(t_med, shape = 1.5, scale = 2.0)))
#>   F_1(t) = 0.8182  (fast component)
cat(sprintf("  F_2(t) = %.4f  (slow component)\n",
            pweibull(t_med, shape = 2.0, scale = 3.0)))
#>   F_2(t) = 0.5955  (slow component)
```

The likelihood therefore carries much less information about
$\alpha_{1}$ and $\beta_{1}$ than about the slow component. Fitting
under Scheme 0 shows it in the standard errors:

``` r
# Fit under Scheme 0 using the EM algorithm
solver <- fit(model_em)
mle0 <- solver(df0, n_starts = 1L)

est0 <- coef(mle0)
cat("Scheme 0 estimates vs truth:\n")
#> Scheme 0 estimates vs truth:
cat(sprintf("  Component 1 (fast): shape = %.3f (true: 1.500), scale = %.3f (true: 2.000)\n",
            est0[1], est0[2]))
#>   Component 1 (fast): shape = 3.067 (true: 1.500), scale = 1.496 (true: 2.000)
cat(sprintf("  Component 2 (slow): shape = %.3f (true: 2.000), scale = %.3f (true: 3.000)\n",
            est0[3], est0[4]))
#>   Component 2 (slow): shape = 1.879 (true: 2.000), scale = 3.345 (true: 3.000)

# Standard errors from the variance-covariance matrix
se_vec <- tryCatch({
  V <- vcov(mle0)
  if (is.null(V)) rep(NA_real_, length(coef(mle0))) else sqrt(diag(V))
}, error = function(e) rep(NA_real_, length(coef(mle0))))
if (!any(is.na(se_vec))) {
  cat(sprintf("\n  SE(shape_1) = %.3f,  SE(shape_2) = %.3f\n",
              se_vec[1], se_vec[3]))
  cat(sprintf("  SE ratio (fast/slow): %.1fx\n", se_vec[1] / se_vec[3]))
}
#> 
#>   SE(shape_1) = 0.879,  SE(shape_2) = 0.190
#>   SE ratio (fast/slow): 4.6x
```

The SE ratio reflects a genuine information gap, not an algorithm
deficiency.

## 3. Scheme 1: Periodic inspection

Under Scheme 1, we supplement system-level observation with periodic
inspections. At each inspection time $\ell\delta$ (for
$\ell = 1,2,\ldots$), we check each component and record whether it has
failed. This localizes each component’s failure time to an inspection
interval $\lbrack a_{j}^{-},a_{j}^{+})$ where
$a_{j}^{+} - a_{j}^{-} = \delta$.

### The likelihood

The likelihood is the joint probability of the system failure time and
all the inspection intervals. In a parallel system one component fails
at $t_{i}$, the system failure time. The others fail inside their own
intervals, before $t_{i}$:

$$L_{i}(\theta) = \sum\limits_{j\,:\, a_{ij}^{-} \leq t_{i} < a_{ij}^{+}}\underset{\text{last to fail}}{\underbrace{f_{j}\left( t_{i} \right)}}\;\prod\limits_{l \neq j}\underset{{\text{failed in its interval, before}\mspace{6mu}}t_{i}}{\underbrace{\left\lbrack F_{l}\left( \min\left( a_{il}^{+},t_{i} \right) \right) - F_{l}\left( a_{il}^{-} \right) \right\rbrack}}$$

where $\lbrack a_{ij}^{-},a_{ij}^{+})$ is the inspection interval
containing component $j$’s failure time. The sum runs over the
components that could have been the last to fail, those whose interval
contains $t_{i}$.

The factors are not independent. The system failure time is itself one
of the component failure times, so multiplying the system density by an
interval probability for every component would count that failure twice.

Even a wide interval provides information: knowing that the fast
component failed in $\lbrack 0,\delta)$ versus $\lbrack\delta,2\delta)$
constrains the hazard function in a way that the system-level
observation alone cannot. The `kofn` package provides dedicated
functions for Scheme 1:

``` r
# Generate data under Scheme 1 with delta = 0.5
model_wei <- kofn(k = 2, m = 2, component = dfr_weibull())
gen_s1 <- rdata_scheme1(model_wei)
df1 <- gen_s1(theta_true, n = 100, delta = 0.5)

cat("Scheme 1 data (first 6 observations):\n")
#> Scheme 1 data (first 6 observations):
print(head(df1))
#>          t comp_lower_1 comp_upper_1 comp_lower_2 comp_upper_2
#> 1 2.556432          0.0          0.5          2.5          3.0
#> 2 2.701081          1.5          2.0          2.5          3.0
#> 3 5.026235          0.5          1.0          5.0          5.5
#> 4 3.169580          1.5          2.0          3.0          3.5
#> 5 3.009575          3.0          3.5          1.0          1.5
#> 6 1.746040          1.5          2.0          0.5          1.0

cat("\nColumn meanings:\n")
#> 
#> Column meanings:
cat("  t:            exact system failure time\n")
#>   t:            exact system failure time
cat("  comp_lower_j: lower bound of component j's inspection interval\n")
#>   comp_lower_j: lower bound of component j's inspection interval
cat("  comp_upper_j: upper bound of component j's inspection interval\n")
#>   comp_upper_j: upper bound of component j's inspection interval
```

``` r
# Fit under Scheme 1
solver_s1 <- fit_scheme1(model_wei)
mle1 <- solver_s1(df1, n_starts = 1L)

est1 <- coef(mle1)
cat("Scheme 1 (delta = 0.5) estimates vs truth:\n")
#> Scheme 1 (delta = 0.5) estimates vs truth:
cat(sprintf("  Component 1 (fast): shape = %.3f (true: 1.500), scale = %.3f (true: 2.000)\n",
            est1[1], est1[2]))
#>   Component 1 (fast): shape = 1.686 (true: 1.500), scale = 2.249 (true: 2.000)
cat(sprintf("  Component 2 (slow): shape = %.3f (true: 2.000), scale = %.3f (true: 3.000)\n",
            est1[3], est1[4]))
#>   Component 2 (slow): shape = 1.947 (true: 2.000), scale = 2.950 (true: 3.000)
```

## 4. Scheme 0 vs Scheme 1 comparison

The real test is a controlled comparison using the same true parameters.
We generate data from a common set of component lifetimes and fit under
both schemes.

``` r
set.seed(123)

n <- 100
m <- 2
alpha_true <- c(1.5, 2.0)
beta_true  <- c(2.0, 3.0)
theta_true <- c(alpha_true[1], beta_true[1], alpha_true[2], beta_true[2])
delta <- 0.5

# Generate component lifetimes directly
comp_times <- matrix(0, nrow = n, ncol = m)
for (j in seq_len(m)) {
  comp_times[, j] <- rweibull(n, shape = alpha_true[j], scale = beta_true[j])
}
sys_times <- apply(comp_times, 1, max)

# --- Scheme 0: system lifetime only ---
df_s0 <- data.frame(t = sys_times)
model_em <- kofn(k = 2, m = 2, component = dfr_weibull(), method = "em")
solver_em <- fit(model_em)
mle_s0 <- solver_em(df_s0, n_starts = 1L)

# --- Scheme 1: add inspection intervals ---
df_s1 <- data.frame(t = sys_times)
for (j in seq_len(m)) {
  df_s1[[paste0("comp_lower_", j)]] <- floor(comp_times[, j] / delta) * delta
  df_s1[[paste0("comp_upper_", j)]] <- floor(comp_times[, j] / delta) * delta + delta
}
model_mle <- kofn(k = 2, m = 2, component = dfr_weibull(), method = "mle")
solver_s1 <- fit_scheme1(model_mle)
mle_s1 <- solver_s1(df_s1, n_starts = 1L)

# --- Display results ---
cat("=== Single-sample comparison (n = 100) ===\n\n")
#> === Single-sample comparison (n = 100) ===
results <- data.frame(
  Parameter = c("shape_1", "scale_1", "shape_2", "scale_2"),
  Truth     = theta_true,
  Scheme_0  = round(coef(mle_s0), 3),
  Scheme_1  = round(coef(mle_s1), 3)
)
results$Error_S0 <- round(abs(results$Scheme_0 - results$Truth), 3)
results$Error_S1 <- round(abs(results$Scheme_1 - results$Truth), 3)
print(results, row.names = FALSE)
#>  Parameter Truth Scheme_0 Scheme_1 Error_S0 Error_S1
#>    shape_1   1.5    0.720    1.479    0.780    0.021
#>    scale_1   2.0    0.778    1.978    1.222    0.022
#>    shape_2   2.0    3.189    2.294    1.189    0.294
#>    scale_2   3.0    3.095    2.839    0.095    0.161
```

### Monte Carlo comparison

``` r
# Monte Carlo comparison: run_long = TRUE to execute
set.seed(2024)
n_rep <- 100
solver_mle <- fit(model_mle)  # same likelihood as EM, much faster
n <- 300
delta <- 0.5

est_s0 <- matrix(NA, nrow = n_rep, ncol = 4)
est_s1 <- matrix(NA, nrow = n_rep, ncol = 4)
conv_s0 <- logical(n_rep)
conv_s1 <- logical(n_rep)

for (r in seq_len(n_rep)) {
  # Generate common component lifetimes
  comp_times <- matrix(0, nrow = n, ncol = m)
  for (j in seq_len(m)) {
    comp_times[, j] <- rweibull(n, shape = alpha_true[j], scale = beta_true[j])
  }
  sys_times <- apply(comp_times, 1, max)

  # Scheme 0
  df_s0 <- data.frame(t = sys_times)
  df_s0$omega <- "exact"
  res0 <- solver_mle(df_s0, n_starts = 5L)
  if (res0$converged) {
    # System lifetimes do not name the components: put the smaller scale first
    by_scale <- order(res0$scales)
    est_s0[r, ] <- rbind(res0$shapes, res0$scales)[, by_scale]
    conv_s0[r] <- TRUE
  }

  # Scheme 1
  df_s1 <- data.frame(t = sys_times)
  for (j in seq_len(m)) {
    df_s1[[paste0("comp_lower_", j)]] <- floor(comp_times[, j] / delta) * delta
    df_s1[[paste0("comp_upper_", j)]] <- floor(comp_times[, j] / delta) * delta + delta
  }
  res1 <- tryCatch(solver_s1(df_s1, n_starts = 1L),
                    error = function(e) NULL)
  if (!is.null(res1) && res1$converged) {
    est_s1[r, ] <- coef(res1)
    conv_s1[r] <- TRUE
  }

  if (r %% 50 == 0) message(sprintf("  Replicate %d / %d", r, n_rep))
}

# Median absolute error of the converged replicates. A few Scheme 0 fits are so
# far off that they alone would decide the RMSE.
typical_error <- function(est, truth) median(abs(est - truth), na.rm = TRUE)

cat("\n=== Median absolute error (n = 300, n_rep = 100) ===\n\n")
param_names <- c("shape_1", "scale_1", "shape_2", "scale_2")
for (p in seq_along(theta_true)) {
  e0 <- typical_error(est_s0[, p], theta_true[p])
  e1 <- typical_error(est_s1[, p], theta_true[p])
  cat(sprintf("  %-8s  Scheme 0: %.3f   Scheme 1: %.3f   ratio: %.1fx\n",
              param_names[p], e0, e1, e0 / e1))
}
cat(sprintf("\n  Convergence: Scheme 0 = %d/%d, Scheme 1 = %d/%d\n",
            sum(conv_s0), n_rep, sum(conv_s1), n_rep))
```

``` r
# Output of the chunk above, run in December 2026:
cat("=== Median absolute error (n = 300, n_rep = 100, pre-computed) ===\n\n")
#> === Median absolute error (n = 300, n_rep = 100, pre-computed) ===
cat("  shape_1   Scheme 0: 0.354   Scheme 1: 0.055   ratio: 6.5x\n")
#>   shape_1   Scheme 0: 0.354   Scheme 1: 0.055   ratio: 6.5x
cat("  scale_1   Scheme 0: 0.528   Scheme 1: 0.052   ratio: 10.1x\n")
#>   scale_1   Scheme 0: 0.528   Scheme 1: 0.052   ratio: 10.1x
cat("  shape_2   Scheme 0: 0.289   Scheme 1: 0.062   ratio: 4.7x\n")
#>   shape_2   Scheme 0: 0.289   Scheme 1: 0.062   ratio: 4.7x
cat("  scale_2   Scheme 0: 0.307   Scheme 1: 0.050   ratio: 6.1x\n")
#>   scale_2   Scheme 0: 0.307   Scheme 1: 0.050   ratio: 6.1x
cat("\n  Convergence: Scheme 0 = 100/100, Scheme 1 = 100/100\n")
#> 
#>   Convergence: Scheme 0 = 100/100, Scheme 1 = 100/100
```

**Periodic inspection helps the worst-estimated component most.** The
typical error of the fast component’s parameters falls by a factor of 6
to 10, that of the slow component’s by a factor of 5 to 6.

## 5. Sensitivity to inspection interval width

A natural concern is whether the benefit of Scheme 1 depends on having a
fine inspection grid. For this system it depends on it only weakly.

``` r
# Sensitivity analysis: delta in {0.1, 0.5, 1.0, 2.0}
set.seed(2024)
rmse <- function(est, truth) sqrt(mean((est - truth)^2, na.rm = TRUE))
deltas <- c(0.1, 0.5, 1.0, 2.0)
n_rep_sens <- 100
n <- 300

rmse_by_delta <- matrix(NA, nrow = length(deltas), ncol = 4)
rownames(rmse_by_delta) <- paste0("delta=", deltas)
colnames(rmse_by_delta) <- c("shape_1", "scale_1", "shape_2", "scale_2")

for (d_idx in seq_along(deltas)) {
  delta_d <- deltas[d_idx]
  est_d <- matrix(NA, nrow = n_rep_sens, ncol = 4)

  for (r in seq_len(n_rep_sens)) {
    comp_times <- matrix(0, nrow = n, ncol = m)
    for (j in seq_len(m)) {
      comp_times[, j] <- rweibull(n, shape = alpha_true[j], scale = beta_true[j])
    }
    sys_times <- apply(comp_times, 1, max)

    df_d <- data.frame(t = sys_times)
    for (j in seq_len(m)) {
      df_d[[paste0("comp_lower_", j)]] <- floor(comp_times[, j] / delta_d) * delta_d
      df_d[[paste0("comp_upper_", j)]] <- floor(comp_times[, j] / delta_d) * delta_d + delta_d
    }

    res_d <- tryCatch(solver_s1(df_d, n_starts = 1L),
                      error = function(e) NULL)
    if (!is.null(res_d) && res_d$converged) {
      est_d[r, ] <- coef(res_d)
    }
  }

  for (p in 1:4) {
    rmse_by_delta[d_idx, p] <- rmse(est_d[, p], theta_true[p])
  }
  message(sprintf("  delta = %.1f complete", delta_d))
}

cat("\n=== RMSE by inspection interval width ===\n\n")
print(round(rmse_by_delta, 4))
```

``` r
# Output of the chunk above, run in December 2026:
cat("=== RMSE by inspection interval width (n = 300, n_rep = 100, pre-computed) ===\n\n")
#> === RMSE by inspection interval width (n = 300, n_rep = 100, pre-computed) ===
cat("  delta    shape_1   scale_1   shape_2   scale_2\n")
#>   delta    shape_1   scale_1   shape_2   scale_2
cat("  -----    -------   -------   -------   -------\n")
#>   -----    -------   -------   -------   -------
cat("  0.1      0.0686    0.0869    0.0915    0.0880\n")
#>   0.1      0.0686    0.0869    0.0915    0.0880
cat("  0.5      0.0709    0.0849    0.0862    0.0885\n")
#>   0.5      0.0709    0.0849    0.0862    0.0885
cat("  1.0      0.0786    0.1015    0.1018    0.0857\n")
#>   1.0      0.0786    0.1015    0.1018    0.0857
cat("  2.0      0.1202    0.0969    0.1008    0.0918\n")
#>   2.0      0.1202    0.0969    0.1008    0.0918
```

**Even coarse inspection intervals help a great deal.** Going from
$\delta = 0.1$ to $\delta = 2.0$ raises the RMSE of the fast component’s
shape by a factor of about 1.8 and barely changes the rest. An interval
of 2.0 is longer than the fast component’s median lifetime. With
complete data the large-sample standard errors would be 0.068, 0.081,
0.090 and 0.091, so $\delta = 0.1$ is already close to the best
possible.

## 6. Information-theoretic interpretation

Under Scheme 0, the fast component’s information comes through
$F_{1}(t)$, and it changes little with Component 1’s parameters when it
is close to 1 — a flat likelihood surface. Under Scheme 1, the
interval-censoring term
$F_{j}\left( a_{j}^{+} \right) - F_{j}\left( a_{j}^{-} \right)$ varies
meaningfully with the parameters even for the fast component: two
inspection intervals suffice to distinguish increasing from decreasing
hazard.

``` r
# Demonstrate: how much does F_j(a+) - F_j(a-) vary with shape?
t_fail <- 1.0  # a typical failure time for the fast component
delta <- 0.5
a_lower <- floor(t_fail / delta) * delta
a_upper <- a_lower + delta

shapes_grid <- seq(0.5, 3.0, by = 0.1)
probs <- sapply(shapes_grid, function(alpha) {
  pweibull(a_upper, shape = alpha, scale = 2.0) -
    pweibull(a_lower, shape = alpha, scale = 2.0)
})

plot(shapes_grid, probs, type = "l", lwd = 2,
     xlab = expression(alpha[1] ~ "(shape parameter)"),
     ylab = expression(F[1](a^"+") - F[1](a^"-")),
     main = "Interval probability varies with shape",
     sub = sprintf("Interval [%.1f, %.1f), scale = 2.0", a_lower, a_upper))
abline(v = 1.5, lty = 2, col = "red")
text(1.5, max(probs) * 0.9, expression(alpha[1] == 1.5 ~ "(truth)"),
     pos = 4, col = "red")
```

![](periodic-inspection_files/figure-html/information-anatomy-1.png)

The interval probability has substantial curvature as a function of the
shape parameter. This is precisely the information that Scheme 0 lacks —
and that Scheme 1 provides for free.

## 7. Fisher information comparison

The
[`compare_fisher_info()`](https://queelius.github.io/kofn/reference/compare_fisher_info.md)
function quantifies the total information content of each scheme using
the determinant of the Fisher information matrix. The determinant ratio
$\det\left( I_{{\text{Scheme}\mspace{6mu}}k} \right)/\det\left( I_{{\text{Scheme}\mspace{6mu}}\ell} \right)$
is a scalar summary of relative efficiency, with values less than 1
indicating that Scheme $\ell$ is more informative.

``` r
set.seed(1)
fi <- compare_fisher_info(
  shapes = c(1.5, 2.0),
  scales = c(2.0, 3.0),
  n = 200, delta = 0.5, n_rep = 30,
  component = dfr_weibull()
)

cat("=== Fisher Information Determinant Comparison ===\n\n")
cat(sprintf("  Median det(I), Scheme 0: %.4e\n", fi$median_det["scheme0"]))
cat(sprintf("  Median det(I), Scheme 1: %.4e\n", fi$median_det["scheme1"]))
cat(sprintf("  Median det(I), Scheme 2: %.4e\n", fi$median_det["scheme2"]))
cat(sprintf("\n  Efficiency ratios:\n"))
cat(sprintf("    Scheme 0 / Scheme 1 = %.1e\n", fi$efficiency_01))
cat(sprintf("    Scheme 1 / Scheme 2 = %.4f  (Scheme 1 recovers %.0f%% of complete-data info)\n",
            fi$efficiency_12, fi$efficiency_12 * 100))
cat(sprintf("    Scheme 0 / Scheme 2 = %.1e\n", fi$efficiency_02))
```

``` r
# Output of the chunk above, run in December 2026:
cat("=== Fisher Information Determinant Comparison (pre-computed) ===\n\n")
#> === Fisher Information Determinant Comparison (pre-computed) ===
cat("  Median det(I), Scheme 0: 1.13e+03\n")
#>   Median det(I), Scheme 0: 1.13e+03
cat("  Median det(I), Scheme 1: 1.03e+08\n")
#>   Median det(I), Scheme 1: 1.03e+08
cat("  Median det(I), Scheme 2: 1.20e+08\n")
#>   Median det(I), Scheme 2: 1.20e+08
cat("\n  Efficiency ratios:\n")
#> 
#>   Efficiency ratios:
cat("    Scheme 0 / Scheme 1 = 1.1e-05\n")
#>     Scheme 0 / Scheme 1 = 1.1e-05
cat("    Scheme 1 / Scheme 2 = 0.86    (Scheme 1 recovers 86% of complete-data info)\n")
#>     Scheme 1 / Scheme 2 = 0.86    (Scheme 1 recovers 86% of complete-data info)
cat("    Scheme 0 / Scheme 2 = 9.4e-06\n")
#>     Scheme 0 / Scheme 2 = 9.4e-06
```

Scheme 1 with $\delta = 0.5$ recovers about 86% of the complete-data
information. The rest is the cost of interval censoring. Inspections are
a coarser record of the same component lifetimes, so this ratio cannot
exceed 1 apart from sampling noise.

By this measure Scheme 0 keeps almost nothing: about 0.00001 of the
complete-data determinant. The determinant multiplies the losses in all
four parameters, so it shrinks much faster than the precision of any
single one.

## 8. Scheme 1 across the k-spectrum

The analysis above focused on parallel systems ($k = m$). Does periodic
inspection help at other values of $k$? We compare Scheme 0 vs Scheme 1
for a 4-component exponential system across the full k-spectrum. Both
fits start at the true rates to save time. With real data, use several
starts and keep the one with the highest likelihood.

``` r
set.seed(42)
rates <- c(1.0, 0.8, 0.6, 0.4)
rates_sorted <- sort(rates)
n <- 50

k_results <- data.frame(
  k = 2:4,
  type = c("2-of-4", "3-of-4", "parallel"),
  s0_mean_err = NA_real_,
  s1_mean_err = NA_real_,
  improvement = NA_character_
)

for (idx in seq_len(nrow(k_results))) {
  k <- k_results$k[idx]
  model_k <- kofn(k = k, m = 4, component = dfr_exponential())

  # Scheme 0: system lifetime only
  gen0 <- rdata(model_k)
  dat0 <- gen0(theta = rates, n = n)
  fitter0 <- fit(model_k)
  res0 <- fitter0(dat0, par0 = rates, n_starts = 1)

  # Scheme 1: periodic inspection (delta = 0.5)
  s1gen <- rdata_scheme1(model_k)
  dat1 <- s1gen(theta = rates, n = n, delta = 0.5)
  fitter1 <- fit_scheme1(model_k)
  res1 <- fitter1(dat1, par0 = rates, n_starts = 1)

  if (res0$converged) {
    k_results$s0_mean_err[idx] <- round(
      mean(abs(sort(coef(res0)) - rates_sorted)), 3)
  }
  if (res1$converged) {
    k_results$s1_mean_err[idx] <- round(
      mean(abs(sort(coef(res1)) - rates_sorted)), 3)
  }
  if (!is.na(k_results$s0_mean_err[idx]) && !is.na(k_results$s1_mean_err[idx])) {
    ratio <- k_results$s0_mean_err[idx] / k_results$s1_mean_err[idx]
    k_results$improvement[idx] <- sprintf("%.0fx", ratio)
  }
}
k_results
#>   k     type s0_mean_err s1_mean_err improvement
#> 1 2   2-of-4       0.317       0.059          5x
#> 2 3   3-of-4       0.200       0.067          3x
#> 3 4 parallel       0.220       0.075          3x
```

In these samples, inspection lowers the mean error at every $k$ shown.

When $k < m$, some components outlive the system. The likelihood is
still exact: it adds up every way the intervals allow $k - 1$ failures
before $t_{i}$ and $m - k$ after it.
[`rdata_scheme1()`](https://queelius.github.io/kofn/reference/rdata_scheme1.md)
keeps inspecting after the system has failed, so the survivors get
finite intervals too. If inspection stops at system failure, give each
survivor the interval from its last inspection to `Inf`.

For series systems ($k = 1$), the usual data are candidate causes of
failure rather than inspection intervals. The `maskedcauses` package
handles those.

## 9. Practical guidelines

The results in this vignette point to clear practical recommendations:

**When to use periodic inspection.** Whenever component-level parameter
estimates are needed and continuous monitoring is infeasible. The
information gain from even coarse inspection is dramatic — particularly
for components whose lifetimes are short relative to the system.

**Choosing the inspection interval.** The choice of $\delta$ is
forgiving. A reasonable starting point is a $\delta$ no longer than the
median lifetime of the fastest component. In the simulation above, that
choice was already close to complete data. Finer inspection helps, but
with diminishing returns.

**When Scheme 0 suffices.** If only the lifetime of the system matters,
system lifetimes are enough. They cannot tell similar components apart.
Swapping two components leaves the likelihood unchanged, so the
information matrix becomes singular as their distributions approach each
other.

**The cost-benefit tradeoff.** Periodic inspection has real operational
cost, but a single inspection during the system’s lifetime is better
than none, and a few inspections capture most of the available
information. The case for periodic inspection is strong: it transforms
an ill-conditioned estimation problem into a well-conditioned one at
modest cost.
