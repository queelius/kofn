# Weibull Parallel Systems: EM Algorithm for Shape-Scale Estimation

The exponential distribution is the workhorse of reliability theory, but
its constant hazard rate is a strong assumption. Real components exhibit
*increasing* hazard (wear-out), *decreasing* hazard (early-life
failures), or bathtub-shaped hazard curves. The Weibull distribution
captures increasing and decreasing hazard through a single shape
parameter, making it the natural next step beyond exponential models.

This vignette shows why the exponential machinery for parallel system
estimation does not extend to Weibull components, and the two ways in
which `kofn` fits them: an EM algorithm and direct maximization of the
likelihood.

``` r
library(kofn)
library(flexhaz)
```

## Why Weibull?

The Weibull distribution with shape $\alpha$ and scale $\beta$ has
hazard function $h(t) = (\alpha/\beta)(t/\beta)^{\alpha - 1}$. The shape
controls the failure mechanism:

- $\alpha < 1$: decreasing failure rate (DFR) – early-life failures,
  burn-in
- $\alpha = 1$: constant failure rate – exponential (memoryless)
- $\alpha > 1$: increasing failure rate (IFR) – wear-out, fatigue

``` r
t_grid <- seq(0.01, 5, length.out = 200)
alphas <- c(0.5, 1.0, 1.5, 2.5)
beta <- 2.0

plot(NULL, xlim = c(0, 5), ylim = c(0, 3),
     xlab = "Time", ylab = "Hazard rate h(t)",
     main = "Weibull hazard: shape controls failure mechanism")

cols <- c("steelblue", "grey40", "darkorange", "firebrick")
for (i in seq_along(alphas)) {
  a <- alphas[i]
  h <- (a / beta) * (t_grid / beta)^(a - 1)
  lines(t_grid, h, col = cols[i], lwd = 2)
}
legend("topright",
       legend = paste0("alpha = ", alphas),
       col = cols, lwd = 2, bty = "n")
```

![Weibull hazard functions for different shape
parameters.](weibull-em_files/figure-html/weibull-hazard-plot-1.png)

Weibull hazard functions for different shape parameters.

A parallel system with two Weibull components – one DFR (infant
mortality) and one IFR (wear-out) – models a system where one component
is fragile early but the other degrades over time. Neither a pure
exponential nor a single Weibull can capture this heterogeneity.

## What breaks: from exponential to Weibull

For exponential parallel systems, the `kofn` package uses an
*inclusion-exclusion (IE) expansion* that converts the product
$\prod_{i \neq j}\left( 1 - e^{- \lambda_{i}t} \right)$ into a finite
sum of exponentials. Every integral needed for the likelihood, score,
and EM E-step has a closed form.

For Weibull components, the analogous product is
$$\prod\limits_{j = 1}^{m}(1 - e^{- {(t/\beta_{j})}^{\alpha_{j}}}).$$
Expanding this product yields terms like
$\exp\lbrack - \sum_{j \in S}\left( t/\beta_{j} \right)^{\alpha_{j}}\rbrack$.
When the $\alpha_{j}$ differ, the exponent is a sum of *different power
functions* of $t$ – not a linear function. The resulting integrals have
no closed form, so the IE approach that works so well for exponentials
is inapplicable.

Beyond the IE failure, the exponential’s memoryless property also
breaks. For exponentials,
$E\left\lbrack T_{j} \mid T_{j} < t \right\rbrack$ has a simple closed
form. For Weibull, the truncated mean involves the incomplete gamma
function, and the M-step requires solving a transcendental equation for
the shape.

### A difficult likelihood

Direct maximization (`method = "mle"`, the default) climbs the Weibull
parallel system log-likelihood numerically. See
[`?solve_mle`](https://queelius.github.io/kofn/reference/solve_mle.md).
Whatever the method, this likelihood is difficult:

- **Little information about fast components.** Their lifetimes are
  deeply left-censored under Scheme 0. Different $(\alpha,\beta)$
  combinations then produce similar system CDFs, so their estimates vary
  widely.
- **Several local maxima.** A single search often stops at a lower one.
  By default [`fit()`](https://generics.r-lib.org/reference/fit.html)
  runs five searches and keeps the best.
- **No upper limit.** The likelihood grows without bound as the shape of
  one component grows while its scale stays at the smallest observed
  lifetime. The estimate is therefore the highest *local* maximum that
  was found.
- **No maximum at all for some components.** In some samples the
  likelihood keeps rising as one component fails ever earlier.
  [`fit()`](https://generics.r-lib.org/reference/fit.html) then warns
  and sets `converged` to `FALSE`.

``` r
# Generate data from a Weibull parallel system
set.seed(42)
model_mle <- kofn(k = 2, m = 2, component = dfr_weibull(), method = "mle")
gen <- rdata(model_mle)

true_par <- c(1.5, 2.0,   # component 1: shape=1.5, scale=2.0
              2.0, 3.0)    # component 2: shape=2.0, scale=3.0
df <- gen(true_par, n = 50)

# Fit with direct MLE
fit_mle_fn <- fit(model_mle)
result_mle <- fit_mle_fn(df)

cat("Direct MLE estimates:\n")
#> Direct MLE estimates:
cat(sprintf("  Component 1: shape = %.3f, scale = %.3f\n",
            result_mle$shapes[1], result_mle$scales[1]))
#>   Component 1: shape = 3.986, scale = 1.683
cat(sprintf("  Component 2: shape = %.3f, scale = %.3f\n",
            result_mle$shapes[2], result_mle$scales[2]))
#>   Component 2: shape = 1.755, scale = 3.478
cat(sprintf("  Converged: %s\n", result_mle$converged))
#>   Converged: TRUE
```

## The EM algorithm

The EM algorithm replaces the joint optimization by introducing a latent
variable: **which component failed last**. In a parallel system
($k = m$), the system lifetime is $T = \max_{j}T_{j}$, so exactly one
component has $T_{j} = T$ (the critical component) and all others have
$T_{j} < T$ (left-censored). The identity $J = \arg\max_{j}T_{j}$ is
unobserved under Scheme 0.

### E-step: classification and truncated moments

Given current parameter estimates $\theta^{(s)}$, the E-step computes:

1.  **Classification probabilities**: $p_{j}(t) = P(J = j \mid T = t)$,
    the posterior probability that component $j$ failed last. This is
    proportional to $f_{j}(t)\prod_{i \neq j}F_{i}(t)$ – the component
    weight in the system density.

2.  **Truncated power moment**:
    $E\left\lbrack T_{j}^{\alpha_{j}} \mid T_{j} < t \right\rbrack$ for
    left-censored components. Using the substitution
    $U = (T/\beta)^{\alpha} \sim \text{Exp}(1)$, this reduces to an
    incomplete gamma function:
    $$E\left\lbrack T^{k} \mid T < t \right\rbrack = \beta^{k}\frac{\gamma\left( k/\alpha + 1,\;(t/\beta)^{\alpha} \right)}{1 - e^{- {(t/\beta)}^{\alpha}}}.$$

3.  **Truncated log-moment**:
    $E\left\lbrack \log T_{j} \mid T_{j} < t \right\rbrack$, computed
    via numerical differentiation of the incomplete gamma function.

The `kofn` package implements these as
[`trunc_pow_moment()`](https://queelius.github.io/kofn/reference/trunc_pow_moment.md)
and
[`trunc_log_moment_vec()`](https://queelius.github.io/kofn/reference/trunc_log_moment_vec.md):

``` r
# E[T^alpha | T < t] for T ~ Weibull(alpha=1.5, beta=2.0)
alpha <- 1.5
beta <- 2.0
t_trunc <- 3.0

# Scalar interface
pow_moment <- trunc_pow_moment(k = alpha, t = t_trunc,
                               alpha = alpha, beta = beta)
cat(sprintf("E[T^%.1f | T < %.1f] = %.4f\n", alpha, t_trunc, pow_moment))
#> E[T^1.5 | T < 3.0] = 1.8440
cat(sprintf("  (compare: t^alpha = %.4f)\n", t_trunc^alpha))
#>   (compare: t^alpha = 5.1962)

# Vectorized interface (used in EM inner loop)
v_max <- (t_trunc / beta)^alpha
pow_vec <- trunc_pow_moment_vec(k = alpha, v_max_vec = v_max,
                                alpha = alpha, beta = beta)
cat(sprintf("  Vectorized result: %.4f (same)\n", pow_vec))
#>   Vectorized result: 1.8440 (same)

# Truncated log-moment
log_moment <- trunc_log_moment_vec(v_max_vec = v_max,
                                   alpha = alpha, beta = beta)
cat(sprintf("E[log T | T < %.1f] = %.4f\n", t_trunc, log_moment))
#> E[log T | T < 3.0] = 0.1099
cat(sprintf("  (compare: log t = %.4f)\n", log(t_trunc)))
#>   (compare: log t = 1.0986)
```

### M-step: profile optimization

Given the E-step expectations, the M-step maximizes the expected
complete-data log-likelihood. The key insight is that this decomposes
into $m$ independent Weibull MLEs – one per component.

For each component $j$:

1.  **Profile over shape**: Fix $\alpha_{j}$ and solve for the scale in
    closed form:
    $\beta_{j}^{\alpha_{j}} = B_{j}\left( \alpha_{j} \right)/n$, where
    $B_{j}(\alpha) = \sum_{i}\left\lbrack p_{ij} \cdot t_{i}^{\alpha} + \left( 1 - p_{ij} \right) \cdot E\left\lbrack T_{j}^{\alpha} \mid T_{j} < t_{i} \right\rbrack \right\rbrack$.

2.  **Optimize the profile**: Maximize $Q_{j}\left( \alpha_{j} \right)$
    over $\alpha_{j}$ in one dimension using
    [`optimize()`](https://rdrr.io/r/stats/optimize.html).

This avoids the joint $2m$-dimensional optimization of the direct MLE,
replacing it with $m$ one-dimensional optimizations at each EM
iteration.

## EM vs direct MLE comparison

Let us compare the two estimation methods on a concrete example.

``` r
set.seed(123)

# Create models
model_em  <- kofn(k = 2, m = 2, component = dfr_weibull(), method = "em")
model_mle <- kofn(k = 2, m = 2, component = dfr_weibull(), method = "mle")

# True parameters: shapes (1.5, 2.0), scales (2.0, 3.0)
true_par <- c(1.5, 2.0, 2.0, 3.0)

# Generate data
gen <- rdata(model_em)
df <- gen(true_par, n = 50)

# One start each, so that both begin at the same point
# Fit with EM
fit_em_fn <- fit(model_em)
result_em <- fit_em_fn(df, n_starts = 1L)

# Fit with direct MLE
fit_mle_fn <- fit(model_mle)
result_mle <- fit_mle_fn(df, n_starts = 1L)

# Compare
cat("True parameters:\n")
#> True parameters:
cat(sprintf("  Component 1: shape = %.2f, scale = %.2f\n", 1.5, 2.0))
#>   Component 1: shape = 1.50, scale = 2.00
cat(sprintf("  Component 2: shape = %.2f, scale = %.2f\n", 2.0, 3.0))
#>   Component 2: shape = 2.00, scale = 3.00
cat("\nEM estimates:\n")
#> 
#> EM estimates:
cat(sprintf("  Component 1: shape = %.3f, scale = %.3f\n",
            result_em$shapes[1], result_em$scales[1]))
#>   Component 1: shape = 3.336, scale = 2.120
cat(sprintf("  Component 2: shape = %.3f, scale = %.3f\n",
            result_em$shapes[2], result_em$scales[2]))
#>   Component 2: shape = 1.926, scale = 3.111
cat(sprintf("  Converged: %s, Iterations: %d\n",
            result_em$converged, result_em$iterations))
#>   Converged: TRUE, Iterations: 90
cat("\nDirect MLE estimates:\n")
#> 
#> Direct MLE estimates:
cat(sprintf("  Component 1: shape = %.3f, scale = %.3f\n",
            result_mle$shapes[1], result_mle$scales[1]))
#>   Component 1: shape = 3.337, scale = 2.120
cat(sprintf("  Component 2: shape = %.3f, scale = %.3f\n",
            result_mle$shapes[2], result_mle$scales[2]))
#>   Component 2: shape = 1.926, scale = 3.111
cat(sprintf("  Converged: %s\n", result_mle$converged))
#>   Converged: TRUE
cat("\nLog-likelihoods:", logLik(result_em), logLik(result_mle), "\n")
#> 
#> Log-likelihoods: -77.28839 -77.28838
```

Both methods climb the same likelihood, so they give the same estimates
when they reach the same maximum. This is not the highest one. The
default five starts find another, with the roles of the components
exchanged:

``` r
logLik(fit_mle_fn(df))
#> 'log Lik.' -77.13909 (df=4)
```

## Shape effect on estimation difficulty

``` r
# Median absolute error of direct maximization over 100 samples of 300 system
# lifetimes. Set run_long <- TRUE in the setup chunk to run it.
typical_error <- function(true_par, scenario, R = 100, n = 300) {
  m <- length(true_par) / 2
  model <- kofn(k = m, m = m, component = dfr_weibull())
  errors <- matrix(NA, R, 2 * m)
  for (r in seq_len(R)) {
    set.seed(1000 * scenario + r)
    df <- rdata(model)(true_par, n = n)
    set.seed(r)
    result <- suppressWarnings(fit(model)(df))
    if (!result$converged) next
    # System lifetimes do not name the components: order them by scale
    by_scale <- order(result$scales)
    errors[r, ] <- abs(rbind(result$shapes, result$scales)[, by_scale] - true_par)
  }
  c(converged = mean(!is.na(errors[, 1])), apply(errors, 2, median, na.rm = TRUE))
}

alphas <- c(0.5, 1.0, 1.5, 2.0, 3.0)
for (i in seq_along(alphas)) {
  print(round(typical_error(c(alphas[i], 2, alphas[i], 3), scenario = i), 3))
}
```

The table shows the output of that code, run in December 2026: two
components with scales $\left( \beta_{1},\beta_{2} \right) = (2,3)$ and
a common shape $\alpha$, 100 samples of $n = 300$ lifetimes, five starts
per fit. Each entry is a median absolute error. The mean squared error
would not be useful, because a few samples give the fast component a
very large shape.

| $\alpha$ | Converged (%) | Shape, fast | Shape, slow | Scale, fast | Scale, slow |
|:--------:|:-------------:|:-----------:|:-----------:|:-----------:|:-----------:|
|   0.5    |      98       |    0.12     |    0.13     |    1.56     |    2.53     |
|   1.0    |      100      |    0.28     |    0.21     |    0.90     |    0.73     |
|   1.5    |      100      |    0.36     |    0.25     |    0.39     |    0.23     |
|   2.0    |      100      |    0.44     |    0.25     |    0.28     |    0.18     |
|   3.0    |      100      |    0.49     |    0.19     |    0.19     |    0.07     |

1.  **Scales are easier for higher shapes.** Their error falls from
    about the size of the scale itself at $\alpha = 0.5$ to a tenth of
    it or less at $\alpha = 3$. A higher shape concentrates the
    lifetimes.

2.  **The fast component’s shape is the hardest to estimate** when
    $\alpha \geq 1$. Its error stays between 15% and 30% of $\alpha$
    throughout.

**The EM does not change these numbers.** In the first ten samples of
each row, one EM run reached the same log-likelihood as direct
maximization, to within 0.01, in 49 of 50 cases. In the other case it
stopped at a lower maximum. The EM run took longer than the five direct
searches together.

## Mixed shapes: DFR + IFR systems

Real systems contain components with heterogeneous failure mechanisms. A
motor with early-life electrical failures (DFR, $\alpha < 1$) and
mechanical wear-out (IFR, $\alpha > 1$) is a natural example. Nothing in
either method has to change.

``` r
set.seed(456)

# Mixed DFR + IFR: shape (0.8, 1.5), scale (2.0, 3.0)
model_em <- kofn(k = 2, m = 2, component = dfr_weibull(), method = "em")
model_mle <- kofn(k = 2, m = 2, component = dfr_weibull(), method = "mle")

true_par <- c(0.8, 2.0, 1.5, 3.0)
gen <- rdata(model_em)
df <- gen(true_par, n = 50)

fit_em_fn  <- fit(model_em)
fit_mle_fn <- fit(model_mle)

result_em  <- fit_em_fn(df, n_starts = 1L)
result_mle <- fit_mle_fn(df)

cat("Mixed DFR + IFR system: alpha = (0.8, 1.5), beta = (2.0, 3.0)\n\n")
#> Mixed DFR + IFR system: alpha = (0.8, 1.5), beta = (2.0, 3.0)
cat("EM estimates:\n")
#> EM estimates:
cat(sprintf("  Component 1: shape = %.3f (true 0.8), scale = %.3f (true 2.0)\n",
            result_em$shapes[1], result_em$scales[1]))
#>   Component 1: shape = 1.920 (true 0.8), scale = 2.134 (true 2.0)
cat(sprintf("  Component 2: shape = %.3f (true 1.5), scale = %.3f (true 3.0)\n",
            result_em$shapes[2], result_em$scales[2]))
#>   Component 2: shape = 1.275 (true 1.5), scale = 3.222 (true 3.0)
cat("\nDirect MLE estimates:\n")
#> 
#> Direct MLE estimates:
cat(sprintf("  Component 1: shape = %.3f (true 0.8), scale = %.3f (true 2.0)\n",
            result_mle$shapes[1], result_mle$scales[1]))
#>   Component 1: shape = 1.922 (true 0.8), scale = 2.136 (true 2.0)
cat(sprintf("  Component 2: shape = %.3f (true 1.5), scale = %.3f (true 3.0)\n",
            result_mle$shapes[2], result_mle$scales[2]))
#>   Component 2: shape = 1.274 (true 1.5), scale = 3.220 (true 3.0)
```

``` r
mild   <- c(0.8, 2.0, 1.5, 3.0)
strong <- c(0.5, 2.0, 3.0, 3.0)
three  <- c(0.7, 1.5, 1.5, 2.0, 2.5, 3.0)
print(round(typical_error(mild, scenario = 6), 3))
print(round(typical_error(strong, scenario = 7), 3))
print(round(typical_error(three, scenario = 8), 3))
```

The same simulation gives these median absolute errors of the shapes:

- **Mild mix** ($\alpha = (0.8,1.5)$): 0.18 for the fast component and
  0.13 for the slow one.

- **Strong mix** ($\alpha = (0.5,3.0)$): 0.03 and 0.14. Components that
  differ this much are easy to tell apart.

- **Three components** ($\alpha = (0.7,1.5,2.5)$): 0.40, 0.72 and 0.29,
  and only 94 of 100 fits converged. Three components have more local
  maxima. In 6 of 10 samples, a single EM run stopped at a lower maximum
  than five direct searches. Use more starts, or inspect the components.

## Base R stats integration

Fitted `kofn` models have the class `mle_fit` from `algebraic.mle`,
which provides standard R methods for inference. This means
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`logLik()`](https://rdrr.io/r/stats/logLik.html),
[`AIC()`](https://rdrr.io/r/stats/AIC.html),
[`confint()`](https://rdrr.io/r/stats/confint.html), and
[`summary()`](https://rdrr.io/r/base/summary.html) all work out of the
box.

``` r
set.seed(789)
model_em <- kofn(k = 2, m = 2, component = dfr_weibull(), method = "em")
gen <- rdata(model_em)
true_par <- c(1.5, 2.0, 2.0, 3.0)
df <- gen(true_par, n = 50)

fit_em_fn <- fit(model_em)
result <- fit_em_fn(df, n_starts = 1L)

# Coefficient extraction
cat("coef():\n")
#> coef():
print(coef(result))
#> [1] 2.484806 1.961428 1.907836 3.227751

# Variance-covariance matrix (from observed Fisher information)
cat("\nvcov():\n")
#> 
#> vcov():
print(round(vcov(result), 5))
#>          [,1]     [,2]     [,3]     [,4]
#> [1,]  0.63563  0.06267 -0.02118  0.00891
#> [2,]  0.06267  0.38449 -0.24823 -0.20746
#> [3,] -0.02118 -0.24823  0.23348  0.17008
#> [4,]  0.00891 -0.20746  0.17008  0.19079

# Log-likelihood with degrees of freedom
cat("\nlogLik():\n")
#> 
#> logLik():
print(logLik(result))
#> 'log Lik.' -81.96851 (df=4)

# Model selection criteria
cat("\nAIC:", AIC(result), "\n")
#> 
#> AIC: 171.937
cat("BIC:", BIC(result), "\n")
#> BIC: 179.5851

# Confidence intervals (Wald-type, based on Hessian)
cat("\nconfint() (95% Wald intervals):\n")
#> 
#> confint() (95% Wald intervals):
print(confint(result))
#>           2.5%    97.5%
#> [1,] 0.9221958 4.047417
#> [2,] 0.7461057 3.176751
#> [3,] 0.9607825 2.854890
#> [4,] 2.3716550 4.083847

# Full summary
cat("\nsummary():\n")
#> 
#> summary():
print(summary(result))
#> Maximum Likelihood Estimate (Fisherian)
#> ----------------------------------------
#> 
#> Coefficients:
#>      Estimate Std. Error   2.5% 97.5%
#> [1,]   2.4848     0.7973 0.9222 4.047
#> [2,]   1.9614     0.6201 0.7461 3.177
#> [3,]   1.9078     0.4832 0.9608 2.855
#> [4,]   3.2278     0.4368 2.3717 4.084
#> 
#> Log-likelihood: -81.97 
#> AIC: 171.9 
#> Number of observations: 50
```

The confidence intervals are Wald-type, based on the observed Fisher
information (negative inverse Hessian of the log-likelihood). Under
Scheme 0, the shape parameters typically have wider intervals than the
scales, reflecting the information asymmetry: the scale of the
last-failing component is well-determined by the observed system
lifetime, but the shape is harder to identify from the system CDF alone.

## Summary

The Weibull extension to parallel system estimation is not a simple
generalization of the exponential case. Three structural properties
break:

1.  **No IE closed form**: the inclusion-exclusion expansion produces
    sums of different power functions, not simple exponentials.
2.  **No memoryless property**: truncated moments require incomplete
    gamma functions instead of elementary formulas.
3.  **A difficult likelihood**: several local maxima, no upper limit,
    and little information about the fast components.

The EM algorithm deals with the first two by:

- Decomposing the $2m$-dimensional optimization into $m$ independent
  one-dimensional profile optimizations.
- Guaranteeing monotone likelihood increase at every iteration.
- Using numerically stable truncated Weibull moments via the
  $U = (T/\beta)^{\alpha} \sim \text{Exp}(1)$ substitution.

Direct maximization of the same likelihood reaches the same maxima in
less time. The third difficulty comes from the data and the model, so no
algorithm removes it.

For applications requiring even better shape estimation, the package
also supports Scheme 1 (periodic inspection), which provides
component-level interval censoring data. See
[`vignette("periodic-inspection")`](https://queelius.github.io/kofn/articles/periodic-inspection.md)
for details.
