# Default MLE solver for positive parameters

Multi-start optimization via compositional.mle: BFGS, and Nelder-Mead if
BFGS does not reach a maximum. Both search over the logarithms of the
parameters, so the result does not depend on the units of the data. Runs
from `par0` and from `n_starts - 1` random perturbations of it.

## Usage

``` r
solve_mle(neg_ll, par0, n_par, n_starts = 5L, nobs = NULL)
```

## Arguments

- neg_ll:

  Function of `par` only: negative log-likelihood. A value that is not
  finite, or at least `.Machine$double.xmax / 2`, means that the
  likelihood is zero there.

- par0:

  Numeric vector of initial parameter values.

- n_par:

  Integer number of parameters.

- n_starts:

  Integer number of starts (default 5).

- nobs:

  Integer number of observations.

## Value

An `mle_numerical` result object (from algebraic.mle) with
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`logLik()`](https://rdrr.io/r/stats/logLik.html), etc.

## Convergence

The result is the highest maximum that any start reached and that passed
the checks in
[`is_converged`](https://queelius.github.io/compositional.mle/reference/is_converged.html).
If no start passed, it is the point with the highest log-likelihood, and
`converged` is `FALSE`.

`converged` is also `FALSE`, with a warning, if the search ended where
some parameter no longer matters: the log-likelihood changes by less
than 0.005 when that parameter is made 2.7 times larger, or smaller.
This happens when the likelihood keeps rising, or stays level, as a
component fails ever earlier or ever later. The parameters of that
component then have no estimate. Other starting values may lead to a
proper maximum.

## Examples

``` r
# Fit a simple exponential rate from positive data
x <- rexp(100, rate = 0.5)
neg_ll <- function(rate) -sum(dexp(x, rate, log = TRUE))
fit <- solve_mle(neg_ll, par0 = 1, n_par = 1, nobs = length(x))
coef(fit)
#> [1] 0.5080863
```
