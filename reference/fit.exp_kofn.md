# MLE fitting for exponential k-out-of-n model

Returns a closure `function(df, par0, n_starts)` that computes the
maximum likelihood estimate of the component rate parameters.

## Usage

``` r
# S3 method for class 'exp_kofn'
fit(object, ...)
```

## Arguments

- object:

  An `exp_kofn` object created by
  [`kofn()`](https://queelius.github.io/kofn/reference/kofn.md).

- ...:

  Additional arguments (ignored).

## Value

A function `function(df, par0 = NULL, n_starts = 5L)` returning a fitted
model (class `mle_fit`, from algebraic.mle).

## Details

Uses multi-start optimization with
[`solve_mle`](https://queelius.github.io/kofn/reference/solve_mle.md),
which describes what `converged` means. Standard errors are computed
from the observed Fisher information (negative Hessian) at the MLE.

## Examples

``` r
# \donttest{
model <- kofn(k = 2, m = 2, component = dfr_exponential())
set.seed(42)
df <- rdata(model)(c(1, 2), n = 50)
result <- fit(model)(df)
coef(result)
#> [1] 0.7739143 3.7111874
# }
```
