# Fit k-out-of-n system MLE under Scheme 1 (periodic inspection)

Returns a closure that fits the model to Scheme 1 data using multi-start
optimization.

## Usage

``` r
fit_scheme1(model, ...)
```

## Arguments

- model:

  A `kofn` model object (exponential or Weibull).

- ...:

  Additional arguments (currently unused).

## Value

A function `function(df, par0 = NULL, n_starts = 5L)` that returns a
fitted model (class `mle_fit`, from algebraic.mle).

## Details

The solver is
[`solve_mle`](https://queelius.github.io/kofn/reference/solve_mle.md),
which describes what `converged` means.

Standard errors are computed from the numerical Hessian at the MLE.

## Examples

``` r
# \donttest{
model <- kofn(k = 2, m = 2, component = dfr_exponential())
set.seed(42)
df <- rdata_scheme1(model)(c(1, 2), n = 50, delta = 1.0)
result <- fit_scheme1(model)(df)
coef(result)
#> [1] 1.179229 1.584242
# }
```
