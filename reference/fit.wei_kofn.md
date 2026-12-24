# Fit Weibull k-out-of-n system model

Returns a closure that fits the model to data. Two methods are
available:

## Usage

``` r
# S3 method for class 'wei_kofn'
fit(object, ...)
```

## Arguments

- object:

  A `wei_kofn` object.

- ...:

  Additional arguments (currently unused).

## Value

A function `function(df, par0, ...)` that returns a fitted model (class
`mle_fit`, from algebraic.mle) with elements `converged`, `shapes` and
`scales`.

## Details

- `"em"`:

  EM algorithm for parallel systems (k = m only). Treats the identity of
  the last-failing component as latent data. Uses truncated Weibull
  moments for the E-step and profile optimization over shape with
  closed-form scale for the M-step. Needs exact system lifetimes:
  censored rows are an error.

- `"mle"`:

  Direct maximization with
  [`solve_mle`](https://queelius.github.io/kofn/reference/solve_mle.md).
  Works for any k-out-of-n structure.

The returned solver accepts these additional arguments:

- `par0`:

  Initial parameter vector (length 2\*m, interleaved shape/scale). If
  `NULL`, the search starts near the best fit with all components equal.

- `n_starts`:

  Number of multi-start attempts (default: 5).

- `tol`:

  The EM iterations stop when the log-likelihood changes by less than
  `tol` per observation (default: 1e-8).

- `maxiter`:

  Maximum EM iterations (default: 2000).

- `shape_bounds`:

  Bounds for shape optimization in EM (default: `c(0.05, 15)`).

- `verbose`:

  Print iteration progress (default: FALSE).

## Which maximum

With exact lifetimes and two or more components, the likelihood has no
upper limit. It grows without bound as the shape of one component grows
while its scale stays at an observed lifetime: the smallest one in a
parallel system. So the estimate is the highest local maximum that the
searches reach, and `converged = TRUE` says only that it is a local
maximum. A single start often stops at a lower one. In simulations with
50 to 100 lifetimes, the default of five starts found the highest known
local maximum in about 9 of 10 samples with two components, and in 7 of
10 with three. Use more starts for three or more components.

A local maximum with a very large shape, say 100, describes a few nearly
equal lifetimes and not a component. It can be higher than a sensible
one. If you get such a shape, fit again with other starting values, or
use `method = "em"`, which keeps the shapes within `shape_bounds`.

## Examples

``` r
# \donttest{
model <- kofn(k = 2, m = 2, component = dfr_weibull())
set.seed(42)
df <- rdata(model)(c(1.5, 2.0, 2.0, 3.0), n = 50)
result <- fit(model)(df)
coef(result)
#> [1] 3.985932 1.683367 1.755282 3.478114
# }
```
