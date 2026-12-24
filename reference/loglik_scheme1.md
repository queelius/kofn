# Log-likelihood for Scheme 1 (periodic inspection)

Returns a closure that computes the log-likelihood under Scheme 1
observation: the joint likelihood of the exact system failure time and
the inspection interval of every component.

## Usage

``` r
loglik_scheme1(model, ...)
```

## Arguments

- model:

  A `kofn` model object (exponential or Weibull).

- ...:

  Additional arguments (currently unused).

## Value

A function `function(df, par)` returning a scalar log-likelihood.

## Details

Let \\\[a\_{ij}^-, a\_{ij}^+)\\ be the inspection interval containing
component j's failure time in observation i. For a parallel system
(`k = m`), one component fails at \\t_i\\ and the others fail before it:
\$\$L_i(\theta) = \sum\_{j:\\ a\_{ij}^- \le t_i \le a\_{ij}^+} f_j(t_i)
\prod\_{l \ne j} \[F_l(\min(a\_{il}^+, t_i)) - F_l(a\_{il}^-)\]\$\$

For general `k`, exactly `k - 1` components fail before \\t_i\\ and
`m - k` after it. The likelihood adds up every assignment of the
components that the intervals allow. If inspection stops when the system
fails, give a component that was working at its last inspection the
interval from that inspection to `Inf`.

Rows whose intervals are inconsistent with a system failure at \\t_i\\
are an error.

## Examples

``` r
model <- kofn(k = 2, m = 2, component = dfr_exponential())
ll <- loglik_scheme1(model)
set.seed(1)
df <- rdata_scheme1(model)(c(1, 2), n = 30, delta = 1.0)
ll(df, c(1, 2))
#> [1] -40.00506
```
