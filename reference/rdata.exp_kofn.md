# Random data generation for exponential k-out-of-n model

Returns a closure that generates random system-level data from the
exponential k-out-of-n data-generating process.

## Usage

``` r
# S3 method for class 'exp_kofn'
rdata(model, ...)
```

## Arguments

- model:

  An `exp_kofn` object created by
  [`kofn()`](https://queelius.github.io/kofn/reference/kofn.md).

- ...:

  Additional arguments (ignored).

## Value

A function `function(theta, n, observe = NULL)` returning a data frame
with columns `t` (system lifetime) and `omega` (observation type).
Latent component lifetimes, true critical component, and the true
parameters are stored as attributes.

## Details

Workflow:

1.  Generate i.i.d. exponential component lifetimes.

2.  Compute system lifetime as the k-th order statistic.

3.  Apply the observation functor (exact observation by default).

## Examples

``` r
model <- kofn(k = 3, m = 3, component = dfr_exponential())
gen <- rdata(model)
set.seed(1)
df <- gen(theta = c(1, 2, 3), n = 20)
head(df)
#>           t omega
#> 1 1.1822576 exact
#> 2 1.1816428 exact
#> 3 0.4307539 exact
#> 4 0.4177018 exact
#> 5 0.4360686 exact
#> 6 2.8949685 exact

# With right-censoring
df2 <- gen(c(1, 2, 3), n = 20, observe = observe_right_censor(tau = 2))
table(df2$omega)
#> 
#> exact right 
#>    15     5 
```
