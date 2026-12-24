# Generate random data from a Weibull k-out-of-n system

Returns a closure that generates system lifetime data with observation
scheme support. Component lifetimes are Weibull-distributed with
parameters specified by `theta` (interleaved shape/scale).

## Usage

``` r
# S3 method for class 'wei_kofn'
rdata(model, ...)
```

## Arguments

- model:

  A `wei_kofn` object.

- ...:

  Additional arguments (currently unused).

## Value

A function `function(theta, n, observe = NULL)` returning a data frame
with columns `t` (system lifetimes) and `omega` (observation type).
Attributes:

- `comp_times`:

  n x m matrix of component lifetimes.

- `par`:

  The parameter vector used for generation.

## Details

The interface matches
[`rdata.exp_kofn`](https://queelius.github.io/kofn/reference/rdata.exp_kofn.md):
the returned closure accepts an `observe` functor for observation
schemes (censoring, periodic inspection, etc.). The output includes an
`omega` column.

## Examples

``` r
model <- kofn(k = 2, m = 2, component = dfr_weibull())
gen <- rdata(model)
set.seed(42)
df <- gen(theta = c(1.5, 2.0, 2.0, 3.0), n = 50)
head(df)
#>          t omega
#> 1 3.144038 exact
#> 2 3.087460 exact
#> 3 2.877631 exact
#> 4 1.477216 exact
#> 5 5.404851 exact
#> 6 1.613569 exact

# With right-censoring
df_cens <- gen(c(1.5, 2.0, 2.0, 3.0), 50,
               observe = observe_right_censor(tau = 3))
table(df_cens$omega)
#> 
#> exact right 
#>    25    25 
```
