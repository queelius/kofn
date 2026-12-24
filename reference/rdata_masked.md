# Generate masked k-out-of-n data

Returns a closure that generates system lifetime data with candidate
failed sets. The true failed set (the k components that failed by T_sys)
is always included in the candidate set. Additional non-failed
components are included independently with probability `p_mask`.

## Usage

``` r
rdata_masked(model, candset = "c", ...)
```

## Arguments

- model:

  A `kofn` model object.

- candset:

  Prefix for candidate set columns (default `"c"`).

- ...:

  Additional arguments (currently unused).

## Value

A function `function(theta, n, p_mask = 0, observe = NULL)` returning a
data frame with columns for system lifetime, observation type, and
Boolean candidate set indicators. Interval-censored rows add the
upper-bound column.

## Examples

``` r
model <- kofn(k = 2, m = 4, component = dfr_exponential())
gen <- rdata_masked(model)
set.seed(42)
df <- gen(theta = c(1, 0.8, 0.6, 0.4), n = 10, p_mask = 0.3)
head(df)
#>            t omega    c1    c2    c3    c4
#> 1 0.16815200 exact  TRUE FALSE  TRUE FALSE
#> 2 0.41217226 exact  TRUE  TRUE  TRUE FALSE
#> 3 0.08444919 exact FALSE  TRUE  TRUE FALSE
#> 4 0.18579042 exact  TRUE FALSE  TRUE FALSE
#> 5 0.96444597 exact  TRUE  TRUE FALSE FALSE
#> 6 0.45705596 exact FALSE  TRUE FALSE  TRUE
```
