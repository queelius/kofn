# Test if an object is a kofn model

Test if an object is a kofn model

## Usage

``` r
is_kofn(x)
```

## Arguments

- x:

  An object to test.

## Value

Logical indicating whether `x` inherits from `"kofn"`.

## Examples

``` r
is_kofn(kofn(k = 3, m = 3, component = dfr_exponential()))
#> [1] TRUE
is_kofn(42)
#> [1] FALSE
```
