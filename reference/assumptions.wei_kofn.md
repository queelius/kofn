# Assumptions for Weibull k-out-of-n system model

Returns a list of assumptions made by the model.

## Usage

``` r
# S3 method for class 'wei_kofn'
assumptions(model, ...)
```

## Arguments

- model:

  A `wei_kofn` object.

- ...:

  Additional arguments (currently unused).

## Value

A character vector of assumptions.

## Examples

``` r
model <- kofn(k = 2, m = 2, component = dfr_weibull())
assumptions(model)
#> [1] "System is 2-out-of-2 (k=2 component failures for system failure)"
#> [2] "Component count: m = 2"                                          
#> [3] "Component lifetimes are independent"                             
#> [4] "Each component lifetime follows a Weibull distribution"          
#> [5] "Parameter vector: 4 parameters (shape_j, scale_j for j=1,...,2)" 
#> [6] "Observation: system lifetime only (Scheme 0)"                    
#> [7] "Estimation: direct MLE via BFGS with Nelder-Mead fallback"       
```
