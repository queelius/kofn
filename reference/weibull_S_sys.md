# System survival function for Weibull parallel system (internal)

Computes S_sys(t) = 1 - prod_j F_j(t) for a parallel system.

## Usage

``` r
weibull_S_sys(t, shapes, scales)
```

## Arguments

- t:

  Numeric vector of times.

- shapes:

  Numeric vector. Weibull shape parameters.

- scales:

  Numeric vector. Weibull scale parameters.

## Value

Numeric vector S_sys(t).
