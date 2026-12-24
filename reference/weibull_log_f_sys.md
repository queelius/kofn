# Log system density for Weibull parallel system (internal)

Computes the log of \\f\_{sys}(t) = \sum_j f_j(t) \prod\_{i \neq j}
F_i(t)\\.

## Usage

``` r
weibull_log_f_sys(t, shapes, scales)
```

## Arguments

- t:

  Numeric vector of times.

- shapes:

  Numeric vector. Weibull shape parameters.

- scales:

  Numeric vector. Weibull scale parameters.

## Value

Numeric vector log f_sys(t).
