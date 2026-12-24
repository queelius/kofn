# Log component weights for Weibull parallel system (internal)

Computes the log of \\w_j(t) = f_j(t) \prod\_{i \neq j} F_i(t)\\, the
contribution of component j to the parallel system density at time t. On
the log scale it does not round to zero far in the tails.

## Usage

``` r
weibull_log_w(t, shapes, scales)
```

## Arguments

- t:

  Numeric vector of times.

- shapes:

  Numeric vector. Weibull shape parameters (length m).

- scales:

  Numeric vector. Weibull scale parameters (length m).

## Value

Matrix with one row per time and one column per component.
