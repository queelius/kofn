# Compute default initial values for exponential rates

Matches the mean system lifetime of `m` equal components, see
`equal_rate()`. Returns a spread of initial values to break permutation
symmetry.

## Usage

``` r
default_init_exp(df, k, m, lifetime, omega, lifetime_upper)
```

## Arguments

- df:

  Data frame with lifetime observations.

- k:

  Number of component failures that make the system fail.

- m:

  Number of components.

- lifetime:

  Column name for lifetime.

- omega:

  Column name for observation type.

- lifetime_upper:

  Column name for interval upper bound.

## Value

Numeric vector of length `m` with initial rate estimates.
