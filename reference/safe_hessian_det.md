# Determinant of the information matrix, or NA

Computes the Hessian of `neg_ll` numerically, checks finite-ness and
positive definiteness, and returns its determinant or `NA`.

## Usage

``` r
safe_hessian_det(neg_ll, par)
```

## Arguments

- neg_ll:

  Negative log-likelihood function.

- par:

  Parameter vector.

## Value

Scalar determinant, or `NA_real_`.
