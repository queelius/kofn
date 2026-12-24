# Compare Fisher information across observation schemes

For a parallel system with the given parameters, computes the Fisher
information under Scheme 0 (exact system lifetime only), Scheme 1
(periodic inspection), and Scheme 2 (complete component data).

## Usage

``` r
compare_fisher_info(
  shapes = NULL,
  scales = NULL,
  rates = NULL,
  n = 200L,
  delta = 1,
  n_rep = 50L,
  component = dfr_exponential()
)
```

## Arguments

- shapes:

  Numeric vector. Weibull shape parameters (Weibull only, or `NULL` for
  exponential).

- scales:

  Numeric vector. Weibull scale parameters (Weibull only, or `NULL` for
  exponential).

- rates:

  Numeric vector. Exponential rate parameters (exponential only,
  alternative to `shapes`/`scales`).

- n:

  Integer. Sample size per replicate.

- delta:

  Numeric scalar. Inspection interval width for Scheme 1.

- n_rep:

  Integer. Number of Monte Carlo replicates.

- component:

  A `dfr_dist` prototype (e.g.
  [`dfr_exponential()`](https://queelius.github.io/flexhaz/reference/dfr_exponential.html)
  or
  [`dfr_weibull()`](https://queelius.github.io/flexhaz/reference/dfr_weibull.html))
  specifying the component family.

## Value

A list with components:

- `scheme0_det`, `scheme1_det`, `scheme2_det`:

  Numeric vectors of information determinants (length `n_rep`). Schemes
  0 and 2 use expected information, which does not vary between
  replicates.

- `median_det`:

  Named numeric vector of median determinants across schemes.

- `efficiency_01`:

  Ratio of median Scheme 0 to Scheme 1 determinant (\< 1 means Scheme 1
  is more informative).

- `efficiency_02`:

  Ratio of median Scheme 0 to Scheme 2 determinant.

- `efficiency_12`:

  Ratio of median Scheme 1 to Scheme 2 determinant.

- `n_valid`:

  Named integer vector of valid (non-NA) replicate counts per scheme.

## Details

The determinant of the information matrix is used as a scalar summary.
Efficiency ratios indicate relative information content: a ratio less
than 1 means the denominator scheme carries more information.

For Scheme 0, the expected information is computed by numerical
integration. Its determinant is 0 when some components have the same
parameters, because the system lifetime then does not tell a small
change in one of them from the same change in another.

For Scheme 1, the observed information at the true parameter values is
computed from simulated data via
[`numDeriv::hessian`](https://rdrr.io/pkg/numDeriv/man/hessian.html).
The few replicates whose matrix is not positive definite are dropped. If
`n_valid` is well below `n_rep`, the median overstates the information
of Scheme 1.

For Scheme 2 (complete data), the expected information is known in
closed form:

- Exponential: \\I\_{jj} = n / \lambda_j^2\\ (diagonal).

- Weibull: Block-diagonal with per-component 2x2 Fisher information
  matrices using the standard Weibull FIM formulas.

## Examples

``` r
# \donttest{
set.seed(1)
result <- compare_fisher_info(rates = c(1, 2), n = 50, delta = 1.0, n_rep = 5)
result$median_det
#>  scheme0  scheme1  scheme2 
#>  52.8147 476.6838 625.0000 
result$efficiency_01  # Scheme 0 vs Scheme 1
#> [1] 0.1107961
# }
```
