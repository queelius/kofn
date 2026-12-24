# Generate Scheme 1 (periodic inspection) data

Returns a closure that generates k-out-of-n system data under periodic
inspection. Each observation yields the exact system failure time and
interval-censored component failure times.

## Usage

``` r
rdata_scheme1(model, ...)
```

## Arguments

- model:

  A `kofn` model object (exponential or Weibull).

- ...:

  Additional arguments (currently unused).

## Value

A function `function(theta, n, delta)` returning a data frame with
columns:

- `t`:

  System failure time (exact).

- `comp_lower_j`:

  Lower bound of inspection interval for component j.

- `comp_upper_j`:

  Upper bound of inspection interval for component j.

The data frame has attributes `comp_times` (true component times),
`delta` (inspection interval), and `par` (true parameters).

## Details

When `k < m`, some components are still working when the system fails.
The simulated inspections continue after system failure, so these
components get a finite interval too.

## Examples

``` r
model <- kofn(k = 2, m = 2, component = dfr_exponential())
gen <- rdata_scheme1(model)
set.seed(1)
df <- gen(theta = c(1, 2), n = 20, delta = 1.0)
head(df)
#>           t comp_lower_1 comp_upper_1 comp_lower_2 comp_upper_2
#> 1 1.3261078            1            2            0            1
#> 2 0.9885284            0            1            0            1
#> 3 0.5571255            0            1            0            1
#> 4 1.0375053            0            1            1            2
#> 5 1.6010634            1            2            0            1
#> 6 0.4758112            0            1            0            1
```
