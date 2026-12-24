# Changelog

## kofn 0.5.0

This version corrects results. Refit any model that uses periodic
inspection, censored data with `method = "em"`, two-component series
systems or Weibull components. It needs `dist.structure` 0.6.0,
`compositional.mle` 2.1.0, `likelihood.model` 1.1.0, `algebraic.mle`
2.1.0, `algebraic.dist` 1.1.0 and `flexhaz` 0.6.0, which correct errors
of their own.

### Fitting

- Fits no longer depend on the unit of time.
  [`solve_mle()`](https://queelius.github.io/kofn/reference/solve_mle.md)
  now searches over the logarithms of the parameters. Weibull fits in
  seconds instead of hours could stop early, or end at a different
  maximum.
- `converged` is now `FALSE`, with a warning, when the search ends where
  some parameter no longer matters. A default Weibull fit with one start
  could report `converged = TRUE` with one scale at 1e-10. That
  component then had no effect on the likelihood, and a better maximum
  existed.
- The default starting values of Weibull fits are now the best fit with
  all components equal, with the scales then spread out. Those of
  exponential fits now depend on `k`. They used to suit only parallel
  systems.
- [`fit()`](https://generics.r-lib.org/reference/fit.html) with
  `method = "em"` now reports `converged = TRUE` only at a maximum. It
  used to look only at how fast the log-likelihood was changing. `tol`
  is now the change per observation.
- [`solve_mle()`](https://queelius.github.io/kofn/reference/solve_mle.md)
  now stops when the likelihood is zero at every starting value. It used
  to return a result with a log-likelihood of about -1e308.
- Standard errors, [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`confint()`](https://rdrr.io/r/stats/confint.html) are now correct
  when [`fit()`](https://generics.r-lib.org/reference/fit.html) or
  [`solve_mle()`](https://queelius.github.io/kofn/reference/solve_mle.md)
  uses its Nelder-Mead fallback. The fallback fits on the log scale. The
  estimate was converted back but its covariance was not. This affected
  many ordinary fits, so refit any model whose standard errors matter.
- [`score()`](https://queelius.github.io/likelihood.model/reference/score.html)
  and
  [`hess_loglik()`](https://queelius.github.io/likelihood.model/reference/hess_loglik.html)
  now come from `likelihood.model`, whose numerical derivatives suit the
  size of each parameter. They used a fixed step and returned `NaN` for
  rates near 1e-6.
- The help page of the Weibull
  [`fit()`](https://generics.r-lib.org/reference/fit.html) method now
  says that the likelihood of exact lifetimes has no upper limit when
  there are two or more components. The estimate is the highest local
  maximum found, so use several starts.

### Likelihoods

- The likelihood of a two-component series system (`k = 1`, `m = 2`)
  with exact failure times was wrong, because `dist.structure` up to
  0.5.1 returned a wrong density for it. Estimates were wrong too: in
  one simulated example the fitted rates added up to 4.22 instead of
  2.74. Other values of `k` and `m` were correct.
- [`loglik_scheme1()`](https://queelius.github.io/kofn/reference/loglik_scheme1.md)
  and
  [`fit_scheme1()`](https://queelius.github.io/kofn/reference/fit_scheme1.md)
  now use the exact joint likelihood of the system failure time and the
  inspection intervals, for every `k`. The old version multiplied the
  system density by an interval probability for every component, which
  counted the last failure twice. Estimates were still consistent, but
  standard errors were too small: in one simulation, 95% intervals for
  the slower of two exponential components covered the truth 86% of the
  time. Refit any periodic inspection data.
- [`loglik_scheme1()`](https://queelius.github.io/kofn/reference/loglik_scheme1.md)
  and
  [`fit_scheme1()`](https://queelius.github.io/kofn/reference/fit_scheme1.md)
  now stop, and name the row, when the intervals of a row cannot occur
  with a system failure at `t`. An example is a parallel system with a
  component that was still working after `t`.
- [`fit()`](https://generics.r-lib.org/reference/fit.html) with
  `method = "em"` now stops when a row is censored. It used to treat the
  censoring time as a failure time, which gave wrong estimates with no
  warning. Refit censored data with `method = "mle"`.
- [`loglik_masked()`](https://queelius.github.io/kofn/reference/loglik_masked.md)
  now stops on left- and interval-censored rows. It used to skip them,
  so they had no effect on the result.
  [`rdata_masked()`](https://queelius.github.io/kofn/reference/rdata_masked.md)
  now keeps the upper bound of interval-censored rows.
- [`loglik()`](https://queelius.github.io/likelihood.model/reference/loglik.html)
  and [`fit()`](https://generics.r-lib.org/reference/fit.html) for
  exponential components now stop on an unknown observation type or a
  missing `omega` column. The parallel model used to skip such rows.
  With no `omega` column,
  [`fit()`](https://generics.r-lib.org/reference/fit.html) returned its
  starting values.
- Right-censored rows of parallel systems keep their likelihood when the
  survival probability is below about 1e-16. It used to round to zero,
  which made the log-likelihood `-Inf`.

### Observation schemes and Fisher information

- [`observe_periodic()`](https://queelius.github.io/kofn/reference/observe_periodic.md)
  now ends the last interval at `tau`. When `tau` was not a multiple of
  `delta`, the upper bound could lie past the end of the study. Repeat
  simulations that used such a schedule. A failure exactly at `tau`
  could also get an interval of almost no width when `delta` is a
  decimal such as 0.3.
- [`compare_fisher_info()`](https://queelius.github.io/kofn/reference/compare_fisher_info.md)
  used the wrong inspection likelihood too, so Scheme 1 could appear to
  carry more information than complete data. Recompute any result that
  uses `scheme1_det`, `efficiency_01` or `efficiency_12`.
- [`compare_fisher_info()`](https://queelius.github.io/kofn/reference/compare_fisher_info.md)
  now integrates the expected information of system lifetimes (Scheme
  0). It used to simulate samples and drop those whose information
  matrix was not positive definite, which made Scheme 0 look better than
  it is: 37 times better in the example of the periodic inspection
  vignette. `scheme0_det` is now the same for every replicate.

### Vignettes and stored results

- The numbers in the vignettes and in `inst/precomputed` that depend on
  the inspection likelihood have been recomputed.
  `inst/precomputed/README.md` says where each file comes from and which
  numbers have not been checked. Two files that were wrong for another
  reason are gone.
- The Weibull vignette said that EM recovers shapes up to 24 times
  better than direct maximization. That came from an older solver. Both
  now reach the same maximum.
- The exponential vignette divided the likelihood of left- and
  interval-censored lifetimes by a probability that does not belong
  there. The code was right.
- The ecosystem vignette used a series system, whose lifetimes determine
  only the sum of the rates. It now uses a parallel system.

## kofn 0.4.0

CRAN release: 2026-06-19

### Breaking changes

The [`kofn()`](https://queelius.github.io/kofn/reference/kofn.md)
constructor now takes a `component` argument (a `dfr_dist` prototype
from `flexhaz`) instead of a stringy `family` argument:

``` r
# Before (0.3.x):
kofn(k = 2, m = 3, family = "exponential")
kofn(k = 2, m = 3, family = "weibull")

# After (0.4.0):
kofn(k = 2, m = 3, component = dfr_exponential())
kofn(k = 2, m = 3, component = dfr_weibull())
```

Rationale: object-based component specification composes with the rest
of the ecosystem (`flexhaz`, `serieshaz`, `maskedhaz`) and makes the
supported-family table a property of class dispatch rather than a
parallel lookup in `match.arg`. Adding future supported component
families is now a one-line change.

The same rename applies to
[`compare_fisher_info()`](https://queelius.github.io/kofn/reference/compare_fisher_info.md):

``` r
# Before:
compare_fisher_info(rates = c(1, 2), family = "exponential", ...)

# After:
compare_fisher_info(rates = c(1, 2), component = dfr_exponential(), ...)
```

Internal helpers
[`parse_params()`](https://queelius.github.io/kofn/reference/parse_params.md),
`kofn_dgp()`, and `kofn_components()` take `component` rather than
`family`. These were `@keywords internal` and not part of the public
API, but downstream code that touched them via `:::` will need the same
rename.

### New internal helpers

- `n_par_kofn(m, component)`: expected parameter count for a homogeneous
  kofn system, replacing inline `switch(family, ...)` logic.
- `kofn_subclass(component)`: maps a `dfr_dist` prototype to the
  corresponding kofn subclass (`exp_kofn` or `wei_kofn`).

### Dependencies

- Added `flexhaz` (\>= 0.5.2) to Imports. The `dfr_dist` prototype
  constructors provide family-specific S3 subclasses (`dfr_exponential`,
  `dfr_weibull`) that `kofn_subclass()` dispatches on.

### Bug fixes

- [`compare_fisher_info()`](https://queelius.github.io/kofn/reference/compare_fisher_info.md):
  corrected the Weibull complete-data (Scheme 2) Fisher information
  formula. The shape-shape entry had a spurious leading 1 (about 55
  percent too large) and the shape-scale cross term was divided by
  `alpha * beta` instead of `beta`. Both errors vanish at shape 1 (the
  exponential boundary), which is why exponential results were
  unaffected. The analytic block now lives in an internal helper
  verified against numerically integrated expected information in the
  test suite. Scheme 0/1 results (numerical Hessians) were never
  affected; for Weibull components, Scheme 2 determinants and the
  efficiency ratios involving Scheme 2 change.
- Interval-censored rows in a data frame lacking the upper-bound column
  (`t_upper` by default) now fail with an informative error in all
  likelihood paths. Previously the exponential parallel fast path
  crashed with “missing value where TRUE/FALSE needed” and the general-k
  path silently returned `-Inf`.

## kofn 0.3.1

### Documentation

- Vignettes restructured around the post-refactor package scope. Deleted
  outdated vignettes (`censoring-framework`, `kofn-systems`,
  `general-kofn`, `symmetry-breaking`) that documented removed topology
  / general-system APIs; added:
  - `getting-started`: quick tour of the kofn model, fit, and
    observation schemes.
  - `dist-structure-integration`: how kofn delegates DGP and topology to
    dist.structure, convention conversion, migration notes for v0.2.0
    users.
- Added `_pkgdown.yml` configuring navbar, article menus, and a
  reference index grouped by theme.
- Retained and verified: `exponential-parallel`, `observation-schemes`,
  `weibull-em`, `periodic-inspection`, `ecosystem`.

## kofn 0.3.0

### Major refactor: dist.structure adoption

kofn now delegates the data-generating process (DGP), topology, and
system-level distribution generics to `dist.structure`. The package
focuses exclusively on inference for k-out-of-n systems: log-likelihood,
score, Hessian, fit, observation schemes (right/left/interval/periodic),
masked cause-of-failure, periodic-inspection (Scheme 1), and Fisher
information comparison.

#### Removed

- `coherent_system()`, `parallel_system()`, `series_system()`,
  `kofn_system()`, `bridge_system()`, `consecutive_k_system()`: use the
  corresponding constructors in `dist.structure` (`coherent_dist`,
  `parallel_dist`, `series_dist`, `kofn_dist`, `bridge_dist`,
  `consecutive_k_dist`).
- [`system_signature()`](https://rdrr.io/pkg/dist.structure/man/system_signature.html),
  [`system_lifetime()`](https://rdrr.io/pkg/dist.structure/man/system_lifetime.html),
  [`system_censoring()`](https://rdrr.io/pkg/dist.structure/man/system_censoring.html),
  [`critical_states()`](https://rdrr.io/pkg/dist.structure/man/critical_states.html),
  [`min_paths()`](https://rdrr.io/pkg/dist.structure/man/min_paths.html),
  [`min_cuts()`](https://rdrr.io/pkg/dist.structure/man/min_cuts.html),
  [`phi()`](https://rdrr.io/pkg/dist.structure/man/phi.html),
  `min_cuts_from_paths()`, `minimize_sets()`: use `dist.structure`
  equivalents (registered on every `dist_structure` subclass).
- `loglik_system()`, `fit_system()`, `rdata_system()`: replaced by the
  `loglik`/`fit`/`rdata` S3 methods on `kofn` model objects (for k-of-n)
  plus the dist generics on
  [`dist.structure::exp_kofn`](https://rdrr.io/pkg/dist.structure/man/exp_kofn.html),
  `wei_kofn`, `coherent_dist` (for general topologies).
- `f_sys_general()`, `S_sys_general()`: use `algebraic.dist::density()`
  and
  [`surv()`](https://queelius.github.io/algebraic.dist/reference/surv.html)
  on a `dist.structure` object.
- `make_dists()`, `exp_dist()`, `weibull_dist()` (the lightweight
  `$pdf`/`$cdf`/`$surv` list interface): replaced by
  [`algebraic.dist::exponential()`](https://queelius.github.io/algebraic.dist/reference/exponential.html)
  and `weibull_dist()` plus the algebraic.dist generics.

#### Changed

- [`kofn()`](https://queelius.github.io/kofn/reference/kofn.md)
  constructor no longer accepts a `system = ...` argument. kofn is now
  exclusively for k-of-n estimation. Users with non-k-of-n topologies
  should use
  [`dist.structure::coherent_dist()`](https://rdrr.io/pkg/dist.structure/man/coherent_dist.html)
  directly.
- `loglik.exp_kofn` and `loglik.wei_kofn` general-k path now delegates
  per-observation contributions to
  `dist.structure::exp_kofn(k_dist, par)` and
  `wei_kofn(k_dist, shapes, scales)` via the algebraic.dist `density`,
  `surv`, and `cdf` generics. Parallel-fast-path (k=m) IE expansion is
  preserved as the closed-form path.
- `loglik_scheme1` system density now uses
  `density(dist.structure::exp_kofn(...))` / `wei_kofn(...)` instead of
  the local `f_sys_general` engine.
- `rdata.exp_kofn`, `rdata.wei_kofn`, `rdata_masked`, `rdata_scheme1`
  use a kofn-internal specialized `kofn_censoring(k, times)` helper (the
  k-th order statistic) instead of the general `system_censoring`
  algorithm.
- `assumptions.exp_kofn` and `assumptions.wei_kofn` no longer mention
  “general coherent system” since kofn is k-of-n only.

#### Internal

- New file `R/internal_topology.R` with private helpers
  `kofn_censoring()`, `kofn_dgp()`, `kofn_components()`. Uses the k_dist
  = m - k_kofn + 1 conversion between kofn’s :F convention (k_kofn =
  number of failures triggering system failure) and dist.structure’s :G
  convention (k_dist = number of functioning components required).
- Deleted `R/coherent_system.R` (599 lines), `R/system_density.R` (336
  lines), and `R/dist.R` (118 lines).
- Package shrank from 4312 lines to roughly 2750 lines (~36% reduction)
  in the R/ directory.

#### Added

- `Imports: dist.structure, algebraic.dist`.
- `ncomponents` re-exported from dist.structure (was a local generic).

## kofn 0.2.0

- Generalized masking:
  [`loglik_masked()`](https://queelius.github.io/kofn/reference/loglik_masked.md)
  and
  [`rdata_masked()`](https://queelius.github.io/kofn/reference/rdata_masked.md)
  extend masked cause-of-failure from series (k=1) to arbitrary
  k-out-of-m systems.

- Periodic inspection (Scheme 1):
  [`loglik_scheme1()`](https://queelius.github.io/kofn/reference/loglik_scheme1.md)
  and
  [`fit_scheme1()`](https://queelius.github.io/kofn/reference/fit_scheme1.md)
  support general k via the critical-state density engine.

- Performance: eagerly precomputed critical/functioning states in
  `coherent_system()` and vectorized `f_sys_general()` give ~70x speedup
  for Scheme 1 likelihood evaluation.

- Migrated optimization to the `compositional.mle` package. The internal
  helper `multistart_mle()` was removed and replaced by a private
  [`solve_mle()`](https://queelius.github.io/kofn/reference/solve_mle.md)
  wrapper around
  [`compositional.mle::lbfgsb()`](https://queelius.github.io/compositional.mle/reference/lbfgsb.html)
  with a Nelder-Mead fallback in log-parameterization.

- New vignettes: symmetry-breaking comparison, periodic inspection,
  observation schemes, general k-out-of-m.

## kofn 0.1.0

- Initial release with exponential and Weibull parallel system MLE.
- EM algorithm for Weibull parallel systems.
- Coherent system infrastructure via minimal path/cut sets.
- Fisher information comparison across observation schemes.
