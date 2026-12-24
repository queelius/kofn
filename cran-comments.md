## Draft for kofn 0.5.0, not submitted

This version corrects wrong likelihoods, standard errors and default fits. See
NEWS.md. It needs dependency versions that must be on CRAN first:

* algebraic.dist (>= 1.1.0)
* algebraic.mle (>= 2.1.0)
* compositional.mle (>= 2.1.0)
* dist.structure (>= 0.6.0)
* flexhaz (>= 0.6.0)
* likelihood.model (>= 1.1.0)

## R CMD check results

0 errors | 0 warnings | 0 notes, with `--no-manual`, `_R_CHECK_CRAN_INCOMING_=false`
and the dependency versions above installed from source.

## About the package

kofn provides maximum likelihood estimation for k-out-of-n system data
in the Fisherian tradition. A k-out-of-n system fails when k of m
components have failed; the system lifetime is the k-th order statistic
of the component lifetimes, which creates structured censoring on
individual components (one observed exactly, k-1 left-censored, m-k
right-censored). The package supports exponential and Weibull components
under three observation schemes (system lifetime only, periodic
inspection, complete monitoring), with an EM algorithm for the Weibull
parallel case.

The package conforms to the 'likelihood.model' generics and returns
fitted objects compatible with 'algebraic.mle'. The data-generating
process and topology infrastructure are delegated to 'dist.structure';
kofn focuses exclusively on inference for the k-out-of-n family.

## Vignette runtime

Each vignette builds in under 30 seconds locally. Longer simulations are gated by
a `run_long` flag (default `FALSE`).

## Test runtime

The fast tests take about a minute. The stress tests (`test-stress.R`,
`test-stress2.R`) use `skip_on_cran()` and take about 8 minutes locally.

## Test environments

* local Linux only so far; win-builder has not been run for this version
