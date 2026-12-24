# Inside kofn: Building on the rlang MLE Stack

## The design in one paragraph

`kofn` is a small package. Most of what a user sees when working with
it, the inference methods, the optimizer composition, the ability to
combine independent fits, the bridge to distribution algebra, is not
defined inside `kofn`. It comes from four sibling packages that sit
underneath `kofn` in a deliberately layered stack. This vignette is a
guided tour of that stack using a `kofn` model as the running example.
The point is to show what `kofn` had to specialize (the domain-specific
content) and what it gets for free by conforming to ecosystem-wide
generics.

The layering is a design choice, not an accident. Building reliability
packages on a uniform substrate means the next package up the chain,
`dagsys` for general coherent systems, or a future `maskedparallel`, can
reuse the same inference machinery without rebuilding it. Specialization
only enters when a new concept genuinely cannot be expressed in the
existing vocabulary.

## The stack

      kofn                 (this package: k-out-of-m censoring MLE)
        |
      likelihood.model     (likelihood calculus as a set of generics)
      compositional.mle    (MLE solvers as first-class composable objects)
        |
      algebraic.mle        (MLE objects with asymptotic inference)
        |
      algebraic.dist       (probability distribution algebra)

Each layer crystallizes a single concept:

| Layer               | Concept                                                                                                                                                                                                                                                    |
|---------------------|------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| `algebraic.dist`    | A probability distribution is a first-class value. `normal(0, 1) + normal(0, 1)` is a `normal(0, 2)`. Distribution arithmetic simplifies when it can and falls back to Monte Carlo when it cannot.                                                         |
| `algebraic.mle`     | An MLE is not a number. It is an object with an asymptotic covariance. `confint`, `vcov`, `AIC`, `bias`, `mse`, `pred`, and `combine` are defined on it.                                                                                                   |
| `likelihood.model`  | A likelihood model is specified by generics (`loglik`, `score`, `hess_loglik`, `fim`, `rdata`, `assumptions`). A package that implements these generics gets Fisherian inference (support functions, relative likelihoods, likelihood intervals) for free. |
| `compositional.mle` | A solver is a function. Functions compose. `lbfgsb() %>>% nelder_mead()` is a sequential chain; `lbfgsb() %|% nelder_mead()` is a parallel race. `with_restarts(lbfgsb(), n = 5)` is a wrapper.                                                            |

The `compositional.mle` package has its own vignette, `mle-ecosystem`,
that walks through the layers from the other direction. Read it if you
want the bottom-up view. This vignette is top-down: start with a `kofn`
model and peel back the layers.

## A running example

We will use a 2-component parallel system. The system fails when both
components have failed ($k = m = 2$); component lifetimes are
independent and exponential with unknown rates. A series system would
not do: its lifetimes depend on the rates only through their sum.

``` r
library(kofn)
library(flexhaz)
set.seed(42)

model <- kofn(k = 2, m = 2, component = dfr_exponential())
gen   <- rdata(model)
df    <- gen(theta = c(0.5, 1.5), n = 200)
head(df, 3)
#>           t omega
#> 1 0.5415826 exact
#> 2 1.3217905 exact
#> 3 0.5669821 exact
```

The object `model` is our entry point into the ecosystem. It is an S3
object inheriting from both `kofn` and `likelihood_model`.

``` r
class(model)
#> [1] "exp_kofn"         "kofn"             "likelihood_model"
```

That second class, `likelihood_model`, is the contract: `kofn` has
promised to implement the likelihood calculus as generics.

## Layer 1: the likelihood calculus (`likelihood.model`)

`likelihood.model` exports four small generics: `loglik`, `score`,
`hess_loglik`, and `fim`. Each one is a *closure factory*: you pass a
model and get back a function that takes data.

``` r
ll <- loglik(model)                  # ll: function(df, par) -> numeric
sc <- score(model)                   # sc: function(df, par) -> gradient
H  <- hess_loglik(model)             # H:  function(df, par) -> Hessian

par0 <- c(0.5, 1.5)
ll(df, par0)
#> [1] -367.7475
sc(df, par0)
#> [1] -60.362404  -4.379253
```

The package implements only `loglik.exp_kofn`. `score` and `hess_loglik`
fall back on the numerical derivatives of `likelihood.model`. The
generic dispatch is what makes it possible for any other package, one
that only knows about `likelihood_model` objects, to consume a `kofn`
model without knowing anything about k-out-of-m systems. This is the
payoff of conforming to a published interface.

`likelihood.model` also provides `rdata` (a closure factory for
simulating data from the model) and `assumptions` (a description of what
the model assumes). `kofn` implements both.

``` r
assumptions(model)[1:3]              # first 3 assumptions
#> [1] "independent component lifetimes"             
#> [2] "exponential component lifetime distributions"
#> [3] "2-out-of-2 system structure"
```

## Layer 2: the optimizer (`compositional.mle`)

`fit(model)` returns a closure that optimizes the likelihood. Internally
it delegates to
[`kofn::solve_mle`](https://queelius.github.io/kofn/reference/solve_mle.md),
which runs `compositional.mle`’s BFGS solver over the logarithms of the
parameters, with Nelder-Mead as a fallback. That detail is intentionally
opaque to the caller.

``` r
fit_fn <- fit(model)
res <- fit_fn(df, n_starts = 1L)
round(coef(res), 3)
#> [1] 0.439 1.330
```

What if you want a different optimization strategy? You do not have to
write a new solver. You compose existing ones:

``` r
library(compositional.mle)
#> Loading required package: algebraic.mle

# Build the problem yourself to use compositional.mle directly
prob <- mle_problem(
  loglike    = function(par) ll(df, par),
  constraint = mle_constraint(support = function(par) all(par > 0))
)

# Sequential: grid search as a warm start, then L-BFGS-B for polish
strategy <- grid_search(lower = rep(0.05, 2),
                         upper = rep(2.0, 2), n = 5) %>>%
            lbfgsb(lower = rep(1e-10, 2))
res_chain <- strategy(prob, theta0 = c(0.5, 1))
round(coef(res_chain), 3)
#> [1] 1.330 0.439
```

The `%>>%` operator is **sequential composition**: run the first solver,
pipe its estimate into the second. There is also `%|%` (**parallel
race**), which runs two solvers in parallel and keeps whichever gets a
higher log-likelihood:

``` r
race <- lbfgsb(lower = rep(1e-10, 2)) %|% nelder_mead()
res_race <- race(prob, theta0 = c(0.5, 1))
round(coef(res_race), 3)
#> [1] 0.439 1.330
```

The estimates agree except for their order. Swapping the two components
leaves the likelihood of system lifetimes unchanged, so there are two
equal maxima.

Neither composition operator is defined in `kofn`. They apply to any MLE
problem specified through `mle_problem`. `kofn` simply built its
likelihood to be compatible.

## Layer 3: the MLE object (`algebraic.mle`)

Fit results carry inference operations. All of the following come from
`algebraic.mle` (or methods that `algebraic.mle` registers on its result
classes), not from `kofn`:

``` r
library(algebraic.mle)

round(coef(res), 3)                  # point estimates
#> [1] 0.439 1.330
round(se(res), 3)                    # standard errors
#> [1] 0.034 0.259
round(confint(res), 3)               # 95% confidence intervals
#>         2.5% 97.5%
#> param1 0.372 0.505
#> param2 0.823 1.837
logLik(res)                          # log-likelihood
#> 'log Lik.' -365.4126 (df=2)
AIC(res); BIC(res)                   # information criteria
#> [1] 734.8251
#> [1] 741.4218
nobs(res); nparams(res)              # bookkeeping
#> [1] 200
#> [1] 2
```

Beyond the classics, `algebraic.mle` supplies inference-theoretic
machinery:

``` r
round(observed_fim(res), 1)          # observed Fisher information
#>       [,1] [,2]
#> [1,] 993.3 44.7
#> [2,]  44.7 17.0
```

The payoff for bundling these under one class becomes clear when we
compose estimates. Suppose we run the same experiment twice (independent
replicates) and want to pool them:

``` r
df2  <- gen(theta = c(0.5, 1.5), n = 200)
res1 <- fit_fn(df,  n_starts = 1L)
res2 <- fit_fn(df2, n_starts = 1L)

pooled <- combine(res1, res2)        # inverse-variance weighted
round(coef(pooled), 3)
#> [1] 0.454 1.404
round(se(pooled), 3)
#> [1] 0.024 0.225
nobs(pooled)                         # 400 = 200 + 200
#> [1] 400
```

Pooling needs the components in the same order in both fits. Here the
default starting values put the slower component first both times.

`combine` is not a `kofn` function. It is defined in `algebraic.mle` for
any MLE object whose asymptotic covariance is known. `kofn` gets it
because it uses the ecosystem’s currency.

## Layer 4: the distribution bridge (`algebraic.dist`)

MLE results are asymptotically normal.
[`algebraic.mle::as_dist`](https://queelius.github.io/algebraic.dist/reference/as_dist.html)
converts any MLE into the corresponding multivariate normal
distribution, at which point the full `algebraic.dist` algebra applies:

``` r
d <- as_dist(res)
class(d)
#> [1] "mvn"               "multivariate_dist" "continuous_dist"  
#> [4] "dist"
```

This matters when you want to reason about the sampling distribution of
derived quantities. The mean lifetime of the system is a nonlinear
function of the rates.
[`algebraic.mle::rmap`](https://queelius.github.io/algebraic.dist/reference/rmap.html)
finds its standard error with the delta method, which is the default:

``` r
# Mean of the larger of two exponential lifetimes
g <- function(lam) 1 / lam[1] + 1 / lam[2] - 1 / sum(lam)
res_mean <- rmap(res, g)
round(coef(res_mean), 3)             # point estimate
#> [1] 2.466
round(se(res_mean), 3)               # delta-method SE
#> [1] 0.155
```

`rmap(res, g, method = "mc")` simulates from the normal approximation
instead. Use it when `g` is not differentiable. Its answer changes a
little from call to call.

Neither method is specific to `kofn`. As a check, the mean of the
observed lifetimes estimates the same quantity without a model:

``` r
round(c(mean = mean(df$t), se = sd(df$t) / sqrt(nrow(df))), 3)
#>  mean    se 
#> 2.470 0.175
```

## What had to be specialized

Everything in the previous four sections is generic ecosystem code. So
what did `kofn` actually have to write? Three kinds of thing:

**1. The likelihood itself**, which encodes k-out-of-m censoring:

``` r
# R/exp_kofn.R (simplified)
loglik.exp_kofn <- function(model) {
  function(df, par) {
    # Inclusion-exclusion expansion for k = m (parallel).
    # Delegation to dist.structure for general k.
    # Exact, right-, left- and interval-censored system lifetimes.
    ...
  }
}
```

This is where the domain work lives: the IE expansion for exponential
parallel, the truncated Weibull moments for the EM E-step, and the joint
likelihood of component inspections (Scheme 1). These could not be
inherited because they encode the physics of k-out-of-m censoring.

**2. Data-generating processes**. `rdata.exp_kofn` and `rdata.wei_kofn`
implement the forward simulator (generate component lifetimes, compute
system failure time, record censoring pattern). Trivial in principle,
but the package has to know the model.

**3. Custom observation schemes**. `loglik_scheme1` (periodic
inspection) and `loglik_masked` (partial autopsy) are two extra
observation mechanisms that require their own likelihood construction.
Each of them, once written, plugs back into the same generics above.

Everything else, the solver, the inference, the composition, the
distributional bridge, came from the ecosystem.

## Extending the stack

The same interface is what makes further specialization cheap. A future
`dagsys` package, for arbitrary coherent systems described as DAGs of
components, would do exactly what `kofn` does:

1.  Define a new S3 class (e.g., `dag_system`) inheriting from
    `likelihood_model`.
2.  Implement `loglik.dag_system` and `rdata.dag_system`.
3.  Arrange for `fit.dag_system` to call `solve_mle` (or a custom
    `compositional.mle` strategy).

Step 3 alone brings in `coef`, `vcov`, `confint`, `summary`, `logLik`,
`AIC`, `BIC`, `bias`, `mse`, `combine`, `rmap`, `as_dist`, and all of
distribution algebra. The specialization is only the domain-specific
likelihood, which is where the real work is anyway.

This is the bet the rlang stack is making: keep the generic layer small
and stable, and the specialization layer earns the right to exist by
introducing a genuinely new concept. `kofn` earned it by introducing
k-out-of-m censoring. `maskedcauses` earned it by introducing
series-system masked cause of failure and publishing the `series_md`
protocol (an S3 class specialising `likelihood_model`) that `maskedhaz`
then implements against a different hazard class. The shared
infrastructure is what lets both the protocol package and its
alternative implementations stay small.

## Further reading

- `vignette("mle-ecosystem", package = "compositional.mle")` walks the
  same stack bottom-up with simpler examples.
- [`vignette("getting-started", package = "likelihood.model")`](https://queelius.github.io/likelihood.model/articles/getting-started.html)
  goes deeper on the likelihood calculus generics.
- [`vignette("algebraic-mle-integration", package = "likelihood.model")`](https://queelius.github.io/likelihood.model/articles/algebraic-mle-integration.html)
  covers the `fisher_mle` class and how it inherits from `mle_fit`.
- [`vignette("strategy-design", package = "compositional.mle")`](https://queelius.github.io/compositional.mle/articles/strategy-design.html)
  details the composition operators and why SICP-style closure matters
  for solvers.
