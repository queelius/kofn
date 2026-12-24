# ===========================================================================
# kofn tests after dist.structure adoption (v0.3.0+).
#
# Topology and DGP infrastructure (parallel_system, series_system,
# kofn_system, bridge_system, coherent_system, system_signature,
# system_censoring, system_lifetime, make_dists, f_sys_general,
# S_sys_general, loglik_system, fit_system, rdata_system, exp_dist,
# weibull_dist) lives in dist.structure now and is tested there. kofn
# tests focus on the inference machinery: loglik, score, fit, rdata,
# observation functors, and Scheme 1 / masked / Fisher-info routines.
# ===========================================================================


test_that("kofn model constructor works", {
  model <- kofn(k = 3, m = 3, component = dfr_exponential())
  expect_s3_class(model, "exp_kofn")
  expect_s3_class(model, "kofn")
  expect_equal(ncomponents(model), 3L)
  expect_true(is_kofn(model))

  model_wei <- kofn(k = 2, m = 2, component = dfr_weibull(), method = "em")
  expect_s3_class(model_wei, "wei_kofn")
})


test_that("IE expansion produces correct number of terms", {
  ie <- ie_expand(c(0.5, 0.3))
  expect_equal(length(ie$sign), 4)  # 2^2

  ie3 <- ie_expand(c(0.5, 0.3, 0.2))
  expect_equal(length(ie3$sign), 8)  # 2^3
})


test_that("exponential parallel data generation works", {
  model <- kofn(k = 3, m = 3)
  gen <- rdata(model)
  set.seed(42)
  df <- gen(theta = c(0.5, 0.3, 0.2), n = 50)

  expect_equal(nrow(df), 50)
  expect_true("t" %in% names(df))
  expect_true("omega" %in% names(df))
  expect_true(all(df$omega == "exact"))
  expect_true(all(df$t > 0))
})


test_that("exponential parallel loglik is finite at true params", {
  model <- kofn(k = 2, m = 2)
  gen <- rdata(model)
  set.seed(42)
  df <- gen(theta = c(0.5, 0.3), n = 100)

  ll <- loglik(model)
  val <- ll(df, par = c(0.5, 0.3))
  expect_true(is.finite(val))
  expect_true(val < 0)
})


test_that("exponential parallel MLE converges", {
  model <- kofn(k = 2, m = 2)
  gen <- rdata(model)
  set.seed(42)
  df <- gen(theta = c(0.5, 0.3), n = 200)

  fitter <- fit(model)
  result <- fitter(df, n_starts = 3)
  expect_true(result$converged)
  expect_true(all(is.finite(coef(result))))
  expect_true(all(coef(result) > 0))
})


test_that("Weibull EM converges for parallel system", {
  model <- kofn(k = 2, m = 2, component = dfr_weibull(), method = "em")
  gen <- rdata(model)
  set.seed(42)
  df <- gen(theta = c(1.5, 2.0, 2.0, 3.0), n = 200)

  fitter <- fit(model)
  result <- fitter(df, n_starts = 2)
  expect_true(result$converged)
  expect_true(all(result$shapes > 0))
  expect_true(all(result$scales > 0))
})


test_that("observation functors produce correct types", {
  obs0 <- observe_right_censor(tau = 5)
  expect_equal(obs0(3)$omega, "exact")
  expect_equal(obs0(7)$omega, "right")

  obs1 <- observe_periodic(delta = 1.0)
  expect_equal(obs1(2.7)$omega, "interval")
  expect_equal(obs1(2.7)$t, 2.0)
  expect_equal(obs1(2.7)$t_upper, 3.0)
})


test_that("Scheme 1 data generation works", {
  model <- kofn(k = 2, m = 2, component = dfr_weibull())
  s1gen <- rdata_scheme1(model)
  set.seed(42)
  df <- s1gen(theta = c(1.5, 2.0, 2.0, 3.0), n = 50, delta = 0.5)

  expect_equal(nrow(df), 50)
  expect_true("comp_lower_1" %in% names(df))
  expect_true("comp_upper_1" %in% names(df))
  expect_true(all(df$t > 0))
})


test_that("general k-out-of-n loglik works", {
  model <- kofn(k = 2, m = 4)
  gen <- rdata(model)
  set.seed(42)
  df <- gen(theta = c(0.5, 0.3, 0.2, 0.4), n = 50)

  ll <- loglik(model)
  val <- ll(df, c(0.5, 0.3, 0.2, 0.4))
  expect_true(is.finite(val))
})


# ===========================================================================
# Input validation
# ===========================================================================

test_that("kofn constructor rejects invalid k/m", {
  expect_error(kofn(k = 0, m = 3))
  expect_error(kofn(k = 4, m = 3))
  expect_error(kofn(k = 1, m = 0))
  expect_error(kofn(k = 1, m = -1))
})


# ===========================================================================
# IE expansion numerical correctness
# ===========================================================================

test_that("IE expansion is numerically correct", {
  lam <- c(0.5, 0.3, 0.2)
  ie <- ie_expand(lam)

  # Evaluate at several time points and compare with direct product
  for (t in c(0.1, 0.5, 1.0, 2.0, 5.0)) {
    ie_val <- sum(ie$sign * exp(-ie$rate_sum * t))
    direct_val <- prod(1 - exp(-lam * t))
    expect_equal(ie_val, direct_val, tolerance = 1e-10)
  }
})


test_that("IE-based density matches dist.structure exp_kofn density", {
  rates <- c(0.5, 0.3, 0.2)
  # kofn parallel = (k_kofn = m): all components must fail. In
  # dist.structure :G convention this is k_dist = m - k_kofn + 1 = 1
  # (system functions if at least 1 component functions).
  sys <- dist.structure::exp_kofn(k = 1L, rates = rates)
  f_dist <- density(sys)

  for (t in c(0.5, 1.0, 2.0)) {
    # IE-based: sum of w_j (kofn parallel fast path)
    ie_density <- sum(vapply(
      seq_along(rates),
      function(j) w_j_exact(t, rates, j),
      numeric(1)
    ))
    expect_equal(ie_density, f_dist(t), tolerance = 1e-10)
  }
})


# ===========================================================================
# Score / gradient check
# ===========================================================================

test_that("exponential score matches numerical gradient of loglik", {
  model <- kofn(k = 2, m = 2)
  gen <- rdata(model)
  set.seed(42)
  df <- gen(theta = c(0.5, 0.3), n = 100)

  ll <- loglik(model)
  sc <- score(model)
  par <- c(0.5, 0.3)

  score_val <- sc(df, par)
  num_grad <- numDeriv::grad(function(p) ll(df, p), par)
  expect_equal(score_val, num_grad, tolerance = 1e-6)
})


# ===========================================================================
# Right-censored exponential observations
# ===========================================================================

test_that("exponential loglik handles right-censored observations", {
  model <- kofn(k = 2, m = 2)
  gen <- rdata(model)
  set.seed(42)
  df <- gen(theta = c(0.5, 0.3), n = 100,
            observe = observe_right_censor(tau = 3.0))

  expect_true(any(df$omega == "right"))
  expect_true(any(df$omega == "exact"))

  ll <- loglik(model)
  val <- ll(df, c(0.5, 0.3))
  expect_true(is.finite(val))

  # The log-likelihood at true params should be approximately maximized.
  val_wrong <- ll(df, c(2.0, 2.0))
  expect_true(val > val_wrong)

  # Far in the tail the slowest component decides: 1 - F rounds to zero here
  tail <- data.frame(t = 60, omega = "right")
  expect_equal(ll(tail, c(1, 2)), -60)
  wei <- kofn(k = 2, m = 2, component = dfr_weibull())
  expect_equal(loglik(wei)(tail, c(1, 1, 1, 0.5)), -60)
})


test_that("rows a likelihood cannot use are an error, not skipped", {
  rates <- c(0.5, 0.3, 0.2)
  parallel <- kofn(k = 3, m = 3)
  series <- kofn(k = 1, m = 3)
  row <- function(omega) {
    data.frame(t = 1, t_upper = 2, omega = omega, c1 = TRUE, c2 = TRUE, c3 = FALSE)
  }

  expect_error(loglik(parallel)(row("Right"), rates))
  expect_error(loglik(parallel)(data.frame(t = 1), rates))
  expect_error(loglik_masked(series)(row("left"), rates))
  expect_error(loglik_masked(series)(row("interval"), rates))

  # The EM algorithm used to treat a censoring time as a failure time
  em <- kofn(k = 2, m = 2, component = dfr_weibull(), method = "em")
  set.seed(1)
  df <- rdata(em)(c(1.5, 2.0, 2.0, 3.0), n = 20,
                  observe = observe_right_censor(tau = 2.5))
  expect_error(fit(em)(df, n_starts = 1L))
})


test_that("masked interval data keeps both ends of the interval", {
  set.seed(1)
  df <- rdata_masked(kofn(k = 2, m = 3))(c(0.5, 0.3, 0.2), n = 5,
                                         observe = observe_periodic(delta = 2))
  expect_equal(df$t_upper, df$t + 2)
})


# ===========================================================================
# Weibull right-censored handling
# ===========================================================================

test_that("Weibull parallel loglik handles right-censored data", {
  model <- kofn(k = 2, m = 2, component = dfr_weibull())

  df <- data.frame(
    t = c(1.0, 2.0, 3.0, 4.0, 5.0),
    omega = c("exact", "exact", "right", "exact", "right"),
    stringsAsFactors = FALSE
  )

  ll <- loglik(model)
  par <- c(1.5, 2.0, 2.0, 3.0)  # shape1, scale1, shape2, scale2

  val <- ll(df, par)
  expect_true(is.finite(val))

  # Right-censored gives a different loglik than treating the same
  # observations as exact.
  df_all_exact <- df
  df_all_exact$omega <- "exact"
  val_exact <- ll(df_all_exact, par)
  expect_true(val != val_exact)
})


# ===========================================================================
# Edge cases
# ===========================================================================

test_that("single-component system works", {
  model <- kofn(k = 1, m = 1)
  gen <- rdata(model)
  set.seed(42)
  df <- gen(theta = 0.5, n = 100)

  ll <- loglik(model)
  val <- ll(df, 0.5)
  expect_true(is.finite(val))

  fitter <- fit(model)
  result <- fitter(df, n_starts = 2)
  expect_true(result$converged)
  expect_equal(length(coef(result)), 1)
})


test_that("series systems (k = 1) have the closed-form likelihood", {
  # A series of exponentials is exponential with the summed rate, and a series
  # of Weibulls with common shape is Weibull. m = 2 once had a wrong density.
  t_obs <- c(0.2, 0.7, 1.1)
  df <- data.frame(t = t_obs, omega = "exact")
  for (m in 2:3) {
    rates <- c(0.5, 0.3, 0.2)[seq_len(m)]
    expect_equal(loglik(kofn(k = 1, m = m))(df, rates),
                 sum(dexp(t_obs, sum(rates), log = TRUE)))

    scales <- c(1, 2, 3)[seq_len(m)]
    weibull <- kofn(k = 1, m = m, component = flexhaz::dfr_weibull())
    expect_equal(loglik(weibull)(df, as.vector(rbind(2, scales))),
                 sum(dweibull(t_obs, 2, sum(scales^-2)^(-1 / 2), log = TRUE)))
  }
})


# ===========================================================================
# Monte Carlo parameter recovery (exponential parallel)
# ===========================================================================

test_that("exponential parallel MLE recovers sum of rates", {
  # Identifiable permutation-symmetric quantity is the sum of rates.
  model <- kofn(k = 2, m = 2)
  true_rates <- c(0.5, 0.3)
  true_sum <- sum(true_rates)

  set.seed(123)
  gen <- rdata(model)
  df <- gen(theta = true_rates, n = 500)

  fitter <- fit(model)
  result <- fitter(df, n_starts = 3)

  expect_true(result$converged)
  est_sum <- sum(coef(result))
  expect_equal(est_sum, true_sum, tolerance = 0.2)
})


# ===========================================================================
# parse_params helper
# ===========================================================================

test_that("parse_params extracts shapes and scales correctly", {
  pp_exp <- kofn:::parse_params(c(0.5, 0.3, 0.2), m = 3, component = dfr_exponential())
  expect_equal(pp_exp$shapes, c(1, 1, 1))
  expect_equal(pp_exp$scales, c(2, 10/3, 5))

  pp_wei <- kofn:::parse_params(c(1.5, 2.0, 2.5, 3.0), m = 2, component = dfr_weibull())
  expect_equal(pp_wei$shapes, c(1.5, 2.5))
  expect_equal(pp_wei$scales, c(2.0, 3.0))
})


# ===========================================================================
# Weibull direct MLE
# ===========================================================================

test_that("Weibull direct MLE converges for parallel system", {
  model <- kofn(k = 2, m = 2, component = dfr_weibull(), method = "mle")
  gen <- rdata(model)
  set.seed(42)
  df <- gen(theta = c(1.5, 2.0, 2.0, 3.0), n = 200)

  fitter <- fit(model)
  result <- fitter(df, n_starts = 3)
  expect_true(result$converged)
  expect_true(all(is.finite(coef(result))))
  expect_true(all(coef(result) > 0))
})


# ===========================================================================
# Scheme 1 smoke tests
# ===========================================================================

test_that("Scheme 1 loglik is finite at true params (exponential)", {
  model <- kofn(k = 2, m = 2)
  s1gen <- rdata_scheme1(model)
  set.seed(42)
  df <- s1gen(theta = c(0.5, 0.3), n = 100, delta = 1.0)

  ll <- loglik_scheme1(model)
  val <- ll(df, c(0.5, 0.3))
  expect_true(is.finite(val))
  expect_true(val < 0)
})


test_that("Scheme 1 loglik is finite at true params (Weibull)", {
  model <- kofn(k = 2, m = 2, component = dfr_weibull())
  s1gen <- rdata_scheme1(model)
  set.seed(42)
  df <- s1gen(theta = c(1.5, 2.0, 2.0, 3.0), n = 100, delta = 0.5)

  ll <- loglik_scheme1(model)
  val <- ll(df, c(1.5, 2.0, 2.0, 3.0))
  expect_true(is.finite(val))
  expect_true(val < 0)
})


test_that("Scheme 1 likelihood adds up to the system density", {
  # Summed over every set of intervals that allows a system failure at t, the
  # joint likelihood must be the density of the system lifetime alone.
  total <- function(model, par, t, delta = 0.5, cells = 5L) {
    lower <- seq(0, by = delta, length.out = cells)
    upper <- c(lower[-1], Inf)
    m <- ncomponents(model)
    ll <- loglik_scheme1(model)
    outcomes <- as.matrix(expand.grid(rep(list(seq_len(cells)), m)))
    possible <- rowSums(outcomes < findInterval(t, lower)) < model$k &
      rowSums(outcomes > findInterval(t, lower)) <= m - model$k
    lik <- apply(outcomes[possible, ], 1, function(cell) {
      df <- data.frame(t = t)
      df[paste0("comp_lower_", seq_len(m))] <- as.list(lower[cell])
      df[paste0("comp_upper_", seq_len(m))] <- as.list(upper[cell])
      exp(ll(df, par))
    })
    sum(lik)
  }
  density_at <- function(model, par, t) {
    exp(loglik(model)(data.frame(t = t, omega = "exact"), par))
  }

  cases <- list(
    list(model = kofn(k = 2, m = 2, component = dfr_weibull()),
         par = c(1.5, 1.0, 2.2, 1.4)),
    list(model = kofn(k = 2, m = 3), par = c(1.0, 2.0, 0.7)),
    list(model = kofn(k = 1, m = 3), par = c(1.0, 2.0, 0.7))
  )
  for (case in cases) {
    expect_equal(total(case$model, case$par, t = 0.8),
                 density_at(case$model, case$par, t = 0.8))
  }
})


test_that("Scheme 1 accepts system times recorded on the inspection grid", {
  # floor(1.7 / 0.1) * 0.1 is slightly above 1.7
  df <- data.frame(t = 1.7,
                   comp_lower_1 = floor(1.7 / 0.1) * 0.1, comp_upper_1 = 1.8,
                   comp_lower_2 = 0.5, comp_upper_2 = 0.6)
  ll <- loglik_scheme1(kofn(k = 2, m = 2))
  expect_equal(ll(df, c(1, 2)), log(dexp(1.7) * (pexp(0.6, 2) - pexp(0.5, 2))))
})


test_that("fit_scheme1 converges for exponential parallel", {
  model <- kofn(k = 2, m = 2)
  s1gen <- rdata_scheme1(model)
  set.seed(42)
  df <- s1gen(theta = c(0.5, 0.3), n = 200, delta = 1.0)

  fitter <- fit_scheme1(model)
  result <- fitter(df, n_starts = 3)
  expect_true(result$converged)
  expect_true(all(is.finite(coef(result))))
  expect_true(all(coef(result) > 0))
})


# ===========================================================================
# Observation scheme aliases
# ===========================================================================

test_that("observe_right_censor works", {
  obs <- observe_right_censor(tau = 10)
  expect_equal(obs(5)$omega, "exact")
  expect_equal(obs(5)$t, 5)
  expect_equal(obs(15)$omega, "right")
  expect_equal(obs(15)$t, 10)
})


test_that("observe_left_censor works", {
  obs <- observe_left_censor(tau = 10)
  expect_equal(obs(5)$omega, "left")
  expect_equal(obs(5)$t, 10)
  expect_equal(obs(15)$omega, "exact")
  expect_equal(obs(15)$t, 15)
  expect_equal(obs(10)$omega, "exact")
})


test_that("observe_interval_censor works", {
  obs <- observe_interval_censor(a = 5, b = 10)
  expect_equal(obs(7)$omega, "interval")
  expect_equal(obs(7)$t, 5)
  expect_equal(obs(7)$t_upper, 10)
  expect_equal(obs(3)$omega, "exact")
  expect_equal(obs(3)$t, 3)
  expect_equal(obs(12)$omega, "exact")
  expect_equal(obs(12)$t, 12)
  expect_equal(obs(5)$omega, "interval")
  expect_equal(obs(10)$omega, "exact")
})


test_that("observe_periodic works", {
  obs <- observe_periodic(delta = 2.0, tau = 20)
  expect_equal(obs(5)$omega, "interval")
  expect_equal(obs(5)$t, 4.0)
  expect_equal(obs(5)$t_upper, 6.0)
  expect_equal(obs(25)$omega, "right")

  # The study end closes the last interval, on or off the inspection grid
  off_grid <- observe_periodic(delta = 10, tau = 25)(22)
  expect_equal(c(off_grid$t, off_grid$t_upper), c(20, 25))
  at_end <- observe_periodic(delta = 10, tau = 100)(100)
  expect_equal(c(at_end$t, at_end$t_upper), c(90, 100))
  # 3 * 0.3 is slightly less than 0.9
  decimal <- observe_periodic(delta = 0.3, tau = 0.9)(0.9)
  expect_equal(c(decimal$t, decimal$t_upper), c(0.6, 0.9))
})


test_that("observe_mixture selects from schemes", {
  set.seed(42)
  obs <- observe_mixture(
    observe_right_censor(tau = 100),
    observe_periodic(delta = 1.0, tau = 100),
    weights = c(0.5, 0.5)
  )
  result <- obs(5.0)
  expect_true(result$omega %in% c("exact", "interval"))
})


# ===========================================================================
# Fisher information comparison smoke tests
# ===========================================================================

test_that("compare_fisher_info runs and returns expected structure (exp)", {
  set.seed(42)
  res <- compare_fisher_info(
    rates = c(0.5, 0.3), n = 50L, delta = 1.0, n_rep = 3L,
    component = dfr_exponential()
  )

  expect_true(is.list(res))
  expect_equal(length(res$scheme0_det), 3)
  expect_equal(length(res$scheme1_det), 3)
  expect_equal(length(res$scheme2_det), 3)
  expect_true(all(names(res$median_det) == c("scheme0", "scheme1", "scheme2")))
  expect_true(all(is.finite(res$scheme2_det)))
  expect_true(all(res$scheme2_det > 0))
})


test_that("very frequent inspection carries the information of complete data", {
  # For exponential components the complete-data information is not random, so
  # the ratio must approach 1 from any simulated sample.
  set.seed(42)
  res <- compare_fisher_info(rates = c(1, 2), n = 50L, delta = 0.001, n_rep = 1L)
  expect_equal(res$efficiency_12, 1, tolerance = 1e-3)
})


test_that("compare_fisher_info runs for Weibull family", {
  set.seed(42)
  res <- compare_fisher_info(
    shapes = c(1.5, 2.0), scales = c(2.0, 3.0),
    n = 50L, delta = 1.0, n_rep = 3L, component = dfr_weibull()
  )

  expect_true(is.list(res))
  expect_equal(length(res$scheme0_det), 3)

  # Determinants of the expected information, by integrating the products of the
  # scores with stats::integrate(). Averaging only the samples with a positive
  # definite observed information gave a ratio 40 times larger.
  expect_equal(res$efficiency_02, 9.407e-6, tolerance = 1e-3)
})


test_that("weibull_fim_unit matches numerically integrated expected information", {
  # Regression test for the Weibull complete-data FIM formula. The
  # pre-0.4.0 code had a spurious leading 1 in I[1,1] and divided the
  # cross term by alpha*beta instead of beta. Both errors vanish at
  # shape alpha = 1 (the exponential boundary), so this test uses a
  # shape well away from 1.
  alpha <- 2.3
  beta <- 1.7

  # Expected information: I(theta) = E[-d2/dtheta2 log f(T; theta)],
  # computed by numerical integration of the numerical Hessian of the
  # log-density against the density.
  neg_hess_entry <- function(t, a, b) {
    H <- numDeriv::hessian(
      function(p) stats::dweibull(t, shape = p[1], scale = p[2], log = TRUE),
      c(alpha, beta)
    )
    -H[a, b]
  }
  I_num <- matrix(0, 2, 2)
  for (a in 1:2) {
    for (b in a:2) {
      val <- stats::integrate(
        function(ts) {
          vapply(ts, function(t) {
            neg_hess_entry(t, a, b) *
              stats::dweibull(t, shape = alpha, scale = beta)
          }, numeric(1))
        },
        lower = 0, upper = Inf, rel.tol = 1e-8
      )$value
      I_num[a, b] <- val
      I_num[b, a] <- val
    }
  }

  I_analytic <- kofn:::weibull_fim_unit(alpha, beta)
  expect_equal(I_analytic, I_num, tolerance = 1e-5)

  # Spot-check the closed-form entries directly.
  gamma_euler <- -digamma(1)
  expect_equal(I_analytic[1, 1], ((1 - gamma_euler)^2 + pi^2 / 6) / alpha^2)
  expect_equal(I_analytic[1, 2], -(1 - gamma_euler) / beta)
  expect_equal(I_analytic[2, 2], alpha^2 / beta^2)
})


test_that("interval-censored rows without an upper-bound column error informatively", {
  # Regression test: the exponential parallel fast path used to crash
  # with "missing value where TRUE/FALSE needed" when omega == "interval"
  # rows were present but the t_upper column was absent. Both the
  # parallel (k = m) fast path and the general-k dist.structure path
  # must fail with an informative message instead.
  df_bad <- data.frame(t = c(1.0, 2.0), omega = c("exact", "interval"))

  model_par <- kofn(k = 2, m = 2, component = dfr_exponential())
  ll_par <- loglik(model_par)
  expect_error(ll_par(df_bad, c(1, 0.5)), "interval")

  model_gen <- kofn(k = 2, m = 3, component = dfr_exponential())
  ll_gen <- loglik(model_gen)
  expect_error(ll_gen(df_bad, c(1, 0.5, 0.3)), "interval")
})

test_that("solve_mle reports standard errors on the scale of the parameters", {
  x <- qexp(ppoints(100), 0.5)
  rate <- 1 / mean(x)
  # solve_mle searches over log(rate). Its covariance has to be converted back,
  # like its estimate. The infinite value away from the maximum makes it harder.
  neg_ll <- function(r) if (r < 0.4) Inf else -sum(dexp(x, r, log = TRUE))
  fit <- suppressWarnings(solve_mle(neg_ll, par0 = 3, n_par = 1, n_starts = 1L))

  expect_equal(as.numeric(coef(fit)), rate, tolerance = 1e-3)
  expect_equal(as.numeric(sqrt(vcov(fit))), rate / 10, tolerance = 1e-2)
})

test_that("default Weibull fits reach the maximum in any unit of time", {
  model <- kofn(k = 2, m = 2, component = dfr_weibull())
  truth <- c(1.5, 2, 2, 3)
  set.seed(2)
  df <- rdata(model)(truth, n = 50)
  best <- fit(model)(df, par0 = truth, n_starts = 1L)

  for (unit in c(1, 3600, 1e6)) {
    result <- fit(model)(transform(df, t = t * unit), n_starts = 1L)
    expect_true(result$converged)
    expect_equal(as.numeric(logLik(result)) + 50 * log(unit),
                 as.numeric(logLik(best)), tolerance = 1e-4)
    expect_equal(result$scales / unit, best$scales, tolerance = 0.01)
  }
})

test_that("a search that ends where a component no longer matters has not converged", {
  # Component 1 fails almost at once, so its parameters have no effect
  model <- kofn(k = 2, m = 2, component = dfr_weibull())
  set.seed(2)
  df <- rdata(model)(c(1.5, 2, 2, 3), n = 50)
  expect_warning(
    result <- fit(model)(df, par0 = c(1, 1e-10, 2.5, 3.2), n_starts = 1L))
  expect_false(result$converged)
})
