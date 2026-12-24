# ===========================================================================
# Weibull k-out-of-n System Model (S3 methods)
# ===========================================================================
#
# Provides S3 methods for the `wei_kofn` class, created by
# kofn(component = dfr_weibull()). Implements the likelihood_model concept from
# the likelihood.model package.
#
# Parameter convention: par is a vector of length 2*m with interleaved
# (shape_1, scale_1, shape_2, scale_2, ..., shape_m, scale_m).
#
# For parallel systems (k=m), an EM algorithm is available as an alternative
# to direct MLE. The EM treats the identity of the last-failing component
# as latent data, using truncated Weibull moments for the E-step and
# profile optimization over shape with closed-form scale for the M-step.
# ===========================================================================


# ---------------------------------------------------------------------------
# Internal: Weibull parallel system density components
# ---------------------------------------------------------------------------

#' Log component weights for Weibull parallel system (internal)
#'
#' Computes the log of \eqn{w_j(t) = f_j(t) \prod_{i \neq j} F_i(t)}{w_j(t) =
#' f_j(t) * prod(i != j) F_i(t)}, the contribution of component j to
#' the parallel system density at time t. On the log scale it does not round
#' to zero far in the tails.
#'
#' @param t Numeric vector of times.
#' @param shapes Numeric vector. Weibull shape parameters (length m).
#' @param scales Numeric vector. Weibull scale parameters (length m).
#' @return Matrix with one row per time and one column per component.
#' @keywords internal
weibull_log_w <- function(t, shapes, scales) {
  per_component <- function(f) {
    matrix(vapply(seq_along(shapes), function(j) f(shapes[j], scales[j]),
                  numeric(length(t))), length(t), length(shapes))
  }
  log_f <- per_component(function(a, b) weibull_log_density(t, a, b))
  log_F <- per_component(function(a, b) stats::pweibull(t, a, b, log.p = TRUE))
  log_w <- log_f
  for (j in seq_along(shapes)) {
    log_w[, j] <- log_f[, j] + rowSums(log_F[, -j, drop = FALSE])
  }
  log_w[t <= 0, ] <- -Inf
  log_w
}


#' System survival function for Weibull parallel system (internal)
#'
#' Computes S_sys(t) = 1 - prod_j F_j(t) for a parallel system.
#'
#' @param t Numeric vector of times.
#' @param shapes Numeric vector. Weibull shape parameters.
#' @param scales Numeric vector. Weibull scale parameters.
#' @return Numeric vector S_sys(t).
#' @keywords internal
weibull_S_sys <- function(t, shapes, scales) {
  log_F_sys <- numeric(length(t))
  for (j in seq_along(shapes)) {
    log_F_sys <- log_F_sys +
      stats::pweibull(t, shape = shapes[j], scale = scales[j], log.p = TRUE)
  }
  -expm1(log_F_sys)
}


#' Log system density for Weibull parallel system (internal)
#'
#' Computes the log of \eqn{f_{sys}(t) = \sum_j f_j(t) \prod_{i \neq j}
#' F_i(t)}{f_sys(t) = sum_j f_j(t) * prod(i != j) F_i(t)}.
#'
#' @param t Numeric vector of times.
#' @param shapes Numeric vector. Weibull shape parameters.
#' @param scales Numeric vector. Weibull scale parameters.
#' @return Numeric vector log f_sys(t).
#' @keywords internal
weibull_log_f_sys <- function(t, shapes, scales) {
  log_w <- weibull_log_w(t, shapes, scales)
  largest <- apply(log_w, 1L, max)
  ifelse(is.finite(largest),
         largest + log(rowSums(exp(log_w - largest))), largest)
}


# ---------------------------------------------------------------------------
# loglik.wei_kofn
# ---------------------------------------------------------------------------

#' Log-likelihood for Weibull k-out-of-n system
#'
#' Returns a closure \code{function(df, par)} that computes the log-likelihood
#' for a Weibull k-out-of-n system given data and parameters.
#'
#' For parallel systems (k = m), uses the direct Weibull system density
#' \eqn{f_{sys}(t) = \sum_j f_j(t) \prod_{i \ne j} F_i(t)}.
#' Supports \code{"exact"} and \code{"right"} observation types.
#' Left and interval censoring are not supported for Weibull (no IE
#' expansion); use the exponential model or Scheme 1 for those cases.
#'
#' For general k, delegates per-observation to
#' \code{dist.structure::wei_kofn(k, shapes, scales)} via the
#' algebraic.dist generics \code{density}, \code{surv}, and \code{cdf}.
#'
#' @param model A \code{wei_kofn} object.
#' @param ... Additional arguments (currently unused).
#' @return A function \code{function(df, par)} returning a scalar log-likelihood.
#'
#' @examples
#' model <- kofn(k = 2, m = 2, component = dfr_weibull())
#' ll <- loglik(model)
#' set.seed(1)
#' df <- rdata(model)(c(1.5, 2.0, 2.0, 3.0), n = 30)
#' ll(df, c(1.5, 2.0, 2.0, 3.0))
#'
#' @export
loglik.wei_kofn <- function(model, ...) {
  m <- model$m
  k <- model$k
  lt <- model$lifetime
  om <- model$omega
  lt_up <- model$lifetime_upper

  if (isTRUE(k == m)) {
    # Parallel system: direct density computation
    function(df, par) {
      if (any(!is.finite(par)) || any(par <= 0)) return(-Inf)
      if (length(par) != 2L * m) {
        stop(sprintf("Expected %d Weibull parameters but got %d",
                     2L * m, length(par)))
      }
      pp <- parse_params(par, m, model$component)
      shapes <- pp$shapes
      scales <- pp$scales
      t_obs <- df[[lt]]

      # Handle omega column if present; default all observations to "exact"
      omega_vals <- if (om %in% names(df)) {
        as.character(df[[om]])
      } else {
        rep("exact", length(t_obs))
      }

      unsupported <- setdiff(omega_vals, c("exact", "right"))
      if (length(unsupported) > 0L) {
        stop("Weibull parallel loglik supports 'exact' and 'right' ",
             "observation types; got '", unsupported[1], "'")
      }

      right <- omega_vals == "right"
      ll <- sum(weibull_log_f_sys(t_obs[!right], shapes, scales)) +
        sum(log(weibull_S_sys(t_obs[right], shapes, scales)))
      if (is.nan(ll)) -Inf else ll
    }
  } else {
    # General k path: delegate per-observation contributions to dist.structure.
    function(df, par) {
      if (any(!is.finite(par)) || any(par <= 0)) return(-Inf)
      if (length(par) != 2L * m) {
        stop(sprintf("Expected %d Weibull parameters but got %d",
                     2L * m, length(par)))
      }
      t_obs <- df[[lt]]
      omega_vals <- if (om %in% names(df)) {
        as.character(df[[om]])
      } else {
        rep("exact", length(t_obs))
      }
      lt_up_avail <- (lt_up %in% names(df))
      t_upper <- if (lt_up_avail) df[[lt_up]] else NULL
      dgp <- kofn_dgp(k, m, model$component, par)
      ll_via_dgp(dgp, t_obs, omega_vals, t_upper, lt_up_avail)
    }
  }
}


# ---------------------------------------------------------------------------
# fit.wei_kofn
# ---------------------------------------------------------------------------

#' Fit Weibull k-out-of-n system model
#'
#' Returns a closure that fits the model to data. Two methods are available:
#'
#' \describe{
#'   \item{\code{"em"}}{EM algorithm for parallel systems (k = m only).
#'     Treats the identity of the last-failing component as latent data.
#'     Uses truncated Weibull moments for the E-step and profile
#'     optimization over shape with closed-form scale for the M-step.
#'     Needs exact system lifetimes: censored rows are an error.}
#'   \item{\code{"mle"}}{Direct maximization with \code{\link{solve_mle}}.
#'     Works for any k-out-of-n structure.}
#' }
#'
#' @param object A \code{wei_kofn} object.
#' @param ... Additional arguments (currently unused).
#' @return A function \code{function(df, par0, ...)} that returns a fitted model
#'   (class \code{mle_fit}, from \pkg{algebraic.mle}) with elements
#'   \code{converged}, \code{shapes} and \code{scales}.
#'
#' @section Which maximum:
#' With exact lifetimes and two or more components, the likelihood has no upper
#' limit. It grows without bound as the shape of one component grows while its
#' scale stays at an observed lifetime: the smallest one in a parallel system. So
#' the estimate is the highest local maximum that the searches reach, and
#' \code{converged = TRUE} says only that it is a local maximum. A single start
#' often stops at a lower one. In simulations with 50 to 100 lifetimes, the
#' default of five starts found the highest known local maximum in about 9 of 10
#' samples with two components, and in 7 of 10 with three. Use more starts for
#' three or more components.
#'
#' A local maximum with a very large shape, say 100, describes a few nearly equal
#' lifetimes and not a component. It can be higher than a sensible one. If you
#' get such a shape, fit again with other starting values, or use
#' \code{method = "em"}, which keeps the shapes within \code{shape_bounds}.
#'
#' @details
#' The returned solver accepts these additional arguments:
#' \describe{
#'   \item{\code{par0}}{Initial parameter vector (length 2*m, interleaved
#'     shape/scale). If \code{NULL}, the search starts near the best fit with
#'     all components equal.}
#'   \item{\code{n_starts}}{Number of multi-start attempts (default: 5).}
#'   \item{\code{tol}}{The EM iterations stop when the log-likelihood changes by
#'     less than \code{tol} per observation (default: 1e-8).}
#'   \item{\code{maxiter}}{Maximum EM iterations (default: 2000).}
#'   \item{\code{shape_bounds}}{Bounds for shape optimization in EM (default:
#'     \code{c(0.05, 15)}).}
#'   \item{\code{verbose}}{Print iteration progress (default: FALSE).}
#' }
#'
#' @examples
#' \donttest{
#' model <- kofn(k = 2, m = 2, component = dfr_weibull())
#' set.seed(42)
#' df <- rdata(model)(c(1.5, 2.0, 2.0, 3.0), n = 50)
#' result <- fit(model)(df)
#' coef(result)
#' }
#'
#' @export
fit.wei_kofn <- function(object, ...) {
  m <- object$m
  k <- object$k
  method <- object$method
  system <- object$system
  lt <- object$lifetime
  ll_fn <- loglik(object, ...)
  n_par <- 2L * m

  if (method == "em") {
    # EM algorithm (parallel systems only)
    if (!isTRUE(k == m)) {
      stop("EM algorithm is only available for parallel systems (k = m)")
    }
    em_solver(object, ll_fn, ...)
  } else {
    # Direct MLE
    mle_solver(object, ll_fn, ...)
  }
}


# ---------------------------------------------------------------------------
# Internal: EM solver for parallel Weibull systems
# ---------------------------------------------------------------------------

#' @keywords internal
em_solver <- function(model, ll_fn, ...) {
  m <- model$m
  lt <- model$lifetime
  n_par <- 2L * m

  function(df, par0 = NULL,
           n_starts = 5L,
           tol = 1e-8,
           maxiter = 2000L,
           shape_bounds = c(0.05, 15),
           verbose = FALSE,
           ...) {
    t_obs <- df[[lt]]
    n <- length(t_obs)
    stopifnot(n > 0, all(t_obs > 0))
    # The E-step conditions on a failure at t, which a censored row does not have
    if (model$omega %in% names(df) && !all(df[[model$omega]] %in% "exact")) {
      stop("the EM algorithm needs exact system lifetimes; ",
           "use kofn(..., method = \"mle\") for censored data")
    }

    # --- Default initialization ---
    if (is.null(par0)) {
      neg_ll <- function(p) {
        val <- -ll_fn(df, p)
        if (is.finite(val)) val else .Machine$double.xmax / 2
      }
      par0 <- weibull_start(neg_ll, m, t_obs)
      shape <- 2L * seq_len(m) - 1L
      par0[shape] <- pmin(pmax(par0[shape], shape_bounds[1]), shape_bounds[2])
    }
    stopifnot(length(par0) == n_par)
    pp0 <- parse_params(par0, m, model$component)
    init_shapes <- pp0$shapes
    init_scales <- pp0$scales
    stopifnot(all(init_shapes > 0), all(init_scales > 0))

    # --- Log-likelihood for Weibull parallel system ---
    loglik_wei <- function(shapes, scales) {
      par_vec <- as.numeric(rbind(shapes, scales))
      ll_fn(df, par_vec)
    }

    # --- Single EM run from given initialization ---
    em_run <- function(shapes, scales) {
      ll_prev <- loglik_wei(shapes, scales)
      trace <- data.frame(iter = 0L, loglik = ll_prev)
      log_t <- log(t_obs)
      converged_flag <- FALSE

      for (iter in seq_len(maxiter)) {
        # ========== E-step ==========
        # Precompute v_max_ij = (t_i / scales[j])^shapes[j]
        v_max_mat <- matrix(0, nrow = n, ncol = m)
        for (j in seq_len(m)) {
          v_max_mat[, j] <- (t_obs / scales[j])^shapes[j]
        }

        # Posterior p_ij = P(J=j | T=t_i, theta_old)
        p_mat <- exp(weibull_log_w(t_obs, shapes, scales) -
                       weibull_log_f_sys(t_obs, shapes, scales))
        p_mat[!is.finite(rowSums(p_mat)), ] <- 1 / m

        # E[log T_j | T_j < t_i] for each component j (vectorized over i)
        elog_mat <- matrix(0, nrow = n, ncol = m)
        for (j in seq_len(m)) {
          elog_mat[, j] <- trunc_log_moment_vec(v_max_mat[, j], shapes[j],
                                                scales[j])
        }

        # A_j = sum_i [p_ij * log(t_i) + (1 - p_ij) * E[log T_j | T_j < t_i]]
        A <- colSums(p_mat * log_t + (1 - p_mat) * elog_mat)

        # ========== M-step ==========
        new_shapes <- numeric(m)
        new_scales <- numeric(m)

        for (j in seq_len(m)) {
          vm_j <- v_max_mat[, j]
          p_j <- p_mat[, j]

          # Profile Q_j(alpha):
          # = n*log(alpha) + (alpha-1)*A_j - n - n*log(B_j(alpha)/n)
          profile_Q <- function(alpha) {
            if (alpha <= 0) return(-Inf)
            t_pow <- t_obs^alpha
            epow <- trunc_pow_moment_vec(alpha, vm_j, shapes[j], scales[j])
            B <- sum(p_j * t_pow + (1 - p_j) * epow)
            if (B <= 0 || !is.finite(B)) return(-Inf)
            val <- n * log(alpha) + (alpha - 1) * A[j] - n - n * log(B / n)
            if (!is.finite(val)) -Inf else val
          }

          opt <- stats::optimize(profile_Q, interval = shape_bounds,
                                 maximum = TRUE)
          new_shapes[j] <- opt$maximum

          # Recover scale: beta^alpha = B(alpha) / n
          alpha_opt <- new_shapes[j]
          t_pow <- t_obs^alpha_opt
          epow <- trunc_pow_moment_vec(alpha_opt, vm_j, shapes[j], scales[j])
          B_opt <- sum(p_j * t_pow + (1 - p_j) * epow)
          new_scales[j] <- (B_opt / n)^(1 / alpha_opt)

          # Guard degenerate
          new_shapes[j] <- max(new_shapes[j], shape_bounds[1])
          new_scales[j] <- max(new_scales[j], .Machine$double.xmin)
        }

        # ========== Convergence ==========
        ll_new <- loglik_wei(new_shapes, new_scales)
        trace <- rbind(trace, data.frame(iter = iter, loglik = ll_new))

        if (verbose) {
          message(sprintf("  EM iter %d: loglik = %.6f (delta = %.2e)",
                          iter, ll_new, ll_new - ll_prev))
        }

        if (abs(ll_new - ll_prev) < tol * n) {
          shapes <- new_shapes
          scales <- new_scales
          ll_prev <- ll_new
          converged_flag <- TRUE
          break
        }

        shapes <- new_shapes
        scales <- new_scales
        ll_prev <- ll_new
      }

      # A slow stretch also makes the iterations stop, so check the end point
      log_par <- log(as.numeric(rbind(shapes, scales)))
      list(shapes = shapes, scales = scales, loglik = ll_prev,
           converged = converged_flag && at_maximum(function(z) ll_fn(df, exp(z)), log_par),
           iterations = iter, trace = trace)
    }

    # --- Multi-start ---
    best <- em_run(init_shapes, init_scales)

    if (n_starts > 1L) {
      for (s in seq_len(n_starts - 1L)) {
        # Random perturbation of initialization
        sh_s <- init_shapes * exp(stats::rnorm(m, sd = 0.3))
        sc_s <- init_scales * exp(stats::rnorm(m, sd = 0.5))
        sh_s <- pmax(sh_s, shape_bounds[1])

        res_s <- em_run(sh_s, sc_s)
        if (res_s$converged &&
            (!best$converged || res_s$loglik > best$loglik)) {
          best <- res_s
        }
      }
    }

    # --- Standard errors via numerical Hessian ---
    par_est <- as.numeric(rbind(best$shapes, best$scales))

    H <- hess_loglik(model)(df, par_est)
    hess_ll <- if (all(is.finite(H))) H else NULL
    score_val <- score(model)(df, par_est)

    pp_est <- parse_params(par_est, m, model$component)
    result <- likelihood.model::fisher_mle(
      par        = par_est,
      loglik_val = best$loglik,
      hessian    = hess_ll,
      score_val  = score_val,
      nobs       = n,
      converged  = best$converged
    )
    result$iterations <- best$iterations
    result$shapes     <- pp_est$shapes
    result$scales     <- pp_est$scales
    result
  }
}


# ---------------------------------------------------------------------------
# Internal: direct MLE solver
# ---------------------------------------------------------------------------

#' @keywords internal
mle_solver <- function(model, ll_fn, ...) {
  m <- model$m
  lt <- model$lifetime
  n_par <- 2L * m

  function(df, par0 = NULL,
           n_starts = 5L,
           ...) {
    t_obs <- df[[lt]]
    n <- length(t_obs)

    neg_ll <- function(p) {
      val <- -ll_fn(df, p)
      if (!is.finite(val)) return(.Machine$double.xmax / 2)
      val
    }
    if (is.null(par0)) par0 <- weibull_start(neg_ll, m, t_obs)
    stopifnot(length(par0) == n_par)

    result <- solve_mle(neg_ll, par0, n_par = n_par,
                        n_starts = n_starts, nobs = n)
    pp <- parse_params(coef(result), m, model$component)
    result$shapes <- pp$shapes
    result$scales <- pp$scales
    result
  }
}


# ---------------------------------------------------------------------------
# rdata.wei_kofn
# ---------------------------------------------------------------------------

#' Generate random data from a Weibull k-out-of-n system
#'
#' Returns a closure that generates system lifetime data with observation
#' scheme support. Component lifetimes are Weibull-distributed with
#' parameters specified by \code{theta} (interleaved shape/scale).
#'
#' The interface matches \code{\link{rdata.exp_kofn}}: the returned closure
#' accepts an \code{observe} functor for observation schemes (censoring,
#' periodic inspection, etc.). The output includes an \code{omega} column.
#'
#' @param model A \code{wei_kofn} object.
#' @param ... Additional arguments (currently unused).
#' @return A function \code{function(theta, n, observe = NULL)}
#'   returning a data frame with columns \code{t} (system lifetimes) and
#'   \code{omega} (observation type). Attributes:
#'   \describe{
#'     \item{\code{comp_times}}{n x m matrix of component lifetimes.}
#'     \item{\code{par}}{The parameter vector used for generation.}
#'   }
#'
#' @examples
#' model <- kofn(k = 2, m = 2, component = dfr_weibull())
#' gen <- rdata(model)
#' set.seed(42)
#' df <- gen(theta = c(1.5, 2.0, 2.0, 3.0), n = 50)
#' head(df)
#'
#' # With right-censoring
#' df_cens <- gen(c(1.5, 2.0, 2.0, 3.0), 50,
#'                observe = observe_right_censor(tau = 3))
#' table(df_cens$omega)
#'
#' @export
rdata.wei_kofn <- function(model, ...) {
  m <- model$m
  k <- model$k
  lt <- model$lifetime
  om <- model$omega
  lt_up <- model$lifetime_upper

  function(theta, n, observe = NULL) {
    stopifnot(length(theta) == 2L * m)
    pp <- parse_params(theta, m, model$component)
    shapes <- pp$shapes
    scales <- pp$scales
    stopifnot(all(shapes > 0), all(scales > 0))

    # Generate component lifetimes
    comp_times <- matrix(0, nrow = n, ncol = m)
    for (j in seq_len(m)) {
      comp_times[, j] <- stats::rweibull(n, shape = shapes[j],
                                         scale = scales[j])
    }

    # System lifetime is the k-th order statistic.
    sys_times <- vapply(seq_len(n), function(i) {
      kofn_censoring(k, comp_times[i, ])$T_sys
    }, numeric(1))

    # Apply observation functor (default: exact, no censoring)
    if (is.null(observe)) {
      observe <- observe_exact()
    }

    obs_t       <- numeric(n)
    omega_vals  <- character(n)
    t_upper_vals <- rep(NA_real_, n)
    for (i in seq_len(n)) {
      obs <- observe(sys_times[i])
      obs_t[i]        <- obs$t
      omega_vals[i]   <- obs$omega
      t_upper_vals[i] <- obs$t_upper
    }

    df <- data.frame(obs_t, omega_vals, stringsAsFactors = FALSE)
    names(df) <- c(lt, om)
    if (any(omega_vals == "interval")) {
      df[[lt_up]] <- t_upper_vals
    }
    attr(df, "comp_times") <- comp_times
    attr(df, "par") <- theta

    df
  }
}


# ---------------------------------------------------------------------------
# assumptions.wei_kofn
# ---------------------------------------------------------------------------

#' Assumptions for Weibull k-out-of-n system model
#'
#' Returns a list of assumptions made by the model.
#'
#' @param model A \code{wei_kofn} object.
#' @param ... Additional arguments (currently unused).
#' @return A character vector of assumptions.
#'
#' @examples
#' model <- kofn(k = 2, m = 2, component = dfr_weibull())
#' assumptions(model)
#'
#' @export
assumptions.wei_kofn <- function(model, ...) {
  m <- model$m
  k <- model$k
  method <- model$method

  sys_desc <- sprintf(
    "System is %d-out-of-%d (k=%d component failures for system failure)",
    k, m, k)

  assumptions <- c(
    sys_desc,
    sprintf("Component count: m = %d", m),
    "Component lifetimes are independent",
    "Each component lifetime follows a Weibull distribution",
    sprintf("Parameter vector: %d parameters (shape_j, scale_j for j=1,...,%d)",
            2L * m, m),
    "Observation: system lifetime only (Scheme 0)"
  )

  if (method == "em" && isTRUE(k == m)) {
    assumptions <- c(assumptions,
      "Estimation: EM algorithm with latent last-failing component",
      "E-step uses truncated Weibull moments",
      "M-step uses profile optimization over shape, closed-form scale"
    )
  } else {
    assumptions <- c(assumptions,
      "Estimation: direct MLE via BFGS with Nelder-Mead fallback"
    )
  }

  assumptions
}
