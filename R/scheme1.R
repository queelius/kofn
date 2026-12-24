# ===========================================================================
# Scheme 1: Periodic Inspection Likelihood and Fitting
# ===========================================================================
#
# Under Scheme 1 (periodic inspection at interval delta), each component's
# failure time is localized to an inspection interval [a_j-, a_j+).
# For parallel systems (k = m), the system failure time T = max(T_1, ..., T_m)
# is observed exactly.
#
# The likelihood is the joint probability of the system failure time and the
# component intervals. One component fails at t_i, inside its own interval.
# Exactly k - 1 others fail inside their intervals before t_i, and the rest
# after t_i. For a parallel system (k = m):
#   L_i(theta) = sum_{j : t_i in I_ij} f_j(t_i) *
#                prod_{l != j} [F_l(min(a_il+, t_i)) - F_l(a_il-)]
#
# where I_ij = [a_ij-, a_ij+) is the inspection interval containing T_j.
#
# This module provides data generation, log-likelihood computation, and
# MLE fitting for Scheme 1 observations. Supports both exponential and
# Weibull component distributions.
#
# Data convention: data frames have columns t (system failure time),
# comp_lower_j, comp_upper_j (interval bounds for component j).
# ===========================================================================


# ---------------------------------------------------------------------------
# rdata_scheme1: Data generation under periodic inspection
# ---------------------------------------------------------------------------

#' Generate Scheme 1 (periodic inspection) data
#'
#' Returns a closure that generates k-out-of-n system data under periodic
#' inspection. Each observation yields the exact system failure time and
#' interval-censored component failure times.
#'
#' When \code{k < m}, some components are still working when the system
#' fails. The simulated inspections continue after system failure, so these
#' components get a finite interval too.
#'
#' @param model A \code{kofn} model object (exponential or Weibull).
#' @param ... Additional arguments (currently unused).
#' @return A function \code{function(theta, n, delta)} returning a data frame
#'   with columns:
#'   \describe{
#'     \item{\code{t}}{System failure time (exact).}
#'     \item{\code{comp_lower_j}}{Lower bound of inspection interval for
#'       component j.}
#'     \item{\code{comp_upper_j}}{Upper bound of inspection interval for
#'       component j.}
#'   }
#'   The data frame has attributes \code{comp_times} (true component times),
#'   \code{delta} (inspection interval), and \code{par} (true parameters).
#'
#' @examples
#' model <- kofn(k = 2, m = 2, component = dfr_exponential())
#' gen <- rdata_scheme1(model)
#' set.seed(1)
#' df <- gen(theta = c(1, 2), n = 20, delta = 1.0)
#' head(df)
#'
#' @export
rdata_scheme1 <- function(model, ...) {
  m <- model$m
  lt <- model$lifetime
  component <- model$component

  function(theta, n, delta = 1.0) {
    stopifnot(length(theta) == n_par_kofn(m, component))
    pp <- parse_params(theta, m, component)
    shapes <- pp$shapes
    scales <- pp$scales
    stopifnot(all(shapes > 0), all(scales > 0), delta > 0)

    # Generate component lifetimes
    comp_times <- matrix(0, nrow = n, ncol = m)
    for (j in seq_len(m)) {
      comp_times[, j] <- stats::rweibull(n, shape = shapes[j],
                                         scale = scales[j])
    }

    # System lifetime is the k-th order statistic.
    sys_times <- vapply(seq_len(n), function(i) {
      kofn_censoring(model$k, comp_times[i, ])$T_sys
    }, numeric(1))

    # Interval-censor each component to inspection grid (vectorized)
    comp_lower <- floor(comp_times / delta) * delta
    comp_upper <- comp_lower + delta

    # Build data frame
    df <- data.frame(sys_times)
    names(df) <- lt
    for (j in seq_len(m)) {
      df[[paste0("comp_lower_", j)]] <- comp_lower[, j]
      df[[paste0("comp_upper_", j)]] <- comp_upper[, j]
    }

    attr(df, "comp_times") <- comp_times
    attr(df, "delta") <- delta
    attr(df, "component") <- component
    attr(df, "par") <- theta

    df
  }
}


# ---------------------------------------------------------------------------
# loglik_scheme1: Log-likelihood under periodic inspection
# ---------------------------------------------------------------------------

#' Log-likelihood for Scheme 1 (periodic inspection)
#'
#' Returns a closure that computes the log-likelihood under Scheme 1
#' observation: the joint likelihood of the exact system failure time and
#' the inspection interval of every component.
#'
#' @param model A \code{kofn} model object (exponential or Weibull).
#' @param ... Additional arguments (currently unused).
#' @return A function \code{function(df, par)} returning a scalar
#'   log-likelihood.
#'
#' @details
#' Let \eqn{[a_{ij}^-, a_{ij}^+)} be the inspection interval containing
#' component j's failure time in observation i. For a parallel system
#' (\code{k = m}), one component fails at \eqn{t_i} and the others fail
#' before it:
#' \deqn{L_i(\theta) = \sum_{j:\, a_{ij}^- \le t_i \le a_{ij}^+} f_j(t_i)
#'   \prod_{l \ne j} [F_l(\min(a_{il}^+, t_i)) - F_l(a_{il}^-)]}
#'
#' For general \code{k}, exactly \code{k - 1} components fail before
#' \eqn{t_i} and \code{m - k} after it. The likelihood adds up every
#' assignment of the components that the intervals allow. If inspection stops
#' when the system fails, give a component that was working at its last
#' inspection the interval from that inspection to \code{Inf}.
#'
#' Rows whose intervals are inconsistent with a system failure at
#' \eqn{t_i} are an error.
#'
#' @examples
#' model <- kofn(k = 2, m = 2, component = dfr_exponential())
#' ll <- loglik_scheme1(model)
#' set.seed(1)
#' df <- rdata_scheme1(model)(c(1, 2), n = 30, delta = 1.0)
#' ll(df, c(1, 2))
#'
#' @export
loglik_scheme1 <- function(model, ...) {
  m <- model$m
  k <- model$k
  lt <- model$lifetime
  component <- model$component

  lower_cols <- paste0("comp_lower_", seq_len(m))
  upper_cols <- paste0("comp_upper_", seq_len(m))

  function(df, par) {
    if (any(!is.finite(par)) || any(par <= 0)) return(-Inf)

    pp <- parse_params(par, m, component)
    lik <- scheme1_likelihood(df[[lt]], as.matrix(df[lower_cols]),
                              as.matrix(df[upper_cols]), k,
                              pp$shapes, pp$scales)
    if (any(!is.finite(lik)) || any(lik <= 0)) return(-Inf)
    sum(log(lik))
  }
}


# Joint likelihood of the system failure time t[i] and the component intervals
# [lower[i, j], upper[i, j]] for each row i. Each component fails before t, at t
# or after t. The k-th column of `at_t` adds up the assignments with one
# component at t and k - 1 before it.
scheme1_likelihood <- function(t, lower, upper, k, shapes, scales) {
  m <- ncol(lower)
  # Interval bounds on a grid can miss t by a rounding error
  eps <- 1e-8 * t
  covers <- lower <= t + eps & upper >= t - eps
  bad <- rowSums(upper < t & !covers) > k - 1 | rowSums(lower > t & !covers) > m - k
  if (any(bad)) {
    stop(sprintf(
      "row %d: component intervals are inconsistent with system failure at t = %g",
      which(bad)[1], t[which(bad)[1]]))
  }

  # P(a < T < b), accurate in both tails
  prob <- function(a, b, j) {
    H_a <- (a / scales[j])^shapes[j]
    H_b <- (b / scales[j])^shapes[j]
    ifelse(is.finite(H_a), -exp(-H_a) * expm1(H_a - H_b), 0)
  }
  one_more <- function(count) cbind(0, count[, -k, drop = FALSE])

  # Column r: r - 1 components have failed before t
  not_yet <- cbind(1, matrix(0, length(t), k - 1L))
  at_t <- matrix(0, length(t), k)
  for (j in seq_len(m)) {
    before <- prob(pmin(lower[, j], t), pmin(upper[, j], t), j)
    after <- prob(pmax(lower[, j], t), pmax(upper[, j], t), j)
    at <- covers[, j] * stats::dweibull(t, shapes[j], scales[j])
    at_t <- at_t * after + one_more(at_t) * before + not_yet * at
    not_yet <- not_yet * after + one_more(not_yet) * before
  }
  at_t[, k]
}


# ---------------------------------------------------------------------------
# fit_scheme1: MLE fitting under periodic inspection
# ---------------------------------------------------------------------------

#' Fit k-out-of-n system MLE under Scheme 1 (periodic inspection)
#'
#' Returns a closure that fits the model to Scheme 1 data using multi-start
#' optimization with L-BFGS-B and Nelder-Mead fallback.
#'
#' @param model A \code{kofn} model object (exponential or Weibull).
#' @param ... Additional arguments (currently unused).
#' @return A function \code{function(df, par0 = NULL, n_starts = 5L)} that
#'   returns a \code{fisher_mle} object (from the likelihood.model package).
#'
#' @details
#' The solver uses L-BFGS-B as the primary optimization method with
#' positivity constraints, falling back to Nelder-Mead on the log-parameter
#' scale if L-BFGS-B fails to converge.
#'
#' Standard errors are computed from the numerical Hessian at the MLE.
#'
#' @examples
#' \donttest{
#' model <- kofn(k = 2, m = 2, component = dfr_exponential())
#' set.seed(42)
#' df <- rdata_scheme1(model)(c(1, 2), n = 50, delta = 1.0)
#' result <- fit_scheme1(model)(df)
#' coef(result)
#' }
#'
#' @export
fit_scheme1 <- function(model, ...) {
  m <- model$m
  lt <- model$lifetime
  component <- model$component
  ll_closure <- loglik_scheme1(model, ...)
  n_par <- n_par_kofn(m, component)

  function(df, par0 = NULL, n_starts = 5L) {
    # Default initialization
    if (is.null(par0)) {
      mean_t <- mean(df[[lt]])
      H_m <- sum(1 / seq_len(m))
      if (inherits(component, "dfr_exponential")) {
        lam0 <- H_m / max(mean_t, 0.01)
        par0 <- lam0 * seq(0.5, 1.5, length.out = m)
      } else {
        scale0 <- max(mean_t, 0.01) / H_m
        par0 <- as.numeric(rbind(
          rep(1.0, m),
          scale0 * seq(0.5, 1.5, length.out = m)
        ))
      }
    }
    stopifnot(length(par0) == n_par)

    neg_ll <- function(p) {
      val <- -ll_closure(df, p)
      if (!is.finite(val)) return(.Machine$double.xmax / 2)
      val
    }

    solve_mle(neg_ll, par0, n_par = n_par, n_starts = n_starts,
              nobs = nrow(df))
  }
}
