# ===========================================================================
# Fisher Information Comparison Across Observation Schemes
# ===========================================================================
#
# Compares the Fisher information under:
#   - Scheme 0: System-level only (T = max T_j, no component data)
#   - Scheme 1: Periodic inspection (interval-censored component times)
#   - Scheme 2: Complete data (all component times observed)
#
# The comparison uses the determinant of the Fisher information matrix as a
# scalar summary of total information. Efficiency ratios (det ratios) quantify
# the information gain from richer observation.
# ===========================================================================


#' Determinant of the information matrix, or NA
#'
#' Computes the Hessian of \code{neg_ll} numerically, checks finite-ness and
#' positive definiteness, and returns its determinant or \code{NA}.
#'
#' @param neg_ll Negative log-likelihood function.
#' @param par Parameter vector.
#' @return Scalar determinant, or \code{NA_real_}.
#' @keywords internal
safe_hessian_det <- function(neg_ll, par) {
  # Differentiating by the relative change z of each parameter suits any unit
  H <- tryCatch(
    numDeriv::hessian(function(z) neg_ll(par * z), rep(1, length(par)),
                      method = "Richardson"),
    error = function(e) NULL
  )
  if (is.null(H) || !all(is.finite(H))) return(NA_real_)
  ev <- eigen(H, symmetric = TRUE, only.values = TRUE)$values
  if (all(ev > 0)) prod(ev) / prod(par)^2 else NA_real_
}


#' Expected information of one exact system lifetime (parallel system)
#'
#' Integrates the outer product of the score over the system density. The
#' integrand is smooth in \code{x = log(t)} and vanishes at both ends, so an
#' evenly spaced sum converges very fast.
#'
#' @param par Parameter vector, laid out as for \code{\link{parse_params}}.
#' @param m Number of components.
#' @param component A \code{dfr_dist} prototype.
#' @return Information matrix in the order of \code{par}.
#' @keywords internal
#' @noRd
system_fim_unit <- function(par, m, component) {
  pp <- parse_params(par, m, component)
  # Outside this range the system has failed, or still works, with probability
  # below about 1e-17
  from <- min(log(pp$scales)) - 40 / sum(pp$shapes)
  to <- max(log(pp$scales) + log(40) / pp$shapes)
  x <- seq(from, to, by = 0.05 / max(1, pp$shapes))
  log_f <- function(log_par) {
    p <- parse_params(exp(log_par), m, component)
    weibull_log_f_sys(exp(x), p$shapes, p$scales)
  }

  h <- 1e-4
  score <- vapply(seq_along(par), function(i) {
    step <- replace(numeric(length(par)), i, h)
    (log_f(log(par) + step) - log_f(log(par) - step)) / (2 * h)
  }, numeric(length(x)))
  weight <- exp(log_f(log(par)) + x) * (x[2] - x[1])
  crossprod(score * sqrt(weight)) / outer(par, par)
}


#' Per-observation expected Fisher information for a Weibull observation
#'
#' Exact expected information for a single uncensored observation from
#' Weibull(shape \eqn{\alpha}, scale \eqn{\beta}) in the
#' \code{stats::dweibull} parameterization.
#'
#' Derivation: if \eqn{T} is Weibull then \eqn{\log T} follows a
#' minimum-Gumbel distribution with location \eqn{\log \beta} and scale
#' \eqn{1/\alpha}. Transforming the standard Gumbel location-scale
#' information matrix gives, with \eqn{\gamma} the Euler-Mascheroni
#' constant:
#' \deqn{I_{\alpha\alpha} = \frac{(1-\gamma)^2 + \pi^2/6}{\alpha^2},
#'   \quad I_{\alpha\beta} = -\frac{1-\gamma}{\beta},
#'   \quad I_{\beta\beta} = \frac{\alpha^2}{\beta^2}.}
#'
#' @param alpha Weibull shape parameter (positive scalar).
#' @param beta Weibull scale parameter (positive scalar).
#' @return A 2x2 expected information matrix in (shape, scale) order.
#' @keywords internal
#' @noRd
weibull_fim_unit <- function(alpha, beta) {
  gamma_euler <- -digamma(1)
  i_11 <- ((1 - gamma_euler)^2 + pi^2 / 6) / alpha^2
  i_12 <- -(1 - gamma_euler) / beta
  i_22 <- alpha^2 / beta^2
  matrix(c(i_11, i_12, i_12, i_22), 2, 2)
}


#' Compare Fisher information across observation schemes
#'
#' For a parallel system with the given parameters, computes the Fisher
#' information under Scheme 0 (exact system lifetime only), Scheme 1 (periodic
#' inspection), and Scheme 2 (complete component data).
#'
#' The determinant of the information matrix is used as a scalar
#' summary. Efficiency ratios indicate relative information content:
#' a ratio less than 1 means the denominator scheme carries more information.
#'
#' @param shapes Numeric vector. Weibull shape parameters (Weibull only,
#'   or \code{NULL} for exponential).
#' @param scales Numeric vector. Weibull scale parameters (Weibull only,
#'   or \code{NULL} for exponential).
#' @param rates Numeric vector. Exponential rate parameters (exponential
#'   only, alternative to \code{shapes}/\code{scales}).
#' @param n Integer. Sample size per replicate.
#' @param delta Numeric scalar. Inspection interval width for Scheme 1.
#' @param n_rep Integer. Number of Monte Carlo replicates.
#' @param component A \code{dfr_dist} prototype (e.g.
#'   \code{dfr_exponential()} or \code{dfr_weibull()}) specifying the
#'   component family.
#'
#' @return A list with components:
#'   \describe{
#'     \item{\code{scheme0_det}, \code{scheme1_det}, \code{scheme2_det}}{Numeric
#'       vectors of information determinants (length \code{n_rep}). Schemes 0 and
#'       2 use expected information, which does not vary between replicates.}
#'     \item{\code{median_det}}{Named numeric vector of median determinants
#'       across schemes.}
#'     \item{\code{efficiency_01}}{Ratio of median Scheme 0 to Scheme 1
#'       determinant (< 1 means Scheme 1 is more informative).}
#'     \item{\code{efficiency_02}}{Ratio of median Scheme 0 to Scheme 2
#'       determinant.}
#'     \item{\code{efficiency_12}}{Ratio of median Scheme 1 to Scheme 2
#'       determinant.}
#'     \item{\code{n_valid}}{Named integer vector of valid (non-NA) replicate
#'       counts per scheme.}
#'   }
#'
#' @details
#' For Scheme 0, the expected information is computed by numerical integration.
#' Its determinant is 0 when some components have the same parameters, because
#' the system lifetime then does not tell a small change in one of them from the
#' same change in another.
#'
#' For Scheme 1, the observed information at the true parameter values is
#' computed from simulated data via \code{numDeriv::hessian}. The few replicates
#' whose matrix is not positive definite are dropped. If \code{n_valid} is well
#' below \code{n_rep}, the median overstates the information of Scheme 1.
#'
#' For Scheme 2 (complete data), the expected information is known in closed form:
#' \itemize{
#'   \item Exponential: \eqn{I_{jj} = n / \lambda_j^2} (diagonal).
#'   \item Weibull: Block-diagonal with per-component 2x2 Fisher information
#'     matrices using the standard Weibull FIM formulas.
#' }
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' result <- compare_fisher_info(rates = c(1, 2), n = 50, delta = 1.0, n_rep = 5)
#' result$median_det
#' result$efficiency_01  # Scheme 0 vs Scheme 1
#' }
#'
#' @importFrom numDeriv hessian
#' @importFrom flexhaz dfr_exponential dfr_weibull
#' @export
compare_fisher_info <- function(shapes = NULL, scales = NULL, rates = NULL,
                                n = 200L, delta = 1.0, n_rep = 50L,
                                component = dfr_exponential()) {
  if (inherits(component, "dfr_exponential")) {
    if (is.null(rates)) stop("rates required for exponential component")
    m <- length(rates)
    par_true <- rates
  } else if (inherits(component, "dfr_weibull")) {
    if (is.null(shapes) || is.null(scales)) {
      stop("shapes and scales required for weibull component")
    }
    m <- length(shapes)
    par_true <- as.numeric(rbind(shapes, scales))
  } else {
    stop(sprintf(
      "unsupported component type '%s': use dfr_exponential() or dfr_weibull()",
      paste(class(component), collapse = "/")
    ))
  }
  pp <- parse_params(par_true, m, component)
  shapes <- pp$shapes
  scales <- pp$scales

  n_par <- length(par_true)

  # --- Scheme 0: System lifetime only ---
  det_s0 <- max(0, det(n * system_fim_unit(par_true, m, component)))

  # --- Scheme 2: Complete data ---
  if (inherits(component, "dfr_exponential")) {
    I_s2 <- diag(n / rates^2, m)
  } else {
    I_s2 <- matrix(0, nrow = n_par, ncol = n_par)
    for (j in seq_len(m)) {
      idx <- (2 * (j - 1) + 1):(2 * j)
      I_s2[idx, idx] <- n * weibull_fim_unit(shapes[j], scales[j])
    }
  }
  det_s2 <- det(I_s2)

  # --- Scheme 1: Periodic inspection ---
  det_s1 <- replicate(n_rep, {
    comp_times <- matrix(0, nrow = n, ncol = m)
    for (j in seq_len(m)) {
      comp_times[, j] <- stats::rweibull(n, shape = shapes[j],
                                         scale = scales[j])
    }
    sys_times <- apply(comp_times, 1, max)
    lower <- floor(comp_times / delta) * delta
    neg_ll_s1 <- function(p) {
      if (any(!is.finite(p)) || any(p <= 0)) return(.Machine$double.xmax / 2)
      pp_s1 <- parse_params(p, m, component)
      lik <- scheme1_likelihood(sys_times, lower, lower + delta, m,
                                pp_s1$shapes, pp_s1$scales)
      if (any(!is.finite(lik)) || any(lik <= 0)) return(.Machine$double.xmax / 2)
      -sum(log(lik))
    }
    safe_hessian_det(neg_ll_s1, par_true)
  })
  med_s1 <- stats::median(det_s1, na.rm = TRUE)

  list(
    scheme0_det = rep(det_s0, n_rep),
    scheme1_det = det_s1,
    scheme2_det = rep(det_s2, n_rep),
    median_det  = c(scheme0 = det_s0, scheme1 = med_s1, scheme2 = det_s2),
    efficiency_01 = det_s0 / med_s1,
    efficiency_02 = det_s0 / det_s2,
    efficiency_12 = med_s1 / det_s2,
    n_valid = c(scheme0 = as.integer(n_rep), scheme1 = sum(!is.na(det_s1)),
                scheme2 = as.integer(n_rep))
  )
}
