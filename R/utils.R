#' @importFrom stats coef
NULL

#' Parse a flat parameter vector into shapes and scales
#'
#' Unified extraction of Weibull shape/scale parameters from the flat
#' vectors used by optimizers. For exponential components, shapes are
#' all 1 and scales are 1/rate.
#'
#' @param par Numeric parameter vector. Length \code{m} for exponential,
#'   \code{2*m} for Weibull.
#' @param m Number of components.
#' @param component A \code{dfr_dist} prototype (e.g.
#'   \code{dfr_exponential()} or \code{dfr_weibull()}) that determines
#'   how \code{par} is laid out.
#' @return A list with components \code{shapes} and \code{scales}.
#' @keywords internal
parse_params <- function(par, m, component) {
  if (inherits(component, "dfr_exponential")) {
    list(shapes = rep(1, m), scales = 1 / par)
  } else {
    list(
      shapes = par[seq(1L, 2L * m, by = 2L)],
      scales = par[seq(2L, 2L * m, by = 2L)]
    )
  }
}


#' Expected parameter count for a homogeneous kofn system.
#'
#' @param m Number of components.
#' @param component A \code{dfr_dist} prototype.
#' @return Integer, the total parameter count for the flat `par` vector.
#' @keywords internal
n_par_kofn <- function(m, component) {
  if (inherits(component, "dfr_exponential")) m else 2L * m
}


#' Default MLE solver for positive parameters
#'
#' Multi-start optimization via \pkg{compositional.mle}: BFGS, and Nelder-Mead
#' if BFGS does not reach a maximum. Both search over the logarithms of the
#' parameters, so the result does not depend on the units of the data. Runs from
#' \code{par0} and from \code{n_starts - 1} random perturbations of it.
#'
#' @param neg_ll Function of \code{par} only: negative log-likelihood. A value
#'   that is not finite, or at least \code{.Machine$double.xmax / 2}, means that
#'   the likelihood is zero there.
#' @param par0 Numeric vector of initial parameter values.
#' @param n_par Integer number of parameters.
#' @param n_starts Integer number of starts (default 5).
#' @param nobs Integer number of observations.
#' @return An \code{mle_numerical} result object (from algebraic.mle)
#'   with \code{coef()}, \code{vcov()}, \code{logLik()}, etc.
#'
#' @section Convergence:
#' The result is the highest maximum that any start reached and that passed the
#' checks in \code{\link[compositional.mle]{is_converged}}. If no start passed,
#' it is the point with the highest log-likelihood, and \code{converged} is
#' \code{FALSE}.
#'
#' \code{converged} is also \code{FALSE}, with a warning, if the search ended
#' where some parameter no longer matters: the log-likelihood changes by less
#' than 0.005 when that parameter is made 2.7 times larger, or smaller. This
#' happens when the likelihood keeps rising, or stays level, as a component fails
#' ever earlier or ever later. The parameters of that component then have no
#' estimate. Other starting values may lead to a proper maximum.
#' @export
#' @examples
#' # Fit a simple exponential rate from positive data
#' x <- rexp(100, rate = 0.5)
#' neg_ll <- function(rate) -sum(dexp(x, rate, log = TRUE))
#' fit <- solve_mle(neg_ll, par0 = 1, n_par = 1, nobs = length(x))
#' coef(fit)
solve_mle <- function(neg_ll, par0, n_par, n_starts = 5L, nobs = NULL) {
  bfgs <- compositional.mle::bfgs(max_iter = 500L)
  nelder_mead <- compositional.mle::nelder_mead(max_iter = 1000L)

  # Search over z, where par = init * exp(z). The solvers stop when the
  # log-likelihood changes little compared with its size. The size depends on the
  # unit of time, so they see a value that is 1 at the start instead.
  fit_from <- function(init) {
    shift <- 1 + neg_ll(init)
    if (!isTRUE(shift < .Machine$double.xmax / 2)) return(NULL)
    loglike <- function(z) {
      value <- neg_ll(init * exp(z))
      if (isTRUE(value < .Machine$double.xmax / 2)) shift - value else -Inf
    }
    problem <- compositional.mle::mle_problem(
      loglike = loglike, score = log_scale_score(loglike), n_obs = nobs)
    z0 <- numeric(n_par)
    fit <- keep_warnings(bfgs(problem, z0))
    if (!isTRUE(fit$value$converged)) {
      other <- keep_warnings(nelder_mead(problem, z0))
      if (is.null(fit$value) || isTRUE(other$value$converged) ||
          isTRUE(other$value$loglike > fit$value$loglike)) fit <- other
    }
    if (is.null(fit$value)) return(NULL)
    fit$flat <- flat_parameters(loglike, fit$value$theta.hat)
    fit$value$loglike <- fit$value$loglike - shift
    fit$value <- from_log_scale(fit$value, init)
    fit
  }

  inits <- c(list(par0), replicate(
    n_starts - 1L, par0 * exp(stats::rnorm(n_par, sd = 0.5)), simplify = FALSE))
  fits <- Filter(Negate(is.null), lapply(inits, fit_from))
  if (length(fits) == 0L) {
    stop("the log-likelihood is not finite at any starting value")
  }
  passed <- vapply(fits, function(fit) fit$value$converged, logical(1))
  if (any(passed)) fits <- fits[passed]
  best <- fits[[which.max(vapply(fits, function(fit) fit$value$loglike,
                                 numeric(1)))]]

  if (length(best$flat) > 0L) {
    best$value$converged <- best$value$solver_info$converged <- FALSE
    warning("no maximum found: the log-likelihood hardly depends on parameter ",
            paste(best$flat, collapse = ", "), " near the estimate. ",
            "Do not use its value or standard error. See help(\"solve_mle\").",
            call. = FALSE)
  } else {
    for (w in best$warnings) warning(w)
  }
  best$value
}

# Value of `expr`, or NULL after an error, with its warnings kept for later:
# those of a start that is not used should not reach the user.
keep_warnings <- function(expr) {
  warnings <- list()
  value <- withCallingHandlers(
    tryCatch(expr, error = function(e) NULL),
    warning = function(w) {
      warnings <<- c(warnings, list(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = value, warnings = warnings)
}

# Gradient of a function of log(par) by central differences. A step on the log
# scale is relative to the size of the parameter.
log_scale_score <- function(loglike, h = 1e-4) {
  function(log_par) {
    vapply(seq_along(log_par), function(i) {
      step <- replace(numeric(length(log_par)), i, h)
      (loglike(log_par + step) - loglike(log_par - step)) / (2 * h)
    }, numeric(1))
  }
}

# Parameters whose value hardly matters at `log_par` in at least one direction.
# 0.005 is the limit of compositional.mle, a tenth of a standard error.
flat_parameters <- function(loglike, log_par) {
  here <- loglike(log_par)
  largest_change <- function(i, side) {
    max(vapply(c(0.5, 1), function(h) {
      abs(loglike(replace(log_par, i, log_par[i] + side * h)) - here)
    }, numeric(1)))
  }
  which(vapply(seq_along(log_par), function(i) {
    min(largest_change(i, -1), largest_change(i, 1)) < 0.005
  }, logical(1)))
}

# TRUE if a Newton step from `log_par` would raise the log-likelihood by no more
# than 0.005 and every parameter matters there
at_maximum <- function(loglike, log_par) {
  info <- algebraic.mle::numerical_fim(loglike, log_par)
  if (is.null(info)) return(FALSE)
  factor <- tryCatch(chol(info), error = function(e) NULL)
  if (is.null(factor)) return(FALSE)
  slope <- backsolve(factor, log_scale_score(loglike)(log_par), transpose = TRUE)
  isTRUE(sum(slope^2) / 2 <= 0.005) &&
    length(flat_parameters(loglike, log_par)) == 0L
}

# Log density of a Weibull lifetime. stats::dweibull() overflows to NaN when the
# shape is large and t is above the scale, which a search can reach.
weibull_log_density <- function(t, shape, scale) {
  x <- log(t) - log(scale)
  tilt <- if (shape == 1) 0 else (shape - 1) * x
  log(shape) - log(scale) + tilt - exp(shape * x)
}

# Typical size of the observed times, for starting values in the units of the data
typical_time <- function(t) {
  size <- mean(t, na.rm = TRUE)
  if (isTRUE(size > 0) && is.finite(size)) size else 1
}

# Starting values for Weibull components, interleaved: the best fit with all
# components equal, then with the scales spread out
weibull_start <- function(neg_ll, m, t) {
  unit <- typical_time(t)
  equal <- function(z) c(exp(z[1]), unit * exp(z[2]))
  start <- neg_ll(rep(equal(c(0, 0)), m))
  z <- keep_warnings(
    stats::optim(c(0, 0), function(z) neg_ll(rep(equal(z), m)) - start - 1,
                 control = list(reltol = 1e-6))$par)$value
  if (is.null(z)) z <- c(0, 0)
  as.numeric(rbind(equal(z)[1], spread_out(equal(z)[2], m)))
}

# Re-express an MLE of z, where theta = init * exp(z), as an MLE of theta. At a
# maximum the score is zero, so the delta method is exact for the observed
# information: with D = diag(theta), vcov = D V D and info = D^-1 I D^-1.
from_log_scale <- function(fit, init) {
  theta <- init * exp(fit$theta.hat)
  scale <- outer(theta, theta)
  fit$theta.hat <- theta
  if (!is.null(fit$sigma)) fit$sigma <- fit$sigma * scale
  if (!is.null(fit$info)) fit$info <- fit$info / scale
  fit$sol <- fit$solver_info$diagnostics <- NULL  # in terms of z
  fit
}


# Observation type of each row. A row that a likelihood cannot use is an error:
# skipping it would change the answer without a sign.
observation_types <- function(df, omega, allowed) {
  if (!(omega %in% names(df))) {
    stop(sprintf("data has no observation type column '%s'", omega))
  }
  types <- as.character(df[[omega]])
  unknown <- setdiff(types, allowed)
  if (length(unknown) > 0L) {
    stop(sprintf("unsupported observation type '%s': expected %s", unknown[1],
                 paste(allowed, collapse = ", ")))
  }
  types
}
