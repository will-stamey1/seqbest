#' Fit the h and d parameters
#'
#' @param data A data object containing the observed outcomes and treatment data.
#' @param psi1 Numeric value for the first treatment parameter.
#' @param psi2 Numeric value for the second treatment parameter.
#' @param K Number of treatment arms.
#' @param alpha The alpha-level constraint.
#' @param beta The beta-level constraint.
#' @param tol Numerical tolerance for the solver.
#' @param hd_start Initial values for h1, h2, d1, d2.
#' @param d1_bounds,d2_bounds Lower and upper limits for d1 and d2. The
#'   default lower limit of 1 keeps the critical values mu0 + psi2 / d at or
#'   below mu0 + psi2. d1 is capped at 20 because the Eq. 10 loss keeps
#'   decreasing (very slowly) as d1 grows, so without a cap the optimizer
#'   drifts toward d1 = Inf, h1 = 0 and never converges.
#' @param ... Additional arguments passed to the solver.
#' @return An object of class "seqbest_solver".

safe_log_pnorm_r <- function(x) {
  log(pmax(stats::pnorm(x), 1e-300))
}

safe_log_dnorm_r <- function(x) {
  log(pmax(stats::dnorm(x), 1e-300))
}

sample_variance_r <- function(values) {
  values <- as.numeric(values)
  if (length(values) < 2L) {
    return(1.0)
  }

  stats::var(values)
}

hs_stats_r <- function(first_samps, K) {
  samp_vars <- rep(1.0, K)
  # With no pilot, all means are equal, which gives p_i = 1/K below.
  samp_means <- rep(0.0, K)

  if (length(first_samps)) {
    m <- min(length(first_samps), K)
    for (i in seq_len(m)) {
      samp_vars[[i]] <- sample_variance_r(first_samps[[i]])
      samp_means[[i]] <- mean(as.numeric(first_samps[[i]]))
    }
  }

  list(samp_vars = samp_vars, samp_means = samp_means)
}

#' Estimated probability that each arm is selected at the end of phase I
#'
#' Plug-in estimate for p_i in Eq. 10: treat the pilot means as the true
#' means and use the fact that every phase-I weighted mean has the same
#' standard deviation tau = psi2 / (d1 h1). Then
#'   p_i = P(Xbar_i is largest) = integral of phi(z) * prod_{j != i} Phi(z + (m_i - m_j) / tau) dz.
#'
#' @param means Pilot sample means, one per arm.
#' @param tau Standard deviation of each phase-I weighted mean.
#' @return Numeric vector of selection probabilities summing to 1.
#' @keywords internal
selection_probs_r <- function(means, tau) {
  K <- length(means)
  p <- vapply(seq_len(K), function(i) {
    integrand <- function(z) {
      out <- stats::dnorm(z)
      for (j in seq_len(K)[-i]) {
        out <- out * stats::pnorm(z + (means[i] - means[j]) / tau)
      }
      out
    }
    stats::integrate(integrand, -Inf, Inf)$value
  }, numeric(1))

  p / sum(p)
}

beta_integrand_r <- function(t, h1, h2, d1, d2, K, psi1, psi2) {
  if (h1 <= 0 || h2 <= 0 || d1 <= 0 || d2 <= 0) {
    return(rep(0, length(t)))
  }

  mu1 <- -h1 * d1 * (psi2 - psi1) / psi2
  mu2 <- 2 * h1 * d1 * (1 / d2 - 1)
  sd2 <- h1 * d1 / (h2 * d2)

  if (!is.finite(sd2) || sd2 <= 0) {
    return(rep(0, length(t)))
  }

  log_val <- (K - 1) * safe_log_pnorm_r(t - mu1) +
    safe_log_pnorm_r((t - mu2) / sd2) +
    safe_log_dnorm_r(t)

  exp(log_val)
}

alpha_integrand_r <- function(t, h1, h2, d1, d2, K) {
  if (h1 <= 0 || h2 <= 0 || d1 <= 0 || d2 <= 0) {
    return(rep(0, length(t)))
  }

  mu3 <- 2 * h1 * d1 / d2
  sd2 <- h1 * d1 / (h2 * d2)

  if (!is.finite(sd2) || sd2 <= 0) {
    return(rep(0, length(t)))
  }

  log_val <- (K - 1) * safe_log_pnorm_r(t) +
    safe_log_pnorm_r((t - mu3) / sd2) +
    safe_log_dnorm_r(t)

  exp(log_val)
}

integrate_to_infinity_r <- function(integrand, lower) {
  # Adaptive quadrature. The tight tolerance keeps the finite-difference
  # gradients in fit_h_d() stable.
  stats::integrate(integrand, lower, Inf, rel.tol = 1e-10, subdivisions = 200L)$value
}

objective_r <- function(h1, h2, d1, d2, samp_vars, samp_means, psi2) {
  sum_vars <- sum(samp_vars)
  # Eq. 10: weight each arm's phase-II cost by its estimated selection probability.
  samp_ps <- selection_probs_r(samp_means, tau = psi2 / (h1 * d1))
  weighted_sum <- sum(samp_vars * samp_ps)

  # Eq. 10 without the 1/K on the phase-II term (a typo in the paper; Eq. 9 has none):
  # f = d1^2 h1^2 sum_i s_i^2 + d2^2 h2^2 sum_i p_i s_i^2
  (h1^2 * d1^2 * sum_vars) + (h2^2 * d2^2 * weighted_sum)
}

# The two integrals in Theorem 1 (Eq. 1 and Eq. 2), without the loss.
constraint_integrals_r <- function(hd, psi1, psi2, K) {
  h1 <- hd[[1]]
  h2 <- hd[[2]]
  d1 <- hd[[3]]
  d2 <- hd[[4]]

  beta_int <- integrate_to_infinity_r(
    function(t) beta_integrand_r(t, h1, h2, d1, d2, K, psi1, psi2),
    h1 * (1 - d1)
  )

  alpha_int <- integrate_to_infinity_r(
    function(t) alpha_integrand_r(t, h1, h2, d1, d2, K),
    h1
  )

  c(beta_int = beta_int, alpha_int = alpha_int)
}

hs_eval_r <- function(hd, samp_vars, samp_means, psi1, psi2, K, alpha, beta) {
  if (length(hd) != 4L) {
    stop("hd must contain exactly 4 parameters: h1, h2, d1, d2")
  }

  loss <- objective_r(hd[[1]], hd[[2]], hd[[3]], hd[[4]], samp_vars, samp_means, psi2)
  ints <- constraint_integrals_r(hd, psi1, psi2, K)
  beta_int <- ints[["beta_int"]]
  alpha_int <- ints[["alpha_int"]]

  beta_eq <- beta_int - (1 - beta)
  alpha_eq <- K * alpha_int - alpha

  list(
    loss = loss,
    beta_eq = beta_eq,
    alpha_eq = alpha_eq,
    alphaback = K * alpha_int,
    betaback = 1 - beta_int
  )
}

fit_h_d <- function(data, psi1 = 0, psi2 = 0.1, K = NULL,
                    alpha = 0.05, beta = 0.2, tol = 1e-8,
                    hd_start = c(0.1, 0.1, 2, 2),
                    d1_bounds = c(1, 20), d2_bounds = c(1, Inf), ...) {
  if (!requireNamespace("nloptr", quietly = TRUE)) {
    stop("Package 'nloptr' is required for SLSQP-style constrained optimization.")
  }

  if (is.null(K)) {
    if (is.data.frame(data)) {
      K <- length(unique(data$arm))
    } else if (is.list(data)) {
      K <- length(data)
    } else {
      K <- 2
    }
  }

  if (is.data.frame(data)) {
    if (!all(c("arm", "outcome") %in% names(data))) {
      stop("data must contain 'arm' and 'outcome' columns")
    }

    first_samps <- split(data$outcome, data$arm)
    first_samps <- lapply(first_samps, as.numeric)
  } else if (is.list(data)) {
    first_samps <- lapply(data, as.numeric)
  } else {
    stop("data must be a data frame or a list of numeric vectors")
  }

  stats <- hs_stats_r(first_samps, K)
  samp_vars <- as.numeric(stats$samp_vars)
  samp_means <- as.numeric(stats$samp_means)

  eval_hd <- function(x) {
    hs_eval_r(x, samp_vars, samp_means, psi1, psi2, K, alpha, beta)
  }

  x0 <- c(
    max(hd_start[1], 1e-6),
    max(hd_start[2], 1e-6),
    min(max(hd_start[3], d1_bounds[1]), d1_bounds[2]),
    min(max(hd_start[4], d2_bounds[1]), d2_bounds[2])
  )

  # Objective only (no integrals), so the 8 finite-difference calls per step are cheap.
  eval_f <- function(x) {
    objective_r(x[1], x[2], x[3], x[4], samp_vars, samp_means, psi2)
  }

  eval_grad_f <- function(x) {
    eps <- 1e-6
    grad <- numeric(length(x))
    for (i in seq_along(x)) {
      xp <- x
      xm <- x
      xp[i] <- xp[i] + eps
      xm[i] <- xm[i] - eps
      fp <- eval_f(xp)
      fm <- eval_f(xm)
      grad[i] <- (fp - fm) / (2 * eps)
    }
    grad
  }

  # Constraints only (no loss): Eq. 1 = 1 - beta and Eq. 2 = alpha.
  eval_g_eq <- function(x) {
    ints <- constraint_integrals_r(x, psi1, psi2, K)
    c(ints[["beta_int"]] - (1 - beta), K * ints[["alpha_int"]] - alpha)
  }

  eval_jac_g_eq <- function(x) {
    eps <- 1e-6
    jac <- matrix(0, nrow = 2L, ncol = length(x))
    for (j in seq_along(x)) {
      xp <- x
      xm <- x
      xp[j] <- xp[j] + eps
      xm[j] <- xm[j] - eps
      gp <- eval_g_eq(xp)
      gm <- eval_g_eq(xm)
      jac[, j] <- (gp - gm) / (2 * eps)
    }
    jac
  }

  sol <- nloptr::nloptr(
    x0 = x0,
    eval_f = eval_f,
    eval_grad_f = eval_grad_f,
    eval_g_eq = eval_g_eq,
    eval_jac_g_eq = eval_jac_g_eq,
    lb = c(1e-6, 1e-6, d1_bounds[1], d2_bounds[1]),
    ub = c(Inf, Inf, d1_bounds[2], d2_bounds[2]),
    opts = list(
      algorithm = "NLOPT_LD_SLSQP",
      xtol_rel = tol,
      maxeval = 500
    )
  )

  final <- eval_hd(sol$solution)

  result <- list(
    h1 = sol$solution[1],
    h2 = sol$solution[2],
    d1 = sol$solution[3],
    d2 = sol$solution[4],
    solve_loss = as.numeric(final$loss),
    alphaback = as.numeric(final$alphaback),
    betaback = as.numeric(final$betaback),
    error = if (is.null(sol$status) || sol$status < 0) 1 else 0,
    error_message = if (is.null(sol$message)) "" else as.character(sol$message)
  )

  structure(
    c(
      list(
        data = data,
        method = "r_solver",
        status = "computed"
      ),
      result
    ),
    class = "seqbest_solver"
  )
}
