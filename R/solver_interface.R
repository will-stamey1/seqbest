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
#' @param ... Additional arguments passed to the solver.
#' @return An object of class "seqbest_solver".
fit_h_d <- function(data, psi1 = 0, psi2 = 0.1, K = NULL,
                    alpha = 0.05, beta = 0.2, tol = 1e-8,
                    hd_start = c(0.1, 0.1, 2, 2), ...) {
  if (!requireNamespace("nloptr", quietly = TRUE)) {
    stop("Package 'nloptr' is required for SLSQP-style constrained optimization.")
  }

  if (!exists("cpp_hs_eval", mode = "function")) {
    Rcpp::sourceCpp(file.path("src", "solver.cpp"))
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

  stats <- cpp_hs_stats(first_samps, K)
  samp_vars <- as.numeric(stats$samp_vars)
  samp_ps <- as.numeric(stats$samp_ps)

  x0 <- c(
    max(hd_start[1], 1e-6),
    max(hd_start[2], 1e-6),
    min(max(hd_start[3], 6), 18),
    min(max(hd_start[4], 1), 18)
  )

  eval_f <- function(x) {
    out <- cpp_hs_eval(x, samp_vars, samp_ps, psi1, psi2, K, alpha, beta)
    as.numeric(out$loss)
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

  eval_g_eq <- function(x) {
    out <- cpp_hs_eval(x, samp_vars, samp_ps, psi1, psi2, K, alpha, beta)
    c(as.numeric(out$beta_eq), as.numeric(out$alpha_eq))
  }

  eval_jac_g_eq <- function(x) {
    eps <- 1e-6
    base <- eval_g_eq(x)
    jac <- matrix(0, nrow = length(base), ncol = length(x))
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
    lb = c(1e-6, 1e-6, 6, 1),
    ub = c(Inf, Inf, 18, 18),
    opts = list(
      algorithm = "NLOPT_LD_SLSQP",
      xtol_rel = tol,
      maxeval = 500
    )
  )

  final <- cpp_hs_eval(sol$solution, samp_vars, samp_ps, psi1, psi2, K, alpha, beta)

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
        method = "cpp_solver",
        status = "computed"
      ),
      result
    ),
    class = "seqbest_solver"
  )
}
