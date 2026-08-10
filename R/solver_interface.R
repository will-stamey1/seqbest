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

.seqbest_source_dir <- local({
  src <- NULL
  frame1 <- tryCatch(sys.frame(1), error = function(e) NULL)
  if (!is.null(frame1) && exists("ofile", envir = frame1, inherits = FALSE)) {
    ofile <- get("ofile", envir = frame1, inherits = FALSE)
    if (is.character(ofile) && length(ofile) == 1L && nzchar(ofile)) {
      src <- dirname(normalizePath(ofile, winslash = "/", mustWork = FALSE))
    }
  }
  src
})

find_seqbest_root <- function(start_dir = getwd()) {
  current <- normalizePath(start_dir, winslash = "/", mustWork = FALSE)
  seen <- character(0)

  repeat {
    if (current %in% seen) {
      return(NULL)
    }
    seen <- c(seen, current)

    desc <- file.path(current, "DESCRIPTION")
    src_cpp <- file.path(current, "src", "solver.cpp")
    if (file.exists(desc) && file.exists(src_cpp)) {
      return(current)
    }

    parent <- dirname(current)
    if (identical(parent, current)) {
      return(NULL)
    }
    current <- parent
  }
}

resolve_solver_cpp_path <- function() {
  candidates <- c(
    file.path(getwd(), "src", "solver.cpp"),
    if (!is.null(.seqbest_source_dir)) {
      file.path(dirname(.seqbest_source_dir), "src", "solver.cpp")
    } else {
      NULL
    },
    {
      root <- find_seqbest_root(getwd())
      if (!is.null(root)) file.path(root, "src", "solver.cpp") else NULL
    },
    {
      if (!is.null(.seqbest_source_dir)) {
        root <- find_seqbest_root(.seqbest_source_dir)
        if (!is.null(root)) file.path(root, "src", "solver.cpp") else NULL
      } else {
        NULL
      }
    },
    system.file("src", "solver.cpp", package = "seqbest")
  )

  candidates <- unique(Filter(function(p) is.character(p) && length(p) == 1L && nzchar(p), candidates))
  existing <- Filter(file.exists, candidates)

  if (length(existing) == 0L) {
    stop(
      sprintf(
        "Could not locate solver.cpp. Tried: %s",
        paste(candidates, collapse = "; ")
      )
    )
  }

  normalizePath(existing[[1]], winslash = "/", mustWork = TRUE)
}

safe_log_pnorm_r <- function(x) {
  log(pmax(stats::pnorm(x), 1e-300))
}

safe_log_dnorm_r <- function(x) {
  log(pmax(stats::dnorm(x), 1e-300))
}

population_variance_r <- function(values) {
  values <- as.numeric(values)
  if (length(values) < 2L) {
    return(1.0)
  }

  mean((values - mean(values))^2)
}

hs_stats_r <- function(first_samps, K) {
  samp_vars <- rep(1.0, K)
  samp_ps <- rep(1.0 / K, K)

  if (length(first_samps)) {
    m <- min(length(first_samps), K)
    for (i in seq_len(m)) {
      samp_vars[[i]] <- population_variance_r(first_samps[[i]])
    }
  }

  list(samp_vars = samp_vars, samp_ps = samp_ps)
}

beta_integrand_r <- function(t, h1, h2, d1, d2, K, psi1, psi2) {
  if (h1 <= 0 || h2 <= 0 || d1 <= 0 || d2 <= 0) {
    return(0)
  }

  mu1 <- -h1 * d1 * (psi2 - psi1) / psi2
  mu2 <- 2 * h1 * d1 * (1 / d2 - 1)
  sd2 <- h1 * d1 / (h2 * d2)

  if (!is.finite(sd2) || sd2 <= 0) {
    return(0)
  }

  log_val <- (K - 1) * safe_log_pnorm_r(t - mu1) +
    safe_log_pnorm_r((t - mu2) / sd2) +
    safe_log_dnorm_r(t)

  exp(log_val)
}

alpha_integrand_r <- function(t, h1, h2, d1, d2, K) {
  if (h1 <= 0 || h2 <= 0 || d1 <= 0 || d2 <= 0) {
    return(0)
  }

  mu3 <- 2 * h1 * d1 / d2
  sd2 <- h1 * d1 / (h2 * d2)

  if (!is.finite(sd2) || sd2 <= 0) {
    return(0)
  }

  log_val <- (K - 1) * safe_log_pnorm_r(t) +
    safe_log_pnorm_r((t - mu3) / sd2) +
    safe_log_dnorm_r(t)

  exp(log_val)
}

integrate_to_infinity_r <- function(integrand, lower, n_steps = 4000L) {
  eps <- 1e-8
  upper_u <- 1 - eps
  h <- upper_u / n_steps

  u0 <- ((seq_len(n_steps) - 1L) * h)
  u1 <- (seq_len(n_steps) * h)
  t0 <- lower + u0 / (1 - u0)
  t1 <- lower + u1 / (1 - u1)
  jac0 <- 1 / ((1 - u0)^2)
  jac1 <- 1 / ((1 - u1)^2)
  f0 <- vapply(t0, integrand, numeric(1)) * jac0
  f1 <- vapply(t1, integrand, numeric(1)) * jac1

  sum(0.5 * (f0 + f1) * h)
}

objective_r <- function(h1, h2, d1, d2, samp_vars, samp_ps) {
  sum_vars <- sum(samp_vars)
  weighted_mean <- sum(samp_vars * samp_ps)

  (h1^2 * d1^2 * sum_vars) + (h2^2 * d2^2 * weighted_mean)
}

hs_eval_r <- function(hd, samp_vars, samp_ps, psi1, psi2, K, alpha, beta) {
  if (length(hd) != 4L) {
    stop("hd must contain exactly 4 parameters: h1, h2, d1, d2")
  }

  h1 <- hd[[1]]
  h2 <- hd[[2]]
  d1 <- hd[[3]]
  d2 <- hd[[4]]

  loss <- objective_r(h1, h2, d1, d2, samp_vars, samp_ps)

  beta_int <- integrate_to_infinity_r(
    function(t) beta_integrand_r(t, h1, h2, d1, d2, K, psi1, psi2),
    h1 * (1 - d1)
  )

  alpha_int <- integrate_to_infinity_r(
    function(t) alpha_integrand_r(t, h1, h2, d1, d2, K),
    h1
  )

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
                    engine = c("r", "cpp"), ...) {
  engine <- match.arg(engine)

  if (!requireNamespace("nloptr", quietly = TRUE)) {
    stop("Package 'nloptr' is required for SLSQP-style constrained optimization.")
  }

  if (identical(engine, "cpp") && !exists("cpp_hs_eval", mode = "function")) {
    Rcpp::sourceCpp(resolve_solver_cpp_path())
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

  stats <- if (identical(engine, "cpp")) {
    cpp_hs_stats(first_samps, K)
  } else {
    hs_stats_r(first_samps, K)
  }
  samp_vars <- as.numeric(stats$samp_vars)
  samp_ps <- as.numeric(stats$samp_ps)

  eval_hd <- function(x) {
    if (identical(engine, "cpp")) {
      cpp_hs_eval(x, samp_vars, samp_ps, psi1, psi2, K, alpha, beta)
    } else {
      hs_eval_r(x, samp_vars, samp_ps, psi1, psi2, K, alpha, beta)
    }
  }

  x0 <- c(
    max(hd_start[1], 1e-6),
    max(hd_start[2], 1e-6),
    min(max(hd_start[3], 6), 18),
    min(max(hd_start[4], 1), 18)
  )

  eval_f <- function(x) {
    out <- eval_hd(x)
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
    out <- eval_hd(x)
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
        method = sprintf("%s_solver", engine),
        status = "computed"
      ),
      result
    ),
    class = "seqbest_solver"
  )
}
