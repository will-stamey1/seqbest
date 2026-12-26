#' Helper for null-coalescing
#'
#' @noRd
"%||%" <- function(x, y) {
  if (is.null(x)) y else x
}

#' Check and standardise a batch of observations
#'
#' Accepts a data frame or list with columns arm and outcome, and optionally
#' batch_id. Stops on any other column, on missing arm labels, on missing or
#' non-finite outcomes, and (when known_arms is given) on arms that are not
#' already in the experiment.
#'
#' @param batch A data frame or list of new observations.
#' @param known_arms Arm names already in the state, or NULL to skip that check.
#' @param what Name of the argument, used in error messages.
#' @return The batch as a data frame, with arm as character.
#' @noRd
check_batch <- function(batch, known_arms = NULL, what = "new_batch") {
  if (!is.list(batch)) {
    stop(sprintf("%s must be a data frame or list", what))
  }

  extra <- setdiff(names(batch), c("arm", "outcome", "batch_id"))
  if (length(extra)) {
    stop(sprintf(
      "%s has unexpected column(s): %s. Allowed columns are arm, outcome and batch_id.",
      what, paste(extra, collapse = ", ")
    ))
  }
  if (!all(c("arm", "outcome") %in% names(batch))) {
    stop(sprintf("%s must contain 'arm' and 'outcome' columns", what))
  }

  if (!is.data.frame(batch)) {
    batch <- data.frame(
      batch_id = batch$batch_id %||% 1,
      arm = batch$arm,
      outcome = batch$outcome,
      stringsAsFactors = FALSE
    )
  }
  if (nrow(batch) == 0L) {
    stop(sprintf("%s must contain at least one row", what))
  }

  batch$arm <- as.character(batch$arm)
  if (anyNA(batch$arm) || !all(nzchar(batch$arm))) {
    stop(sprintf("%s has missing arm labels", what))
  }

  # An all-NA column arrives as logical, so report it as missing, not non-numeric.
  if (!is.numeric(batch$outcome) && !all(is.na(batch$outcome))) {
    stop(sprintf("%s: outcome must be numeric", what))
  }
  bad <- which(!is.finite(as.numeric(batch$outcome)))
  if (length(bad)) {
    stop(sprintf(
      "%s has %d missing or non-finite outcome(s) (rows %s); remove or fix them first",
      what, length(bad), paste(utils::head(bad, 5), collapse = ", ")
    ))
  }

  if (!is.null(known_arms)) {
    unknown <- setdiff(unique(batch$arm), known_arms)
    if (length(unknown)) {
      stop(sprintf(
        "%s has arm(s) that are not in the experiment: %s. The arms are set by initial_data in seqbest_start(): %s",
        what, paste(unknown, collapse = ", "), paste(known_arms, collapse = ", ")
      ))
    }
  }

  batch
}
#' Start a sequential best-treatment experiment
#'
#' Checks the pilot data, fits the design constants h1, h2, d1 and d2 with
#' fit_h_d(), and returns the state that seqbest_add() and seqbest_run() work
#' on.
#'
#' The design weights every arm's expected phase 2 cost equally (1/K), not by
#' selection probabilities estimated from the pilot as in Eq. 10 of the paper.
#' This keeps the design stable from one pilot to the next.
#'
#' @param initial_data Pilot data: a data frame (or list) with columns arm and
#'   outcome, and optionally batch_id. It must contain at least n0
#'   observations for every arm, and it fixes the set of arms. The first n0
#'   of each arm form the pilot.
#' @param alpha Type I error target used by the solver and decision rule.
#' @param beta Type II error target used by the solver and decision rule.
#' @param psi1 First effect-size margin used by the solver and decision rule.
#' @param psi2 Second effect-size margin used by the solver and decision rule.
#' @param mu0 Baseline mean that treatment arms are compared against.
#' @param n0 Phase-I pilot size per arm (paper default 30; use more for
#'   clearly non-normal outcomes).
#' @param m0 Phase-II pilot size: the selected arm gets at least m0 new
#'   observations in phase 2 before its stopping rule is checked (paper
#'   default 30; use more for clearly non-normal outcomes).
#' @return A seqbest_state object with these fields:
#'   \describe{
#'     \item{params}{alpha, beta, psi1, psi2, mu0, n0, m0 and the fitted h1, h2, d1, d2.}
#'     \item{fit}{The achieved alpha and beta, and converged: TRUE if both are
#'       within 0.001 of their targets and the solver reported no failure.
#'       Otherwise seqbest_start() gives a warning.}
#'     \item{data}{Every observation, one row each: batch_id, phase, arm, outcome.}
#'     \item{phase}{"phase1", "phase2" or "done".}
#'     \item{stopped}{Named logical, TRUE for arms that met the phase-1 stopping rule.}
#'     \item{selected}{The arm chosen at the end of phase 1 (NA before that).}
#'     \item{next_arms}{The arms to sample next; empty once done. See next_arms().}
#'     \item{decision}{NULL until done, then the recommendation and the numbers behind it.}
#'     \item{message}{A one-line description of where the procedure stands.}
#'   }
#' @examples
#' set.seed(1)
#' pilot <- data.frame(
#'   arm = rep(c("A", "B", "C"), each = 30),
#'   outcome = rnorm(90, mean = rep(c(0, 0.1, 0.6), each = 30), sd = 2)
#' )
#' state <- seqbest_start(pilot, psi1 = 0, psi2 = 0.5, mu0 = 0)
#' state
#' @export
seqbest_start <- function(initial_data,
                          alpha = 0.05,
                          beta = 0.2,
                          psi1 = 0,
                          psi2 = 0.1,
                          mu0 = 0,
                          n0 = 30L,
                          m0 = 30L) {
  if (missing(initial_data) || is.null(initial_data)) {
    stop("initial_data is required: the pilot data with at least n0 observations per arm")
  }

  for (nm in c("alpha", "beta", "psi1", "psi2", "mu0")) {
    val <- get(nm)
    if (!is.numeric(val) || length(val) != 1L || is.na(val)) {
      stop(sprintf("%s must be a single non-missing numeric value", nm))
    }
  }

  if (alpha <= 0 || alpha >= 1) {
    stop("alpha must be in (0, 1)")
  }

  if (beta <= 0 || beta >= 1) {
    stop("beta must be in (0, 1)")
  }

  if (psi1 < 0 || psi2 <= psi1) {
    stop("psi1 and psi2 must satisfy 0 <= psi1 < psi2")
  }

  for (nm in c("n0", "m0")) {
    val <- get(nm)
    if (!is.numeric(val) || length(val) != 1L || is.na(val) || val < 2) {
      stop(sprintf("%s must be a single number >= 2", nm))
    }
  }

  initial_data <- check_batch(initial_data, what = "initial_data")

  # Every arm needs a full pilot of n0 observations.
  arm_counts <- table(initial_data$arm)
  too_small <- arm_counts[arm_counts < n0]
  if (length(too_small)) {
    stop(sprintf(
      "initial_data needs at least n0 = %d observations per arm; too few for: %s",
      as.integer(n0),
      paste(sprintf("%s (%d)", names(too_small), as.integer(too_small)), collapse = ", ")
    ))
  }

  solver_fit <- fit_h_d(
    data = initial_data,
    psi1 = psi1,
    psi2 = psi2,
    alpha = alpha,
    beta = beta
  )
  converged <- check_fit(solver_fit, alpha, beta)

  arms <- unique(initial_data$arm)

  state <- structure(
    list(
      params = list(
        alpha = as.numeric(alpha),
        beta = as.numeric(beta),
        psi1 = as.numeric(psi1),
        psi2 = as.numeric(psi2),
        mu0 = as.numeric(mu0),
        n0 = as.integer(n0),
        m0 = as.integer(m0),
        h1 = as.numeric(solver_fit$h1),
        h2 = as.numeric(solver_fit$h2),
        d1 = as.numeric(solver_fit$d1),
        d2 = as.numeric(solver_fit$d2)
      ),
      fit = list(
        achieved_alpha = as.numeric(solver_fit$alphaback),
        achieved_beta = as.numeric(solver_fit$betaback),
        converged = converged,
        message = as.character(solver_fit$error_message %||% "")
      ),
      data = data.frame(
        batch_id = integer(0),
        phase = character(0),
        arm = character(0),
        outcome = numeric(0),
        stringsAsFactors = FALSE
      ),
      phase = "phase1",
      stopped = stats::setNames(rep(FALSE, length(arms)), arms),
      selected = NA_character_,
      next_arms = arms,
      decision = NULL,
      message = "Pilot loaded. Call seqbest_add(state) to check whether it is already enough."
    ),
    class = "seqbest_state"
  )

  add_rows(state, initial_data)
}

#' Warn if the fitted design misses its error targets
#'
#' @param fit Result of fit_h_d().
#' @param alpha,beta The targets.
#' @param tol Largest miss allowed on either target.
#' @return TRUE if the solver reported no failure and both targets are met.
#' @noRd
check_fit <- function(fit, alpha, beta, tol = 0.001) {
  problems <- c(
    if (!isTRUE(abs(fit$alphaback - alpha) <= tol)) {
      sprintf("The fitted design has type I error %.3g, but the target is %.3g.", fit$alphaback, alpha)
    },
    if (!isTRUE(abs(fit$betaback - beta) <= tol)) {
      sprintf("The fitted design has power %.3g, but the target is %.3g.", 1 - fit$betaback, 1 - beta)
    },
    if (!identical(as.numeric(fit$error), 0)) {
      sprintf("The solver reported a failure: %s", fit$error_message)
    }
  )
  if (length(problems)) {
    warning(paste(problems, collapse = " "), call. = FALSE)
  }
  length(problems) == 0L
}

#' Append checked observations to state$data, tagged with the current phase
#' @noRd
add_rows <- function(state, batch) {
  batch_id <- if ("batch_id" %in% names(batch)) {
    batch$batch_id
  } else {
    max(c(0L, state$data$batch_id)) + 1L
  }
  state$data <- rbind(state$data, data.frame(
    batch_id = batch_id,
    phase = state$phase,
    arm = batch$arm,
    outcome = as.numeric(batch$outcome),
    stringsAsFactors = FALSE
  ))
  state
}

#' Outcomes for one arm in one phase
#' @noRd
arm_outcomes <- function(state, arm, phase = "phase1") {
  d <- state$data
  d$outcome[d$arm == arm & d$phase == phase]
}

#' Arms to sample next
#'
#' @param state A seqbest_state object.
#' @return Character vector of arm names: the arms still sampling in phase 1,
#'   the selected arm in phase 2, and character(0) once a decision is reached.
#' @examples
#' set.seed(1)
#' pilot <- data.frame(
#'   arm = rep(c("A", "B", "C"), each = 30),
#'   outcome = rnorm(90, mean = rep(c(0, 0.1, 0.6), each = 30), sd = 2)
#' )
#' state <- seqbest_start(pilot, psi1 = 0, psi2 = 0.5, mu0 = 0)
#' next_arms(state)
#' @export
next_arms <- function(state) {
  state$next_arms
}

#' Per-arm summary of a seqbest experiment
#'
#' @param object A seqbest_state object.
#' @param ... Unused.
#' @return A data frame with one row per arm: phase-1 n, mean, weighted mean
#'   and sd; phase-2 n, mean and weighted mean (selected arm only); and status
#'   (sampling, stopped, selected). The weighted means (Eq. 5 and 8) are the
#'   Xbar and Ybar used by the tests; they are NA until their phase has ended.
#' @examples
#' set.seed(1)
#' pilot <- data.frame(
#'   arm = rep(c("A", "B", "C"), each = 30),
#'   outcome = rnorm(90, mean = rep(c(0, 0.1, 0.6), each = 30), sd = 2)
#' )
#' state <- seqbest_start(pilot, psi1 = 0, psi2 = 0.5, mu0 = 0)
#' summary(state)
#' @export
summary.seqbest_state <- function(object, ...) {
  arms <- names(object$stopped)
  sd_or_na <- function(x) if (length(x) > 1L) stats::sd(x) else NA_real_
  mean_or_na <- function(x) if (length(x)) mean(x) else NA_real_

  phase1_over <- !identical(object$phase, "phase1")
  phase2_over <- identical(object$phase, "done") && !is.null(object$decision$ybar)

  rows <- lapply(arms, function(a) {
    x <- arm_outcomes(object, a, "phase1")
    y <- arm_outcomes(object, a, "phase2")
    is_selected <- identical(a, object$selected)
    status <- if (is_selected) {
      "selected"
    } else if (isTRUE(object$stopped[[a]])) {
      "stopped"
    } else {
      "sampling"
    }
    data.frame(
      arm = a,
      n1 = length(x),
      mean1 = mean_or_na(x),
      weighted_mean1 = if (phase1_over) phase1_weighted_mean(object, a) else NA_real_,
      sd1 = sd_or_na(x),
      n2 = length(y),
      mean2 = mean_or_na(y),
      weighted_mean2 = if (phase2_over && is_selected) object$decision$ybar else NA_real_,
      status = status,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

#' Print a seqbest experiment
#'
#' @param x A seqbest_state object.
#' @param digits Significant digits for the numbers shown.
#' @param ... Unused.
#' @export
print.seqbest_state <- function(x, digits = 3, ...) {
  p <- x$params
  f <- function(v) format(signif(v, digits))

  where <- switch(x$phase,
    phase1 = sprintf("phase 1, %d of %d arms stopped", sum(x$stopped), length(x$stopped)),
    phase2 = sprintf("phase 2, sampling arm %s", x$selected),
    done = "done"
  )
  cat("seqbest experiment:", where, "\n")
  cat(sprintf(
    "Design: alpha %s, beta %s, psi1 %s, psi2 %s, mu0 %s, n0 %d, m0 %d\n",
    f(p$alpha), f(p$beta), f(p$psi1), f(p$psi2), f(p$mu0), p$n0, p$m0
  ))
  cat(sprintf(
    "        h1 %s, d1 %s, h2 %s, d2 %s (solver %s)\n\n",
    f(p$h1), f(p$d1), f(p$h2), f(p$d2),
    if (isTRUE(x$fit$converged)) "converged" else "did not converge"
  ))

  tab <- summary(x)
  if (!any(tab$n2 > 0)) {
    tab$n2 <- NULL
    tab$mean2 <- NULL
  }
  for (col in c("weighted_mean1", "weighted_mean2")) {
    if (!is.null(tab[[col]]) && all(is.na(tab[[col]]))) tab[[col]] <- NULL
  }
  num <- vapply(tab, is.double, logical(1))
  tab[num] <- lapply(tab[num], signif, digits = digits)
  print(tab, row.names = FALSE)
  cat("\n", x$message, "\n", sep = "")

  invisible(x)
}
