#' Simulate one seqbest trial under specified true arm means
#'
#' @param true_means Named numeric vector of true means by arm.
#' @param mu0 Baseline mean under the null.
#' @param alpha Target Type I error level.
#' @param beta Target Type II error level.
#' @param psi1 First effect-size margin.
#' @param psi2 Second effect-size margin.
#' @param outcome_sd Common outcome standard deviation for all arms.
#' @param initial_n_per_arm Initial sample size per arm used for initialization.
#' @param phase1_n_per_arm New samples per active arm per phase-1 round.
#' @param phase2_n_per_batch New samples per batch in phase 2.
#' @param max_phase1_rounds Max phase-1 rounds.
#' @param max_phase2_rounds Max phase-2 rounds.
#' @return A list containing reject_null, state, and optional error_message.
simulate_seqbest_trial <- function(
    true_means,
    mu0 = 0,
    alpha = 0.05,
    beta = 0.2,
    psi1 = 0,
    psi2 = 0.1,
    outcome_sd = 1,
    initial_n_per_arm = 12L,
    phase1_n_per_arm = 4L,
    phase2_n_per_batch = 4L,
    max_phase1_rounds = 1000L,
    max_phase2_rounds = 1000L) {
  if (!is.numeric(true_means) || length(true_means) < 2L) {
    stop("true_means must be a numeric vector with at least 2 arms")
  }

  if (is.null(names(true_means)) || any(names(true_means) == "")) {
    names(true_means) <- paste0("arm", seq_along(true_means))
  }

  arm_names <- names(true_means)

  if (!is.numeric(outcome_sd) || length(outcome_sd) != 1L || is.na(outcome_sd) || outcome_sd <= 0) {
    stop("outcome_sd must be a single positive numeric value")
  }

  make_batch <- function(arms, n_per_arm) {
    do.call(
      rbind,
      lapply(arms, function(a) {
        data.frame(
          arm = rep(a, as.integer(n_per_arm)),
          outcome = stats::rnorm(as.integer(n_per_arm), mean = true_means[[a]], sd = outcome_sd),
          stringsAsFactors = FALSE
        )
      })
    )
  }

  initial_data <- make_batch(arm_names, initial_n_per_arm)

  state <- initialize_experiment(
    initial_data = initial_data,
    alpha = alpha,
    beta = beta,
    psi1 = psi1,
    psi2 = psi2,
    mu0 = mu0
  )

  phase1_sampler <- function(state, active_arms, round) {
    make_batch(active_arms, phase1_n_per_arm)
  }

  phase2_sampler <- function(state, best_arm, round) {
    make_batch(best_arm, phase2_n_per_batch)
  }

  out <- tryCatch(
    run_two_phase_workflow(
      state = state,
      phase1_sampler = phase1_sampler,
      phase1_arm_stopping_rule = phase1_arm_stopping_placeholder,
      phase1_best_arm_test = phase1_best_arm_test_placeholder,
      phase2_sampler = phase2_sampler,
      phase2_stopping_rule = phase2_stopping_placeholder,
      phase2_superiority_test = phase2_superiority_test_placeholder,
      max_phase1_rounds = as.integer(max_phase1_rounds),
      max_phase2_rounds = as.integer(max_phase2_rounds)
    ),
    error = function(e) e
  )

  if (inherits(out, "error")) {
    return(list(reject_null = NA, state = NULL, error_message = conditionMessage(out)))
  }

  reject_null <- identical(out$decision$recommendation, "reject_null")

  list(
    reject_null = reject_null,
    state = out,
    error_message = ""
  )
}

#' Estimate empirical Type I and Type II error rates by simulation
#'
#' @param n_sim Number of simulation replicates per scenario.
#' @param null_means Named numeric vector of true means under the null.
#' @param alt_means Named numeric vector of true means under the alternative.
#' @param mu0 Baseline mean under the null.
#' @param alpha Target Type I error level.
#' @param beta Target Type II error level.
#' @param psi1 First effect-size margin.
#' @param psi2 Second effect-size margin.
#' @param outcome_sd Common outcome standard deviation.
#' @param initial_n_per_arm Initial sample size per arm.
#' @param phase1_n_per_arm New samples per active arm in each phase-1 round.
#' @param phase2_n_per_batch New samples in each phase-2 round.
#' @param max_phase1_rounds Max phase-1 rounds.
#' @param max_phase2_rounds Max phase-2 rounds.
#' @param seed Optional integer seed for reproducibility.
#' @return A list containing scenario-level estimates and replicate details.
simulate_error_rates <- function(
    n_sim = 500L,
    null_means,
    alt_means,
    mu0 = 0,
    alpha = 0.05,
    beta = 0.2,
    psi1 = 0,
    psi2 = 0.1,
    outcome_sd = 1,
    initial_n_per_arm = 12L,
    phase1_n_per_arm = 4L,
    phase2_n_per_batch = 4L,
    max_phase1_rounds = 1000L,
    max_phase2_rounds = 1000L,
    seed = NULL) {
  if (!is.null(seed)) {
    set.seed(seed)
  }

  if (!is.numeric(n_sim) || length(n_sim) != 1L || is.na(n_sim) || n_sim <= 0) {
    stop("n_sim must be a positive integer")
  }
  n_sim <- as.integer(n_sim)

  run_replicates <- function(true_means, scenario_label) {
    reject_vec <- rep(NA, n_sim)
    error_vec <- rep("", n_sim)

    for (i in seq_len(n_sim)) {
      trial <- simulate_seqbest_trial(
        true_means = true_means,
        mu0 = mu0,
        alpha = alpha,
        beta = beta,
        psi1 = psi1,
        psi2 = psi2,
        outcome_sd = outcome_sd,
        initial_n_per_arm = initial_n_per_arm,
        phase1_n_per_arm = phase1_n_per_arm,
        phase2_n_per_batch = phase2_n_per_batch,
        max_phase1_rounds = max_phase1_rounds,
        max_phase2_rounds = max_phase2_rounds
      )

      reject_vec[i] <- trial$reject_null
      error_vec[i] <- trial$error_message %||% ""
    }

    valid <- !is.na(reject_vec)
    n_valid <- sum(valid)
    n_failed <- n_sim - n_valid

    reject_rate <- if (n_valid > 0) mean(reject_vec[valid]) else NA_real_

    list(
      scenario = scenario_label,
      n_sim = n_sim,
      n_valid = n_valid,
      n_failed = n_failed,
      reject_rate = reject_rate,
      decisions = reject_vec,
      errors = error_vec
    )
  }

  null_res <- run_replicates(null_means, "null")
  alt_res <- run_replicates(alt_means, "alternative")

  type1_hat <- null_res$reject_rate
  type2_hat <- if (is.na(alt_res$reject_rate)) NA_real_ else 1 - alt_res$reject_rate
  power_hat <- alt_res$reject_rate

  list(
    config = list(
      n_sim = n_sim,
      mu0 = mu0,
      alpha_target = alpha,
      beta_target = beta,
      psi1 = psi1,
      psi2 = psi2,
      outcome_sd = outcome_sd,
      initial_n_per_arm = initial_n_per_arm,
      phase1_n_per_arm = phase1_n_per_arm,
      phase2_n_per_batch = phase2_n_per_batch,
      max_phase1_rounds = max_phase1_rounds,
      max_phase2_rounds = max_phase2_rounds,
      seed = seed
    ),
    null = null_res,
    alternative = alt_res,
    estimates = list(
      type1_hat = type1_hat,
      type2_hat = type2_hat,
      power_hat = power_hat,
      alpha_target = alpha,
      beta_target = beta
    )
  )
}
