# n normal outcomes for each named arm in mu
draw_arms <- function(mu, n, sd = 2) {
  data.frame(
    arm = rep(names(mu), each = n),
    outcome = rnorm(n * length(mu), rep(mu, each = n), sd)
  )
}

# One full experiment, sampling one observation per active arm per round
run_trial <- function(seed, mu, psi2 = 0.5, sd = 2) {
  set.seed(seed)
  state <- seqbest_start(draw_arms(mu, 30, sd), psi2 = psi2)
  seqbest_run(state, function(state, arms, round) draw_arms(mu[arms], 1, sd))
}
