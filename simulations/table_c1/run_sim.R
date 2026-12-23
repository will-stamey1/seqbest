# One cluster task of the Table C.1 replication.
#
# Usage: Rscript run_sim.R <task_id> <n_tasks> [n_rep] [chunk_size]
#   task_id     1..n_tasks (under UGE this is $SGE_TASK_ID)
#   n_tasks     total number of array tasks (e.g. 50)
#   n_rep       replicates per condition and scenario (paper: 10000)
#   chunk_size  replicates per work unit (default 100)
#
# The work is cut into units of chunk_size replicates of one condition and
# scenario. Units are dealt out round-robin, so every task gets a mix of
# cheap and expensive conditions. Each finished unit is saved at once to
# results/, and units already saved are skipped, so a task that hits its
# time limit can simply be resubmitted. Every replicate has its own seed
# (derived from condition, scenario and replicate number), so results do not
# depend on how the work is split.

suppressPackageStartupMessages(library(seqbest))

args <- commandArgs(trailingOnly = TRUE)
task_id    <- as.integer(args[1])
n_tasks    <- as.integer(args[2])
n_rep      <- if (length(args) >= 3) as.integer(args[3]) else 10000L
chunk_size <- if (length(args) >= 4) as.integer(args[4]) else 100L
stopifnot(!is.na(task_id), !is.na(n_tasks), task_id >= 1, task_id <= n_tasks)

# Design settings shared by every condition (Table C.1).
alpha <- 0.05
beta  <- 0.2
mu0   <- 0
n0    <- 30L
m0    <- 30L
batch_phase1 <- 1L  # new observations per active arm per round (fully sequential)
batch_phase2 <- 1L  # new observations per round in phase 2

here <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
source(file.path(here, "conditions.R"))
out_dir <- file.path(here, "results")
dir.create(out_dir, showWarnings = FALSE)

scenarios <- c("theta0", "thetaLFC")
units <- expand.grid(
  chunk = seq_len(ceiling(n_rep / chunk_size)),
  scenario = scenarios,
  cond = table_c1$cond,
  stringsAsFactors = FALSE
)
units$unit <- seq_len(nrow(units))
my_units <- units[(units$unit - 1L) %% n_tasks == task_id - 1L, ]

one_trial <- function(row, scenario, seed) {
  set.seed(seed)
  mu <- true_means(row, scenario, mu0)
  sdv <- true_sds(row)
  arms <- names(mu)
  draw <- function(a, n) {
    data.frame(
      arm = rep(a, each = n),
      outcome = stats::rnorm(n * length(a), rep(mu[a], each = n), rep(sdv[a], each = n)),
      stringsAsFactors = FALSE
    )
  }
  sampler <- function(state, a, round) draw(a, if (identical(state$phase, "phase2")) batch_phase2 else batch_phase1)

  t0 <- proc.time()[["elapsed"]]
  res <- tryCatch({
    st <- seqbest_start(draw(arms, n0), alpha = alpha, beta = beta,
                        psi1 = row$psi1, psi2 = row$psi2, mu0 = mu0, n0 = n0, m0 = m0)
    st <- seqbest_run(st, sampler, max_rounds = 1e6)
    s <- summary(st)
    n1 <- s$n1
    list(
      n1 = n1[1], n2 = n1[2], n3 = if (row$K >= 3) n1[3] else NA_integer_,
      m = sum(s$n2),
      selected = st$selected,
      reject = identical(st$decision$recommendation, "reject_null"),
      reason = st$decision$reason,
      h1 = st$params$h1, h2 = st$params$h2, d1 = st$params$d1, d2 = st$params$d2,
      achieved_alpha = st$fit$achieved_alpha, achieved_beta = st$fit$achieved_beta,
      converged = st$fit$converged, error = ""
    )
  }, error = function(e) {
    list(n1 = NA, n2 = NA, n3 = NA, m = NA, selected = NA, reject = NA, reason = NA,
         h1 = NA, h2 = NA, d1 = NA, d2 = NA, achieved_alpha = NA, achieved_beta = NA,
         converged = NA, error = conditionMessage(e))
  })
  res$seconds <- proc.time()[["elapsed"]] - t0
  res
}

for (i in seq_len(nrow(my_units))) {
  u <- my_units[i, ]
  out_file <- file.path(out_dir, sprintf("cond%02d_%s_chunk%03d.rds", u$cond, u$scenario, u$chunk))
  if (file.exists(out_file)) next

  row <- table_c1[table_c1$cond == u$cond, ]
  reps <- seq((u$chunk - 1L) * chunk_size + 1L, min(u$chunk * chunk_size, n_rep))
  scen_id <- match(u$scenario, scenarios)
  rows <- lapply(reps, function(r) {
    seed <- 1000000L * u$cond + 100000L * scen_id + r
    c(list(cond = u$cond, scenario = u$scenario, rep = r, seed = seed), one_trial(row, u$scenario, seed))
  })
  df <- do.call(rbind, lapply(rows, as.data.frame, stringsAsFactors = FALSE))

  tmp <- paste0(out_file, ".tmp")
  saveRDS(df, tmp)
  file.rename(tmp, out_file)  # only complete units appear under their final name
  cat(sprintf("[task %d] %s: unit %d of %d done (cond %d, %s, reps %d-%d), %.1f s\n",
              task_id, format(Sys.time(), "%H:%M:%S"), i, nrow(my_units),
              u$cond, u$scenario, min(reps), max(reps), sum(df$seconds)))
}
cat(sprintf("[task %d] finished\n", task_id))
