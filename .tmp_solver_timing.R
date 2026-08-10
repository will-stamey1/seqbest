source("R/solver_interface.R")

data_small <- list(
  arm_a = c(1.0, 1.2, 1.1),
  arm_b = c(1.4, 1.5, 1.3)
)

run_once <- function(engine) {
  fit_h_d(
    data_small,
    psi1 = 0,
    psi2 = 0.1,
    K = 2,
    engine = engine
  )
}

time_reps <- function(engine, reps = 3L) {
  elapsed <- numeric(reps)
  for (i in seq_len(reps)) {
    gc(FALSE)
    elapsed[i] <- system.time(run_once(engine))[['elapsed']]
  }
  elapsed
}

# Warm up both paths; cpp warm-up includes sourceCpp/compile cost.
cpp_cold <- system.time(run_once("cpp"))[['elapsed']]
r_cold <- system.time(run_once("r"))[['elapsed']]

cpp_warm <- time_reps("cpp", reps = 3L)
r_warm <- time_reps("r", reps = 3L)

cat("cpp_cold:", cpp_cold, "\n")
cat("r_cold:", r_cold, "\n")
cat("cpp_warm:", paste(cpp_warm, collapse = ","), "\n")
cat("r_warm:", paste(r_warm, collapse = ","), "\n")
cat("cpp_warm_mean:", mean(cpp_warm), "\n")
cat("r_warm_mean:", mean(r_warm), "\n")
cat("speed_ratio_r_over_cpp:", mean(r_warm) / mean(cpp_warm), "\n")
