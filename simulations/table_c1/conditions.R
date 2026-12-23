# Simulation conditions of Table C.1 (appendix of Stamey et al. 2026), with
# the paper's reported results for comparison. mu0 = 0 throughout, alpha =
# 0.05, beta = 0.2, normal outcomes. sd3 is NA for the K = 2 rows.
#
# theta0:  every arm has mean mu0.
# thetaLFC: arm 1 has mean mu0 + psi2 (the best arm), the others mu0 + psi1.

table_c1 <- data.frame(
  cond = 1:16,
  psi1 = c(0.1, 0.1, 0.1, 0.1, 0, 0, 0, 0, 0, 0, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1),
  psi2 = c(0.5, 0.5, 1, 1, 0.5, 0.5, 0.5, 1, 1, 1, 0.5, 0.5, 0.5, 1, 1, 1),
  K    = c(2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3),
  sd1  = c(3, 10, 3, 10, 3, 3, 10, 3, 3, 10, 3, 3, 10, 3, 3, 10),
  sd2  = c(3, 3, 3, 3, 3, 5, 3, 3, 5, 3, 3, 5, 3, 3, 5, 3),
  sd3  = c(NA, NA, NA, NA, 3, 10, 5, 3, 10, 5, 3, 10, 5, 3, 10, 5),
  # Paper's reported values
  paper_n1 = c(292.6, 3260.8, 73.2, 828.6, 389.1, 389.4, 4338.7, 96.3, 96.2, 1084.1, 379.1, 379.7, 4225.2, 95.6, 96, 1074.4),
  paper_n2 = c(293.7, 294.0, 74.5, 75.2, 390.5, 1085.0, 391.0, 97.8, 271.0, 98.3, 380.6, 1056.4, 381.0, 96.9, 268, 97.5),
  paper_n3 = c(NA, NA, NA, NA, 391.1, 4336.8, 1085.4, 98.1, 1084.6, 271.9, 380.6, 4226.8, 1057.1, 97.2, 1076, 269.5),
  paper_m  = c(50.6, 553, 28, 124, 36.6, 39, 400, 28.6, 29.1, 100, 44.9, 57.6, 486, 28.7, 29.8, 106),
  paper_type1 = c(0.0539, 0.0517, 0.0531, 0.0491, 0.0490, 0.0475, 0.0539, 0.0494, 0.0525, 0.0483, 0.0494, 0.0488, 0.0497, 0.0501, 0.0534, 0.0453),
  paper_pcs   = c(0.790, 0.799, 0.799, 0.804, 0.799, 0.792, 0.797, 0.794, 0.797, 0.794, 0.795, 0.800, 0.802, 0.797, 0.793, 0.798)
)

# True arm means for one condition and scenario ("theta0" or "thetaLFC").
true_means <- function(row, scenario, mu0 = 0) {
  K <- row$K
  mu <- rep(mu0, K)
  if (scenario == "thetaLFC") {
    mu <- c(mu0 + row$psi2, rep(mu0 + row$psi1, K - 1))
  }
  stats::setNames(mu, paste0("arm", seq_len(K)))
}

true_sds <- function(row) {
  s <- c(row$sd1, row$sd2, row$sd3)[seq_len(row$K)]
  stats::setNames(s, paste0("arm", seq_len(row$K)))
}
