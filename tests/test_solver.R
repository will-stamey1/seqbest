library(seqbest)
fit_h_d <- seqbest:::fit_h_d

result <- fit_h_d(list(
  arm_a = c(1.0, 1.2, 1.1),
  arm_b = c(1.4, 1.5, 1.3)
), psi1 = 0, psi2 = 0.1, K = 2)

stopifnot(inherits(result, 'seqbest_solver'))
stopifnot(all(c('h1','h2','d1','d2') %in% names(result)))
stopifnot(is.numeric(result$h1))
stopifnot(is.numeric(result$d1))
