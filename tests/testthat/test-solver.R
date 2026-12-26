fit <- function(K, ratio, alpha = 0.05, beta = 0.2) {
  fit_h_d(rep(list(1:3), K), psi1 = ratio * 0.5, psi2 = 0.5, alpha = alpha, beta = beta)
}

test_that("the fitted design meets the alpha and beta targets", {
  settings <- list(
    list(K = 2, ratio = 0, alpha = 0.05, beta = 0.2),
    list(K = 3, ratio = 0.2, alpha = 0.05, beta = 0.2),
    list(K = 5, ratio = 0, alpha = 0.01, beta = 0.1)
  )
  for (s in settings) {
    f <- do.call(fit, s)
    expect_equal(f$alphaback, s$alpha, tolerance = 1e-4)
    expect_equal(f$betaback, s$beta, tolerance = 1e-4)
  }
})

test_that("the paper's Appendix D.2 design meets the targets and is what we fit", {
  paper <- c(h1 = 0.679814, h2 = 1.21582, d1 = 3.937859, d2 = 1.882612)
  ints <- constraint_integrals_r(paper, psi1 = 0.25, psi2 = 0.5, K = 2)
  expect_equal(ints[["beta_int"]], 0.8, tolerance = 1e-3)
  expect_equal(2 * ints[["alpha_int"]], 0.05, tolerance = 1e-3)

  # The loss is flat near its minimum, so allow 2% on each constant.
  f <- fit(K = 2, ratio = 0.5)
  expect_equal(unlist(f[names(paper)]), paper, tolerance = 0.02)
})

test_that("the design does not depend on the pilot outcomes (1/K weights)", {
  hd <- function(data) unlist(fit_h_d(data, psi2 = 0.5)[c("h1", "h2", "d1", "d2")])
  quiet <- list(a = c(0, 0.1, 0.2), b = c(0, 0.1, 0.2))
  noisy <- list(a = c(-50, 0, 90), b = c(5, 5.1, 5.2))
  expect_identical(hd(quiet), hd(noisy))
})
