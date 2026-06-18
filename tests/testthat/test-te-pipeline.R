test_that("te_ksg picks up an injected directed flow", {
  skip_on_cran()  # finite-sample TE estimation is slow
  set.seed(1)
  T <- 800
  y <- rnorm(T)
  x <- 0.4 * c(0, y[-T]) + 0.5 * rnorm(T)   # x lags y
  te_xy <- te_ksg(x, y, k_tgt = 1, l_src = 1, k_nn = 4)   # y -> x (true)
  te_yx <- te_ksg(y, x, k_tgt = 1, l_src = 1, k_nn = 4)   # x -> y (false)
  expect_true(te_xy > te_yx)
})

test_that("iaaft_surrogate preserves the sample mean and variance", {
  set.seed(2); x <- rnorm(500)
  s <- iaaft_surrogate(x, max_iter = 100)
  expect_equal(mean(s), mean(x), tolerance = 1e-8)
  expect_equal(stats::sd(s), stats::sd(x), tolerance = 1e-8)
  expect_false(identical(s, x))
})

test_that("fdr_adjacency and fdr_summary respect NA handling", {
  N <- 5
  TE_eff <- matrix(runif(N * N, 0, 0.1), N, N); diag(TE_eff) <- 0
  TE_p   <- matrix(runif(N * N, 0, 1), N, N); diag(TE_p) <- 1
  TE_p[1, 2] <- NA  # one missing pair
  adj  <- fdr_adjacency(TE_eff, TE_p, alpha = 0.5)
  expect_equal(adj[1, 2], 0L)            # NA -> 0
  info <- fdr_summary(TE_p, alpha = 0.05)
  expect_equal(info$n_edges_possible, N * (N - 1))
})

test_that("solve_namh handles rho(A) >= 1 by spectral rescaling", {
  set.seed(3); N <- 6
  A   <- matrix(runif(N * N, 0.1, 0.4), N, N); diag(A) <- 0
  phi <- runif(N)
  rho_in <- max(Mod(eigen(A, only.values = TRUE)$values))
  sol <- solve_namh(A, phi, g = 0, normalise = "spectral",
                    safety_margin = 0.05)
  expect_true(sol$rho < 1)
  expect_true(all(is.finite(sol$E)))
})
