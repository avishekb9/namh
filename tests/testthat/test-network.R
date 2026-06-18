test_that("phi_kernel reproduces 1-2|H-0.5| for the linear-abs kernel", {
  H <- c(0.5, 0.6, 0.4, 0.3)
  expect_equal(phi_kernel(H, kernel = "linear_abs"), 1 - 2 * abs(H - 0.5))
})

test_that("row_normalise turns a non-negative matrix into a row-stochastic one", {
  M <- matrix(runif(16, 0.1, 1), 4, 4)
  R <- row_normalise(M)
  expect_equal(rowSums(R), rep(1, 4))
})

test_that("rescale_for_neumann brings rho(A) inside (0, 1 - safety_margin]", {
  A <- matrix(0.5, 4, 4); diag(A) <- 0     # rho ~ 1.5
  info <- rescale_for_neumann(A, safety_margin = 0.05)
  expect_true(info$rho < 1)
  expect_true(info$rescaled)
})

test_that("hwte_matrix dimnames and dimensions are preserved", {
  TE <- matrix(0.05, 4, 4); diag(TE) <- 0
  rownames(TE) <- colnames(TE) <- letters[1:4]
  H <- c(0.5, 0.45, 0.55, 0.4)
  out <- hwte_matrix(TE, H, lambda = 5, kernel = "exponential")
  expect_equal(dimnames(out), dimnames(TE))
  expect_equal(dim(out), dim(TE))
})

test_that("katz_centrality returns a finite vector of the right length", {
  set.seed(1); A <- matrix(runif(25, 0, 0.3), 5, 5); diag(A) <- 0
  c <- katz_centrality(A)
  expect_length(c, nrow(A))
  expect_true(all(is.finite(c)))
})
