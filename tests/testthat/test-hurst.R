test_that("dfa_hurst_window recovers H = 0.5 for white noise", {
  set.seed(42); x <- rnorm(2000)
  res <- dfa_hurst_window(x, order = 1)
  expect_true(abs(res["H"] - 0.5) < 0.1)
})

test_that("dfa_hurst_window returns NA when too few observations", {
  res <- dfa_hurst_window(rnorm(20), order = 1)
  expect_true(is.na(res["H"]))
})

test_that("rolling_hurst yields the expected number of windows", {
  set.seed(1); x <- rnorm(700)
  h <- rolling_hurst(x, window = 252, step = 60, order = 1,
                     stationarity_audit = FALSE)
  # starts at 1, step 60, max start 449 -> 1, 61, 121, ..., 449
  expect_equal(nrow(h), length(seq.int(1, 449, by = 60)))
  expect_true(all(is.finite(h$H[h$H > 0]) | is.na(h$H)))
})
