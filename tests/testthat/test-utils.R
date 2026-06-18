test_that("zscore handles zero variance and NAs", {
  expect_equal(zscore(rep(3, 10)), rep(0, 10))
  expect_equal(mean(zscore(rnorm(100))), 0, tolerance = 1e-10)
  expect_equal(stats::sd(zscore(rnorm(100))), 1, tolerance = 1e-10)
  z <- zscore(c(1, 2, NA, 3))
  expect_true(is.na(z[3]))
  expect_true(all(is.finite(z[-3])))
})

test_that("build_lag is right-aligned", {
  expect_equal(build_lag(1:5, 1), c(NA, 1, 2, 3, 4))
  expect_equal(build_lag(1:5, 2), c(NA, NA, 1, 2, 3))
})

test_that("period_subset filters by date range", {
  set.seed(1)
  ds <- as.Date("2020-01-01") + 0:99
  x  <- xts::xts(matrix(rnorm(100), 100, 1), order.by = ds)
  s  <- period_subset(x, channels_df = NULL,
                      period_dates = c("2020-02-01", "2020-02-28"))
  expect_true(all(zoo::index(s$R) >= as.Date("2020-02-01")))
  expect_true(all(zoo::index(s$R) <= as.Date("2020-02-28")))
})
