test_that("numInterval counts all susceptibility variants for 2-component models", {
  est <- c(0.05, 0.02, 1e-6)
  M <- 5000
  expect_equal(numInterval(0, Inf, est, M = M), M * est[1])

  lower <- 0.001
  upper <- 0.01
  sig <- sqrt(est[2])
  expected <- M * 2 * est[1] * (pnorm(upper / sig) - pnorm(lower / sig))
  expect_equal(numInterval(lower, upper, est, M = M), expected)
})

test_that("numInterval respects mixture weights for 3-component models", {
  est <- c(0.08, 0.65, 0.03, 0.01, 2e-6)
  M <- 10000
  expect_equal(numInterval(0, Inf, est, M = M), M * est[1])

  lower <- 0.002
  upper <- 0.015
  s1 <- sqrt(est[3])
  s2 <- sqrt(est[4])
  expected <- M * 2 * est[1] * (
    est[2] * (pnorm(upper / s1) - pnorm(lower / s1)) +
      (1 - est[2]) * (pnorm(upper / s2) - pnorm(lower / s2))
  )
  expect_equal(numInterval(lower, upper, est, M = M), expected)
})
