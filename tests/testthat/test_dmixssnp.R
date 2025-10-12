test_that("dmixssnp reproduces normal density for 2-component models", {
  est <- c(0.05, 0.02, 1e-6)
  x <- c(-0.02, 0, 0.01)
  expected <- dnorm(x / sqrt(est[2])) / sqrt(est[2])
  expect_equal(dmixssnp(x, est), expected)
})

test_that("dmixssnp combines mixture components for 3-component models", {
  est <- c(0.08, 0.7, 0.05, 0.01, 2e-6)
  x <- c(-0.015, 0, 0.02)
  s1 <- sqrt(est[3])
  s2 <- sqrt(est[4])
  expected <- est[2] * dnorm(x / s1) / s1 + (1 - est[2]) * dnorm(x / s2) / s2
  expect_equal(dmixssnp(x, est), expected)
})
