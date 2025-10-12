test_that("projection reports analytic heritability for 2-component models", {
  est <- c(0.05, 0.02, 1e-6)
  M <- 2000
  n <- 5000
  result <- projection(est, v = NULL, n = n, M = M, tol = c(1e-8, 1e-10))
  expected <- M * est[1] * est[2]
  expect_equal(result$heritability, expected, tolerance = 1e-6)
  expect_gt(result$Numdiscoveries, 0)
  expect_gt(result$GVpercentage, 0)
})

test_that("projection heritability matches mixture parameters for 3-component models", {
  est <- c(0.08, 0.6, 0.03, 0.01, 2e-6)
  M <- 1500
  n <- 2500
  result <- projection(est, v = NULL, n = n, M = M, tol = c(1e-8, 1e-10))
  expected <- M * est[1] * (est[2] * est[3] + (1 - est[2]) * est[4])
  expect_equal(result$heritability, expected, tolerance = 1e-6)
  expect_gt(result$Numdiscoveries, 0)
  expect_gt(result$GVpercentage, 0)
})
