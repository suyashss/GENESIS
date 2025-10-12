test_that("polyriskpredict enforces argument lengths", {
  expect_error(
    polyriskpredict(N = c(1, 2), Ps = c(0.5, 0.5), Sig2s = c(1e-4, 1e-4), M = 1000, M1 = 100),
    "The length of N must be one"
  )
  expect_error(
    polyriskpredict(N = 1000, Ps = c(0.5, 0.5, 0.0), Sig2s = c(1e-4, 1e-4), M = 1000, M1 = 100),
    "The length of Ps is not equal to two"
  )
  expect_error(
    polyriskpredict(N = 1000, Ps = c(0.5, 0.5), Sig2s = c(1e-4), M = 1000, M1 = 100),
    "The length of Sig2s is not equal to two"
  )
  expect_error(
    polyriskpredict(N = 1000, Ps = c(0.5, 0.5), Sig2s = c(1e-4, 1e-4), M = 1000),
    "M1 is missing"
  )
})

test_that("polyriskpredict returns reasonable summary statistics", {
  est <- c(0.05, 0.02, 1e-6)
  M <- 2000
  result <- polyriskpredict(
    N = 5000,
    Ps = c(0.5, 0.5),
    Sig2s = rep(est[3], 2),
    M = M,
    M1 = M * est[1],
    type = "GWAS",
    alp.GWAS = 5e-8,
    k.fold = 2:3
  )
  expect_equal(result$alpha, 5e-8)
  expect_gte(result$AUC, 0.5)
  expect_length(result$PPI, 2)
  expect_length(result$PCI, 2)
})
