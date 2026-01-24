test_that("postmarginal matches analytic posterior for 2-component model", {
  summarydata <- data.frame(
    SNP = c("rs1", "rs2"),
    Z = c(0.5, 0),
    N = c(25, 25),
    LD.score.correct = c(1, 1.5),
    Nstar = c(1, 1),
    TaggingSNPs = c("rs1", "rs2"),
    betahat = c(0.1, 0),
    varbetahat = c(1 / 25, 1 / 25),
    extra1 = 0,
    extra2 = 0
  )

  est <- c(0.2, 0.04, 0)
  result <- postmarginal(summarydata, est, c0 = 1)

  pic <- est[1]
  sigmasq <- est[2]
  betahat <- summarydata$betahat
  varbetahat <- summarydata$varbetahat
  ldscore <- summarydata$LD.score.correct
  Nstar <- summarydata$Nstar

  q0 <- (1 - pic)^Nstar * 1 / sqrt(2 * pi * varbetahat) *
    exp(-0.5 * betahat^2 / varbetahat)
  delta <- sigmasq * ldscore / Nstar
  qtemp <- choose(Nstar, 1) * (1 - pic)^(Nstar - 1) * pic *
    1 / sqrt(2 * pi * (delta + varbetahat)) *
    exp(-0.5 * betahat^2 / (delta + varbetahat))
  qsum <- q0 + qtemp
  beta_exp <- qtemp * (varbetahat)^(-1) * betahat / (1 / delta + (varbetahat)^(-1))

  expected_pbeta0 <- q0 / qsum
  expected_beta <- beta_exp / qsum

  expect_equal(result$prob.beta0, expected_pbeta0)
  expect_equal(result$posteriormean.marginal, expected_beta)
  expect_equal(result$posteriormean.marginal[2], 0)
  expect_gt(result$prob.beta0[1], 0)
  expect_lt(result$prob.beta0[1], 1)
})

test_that("postmarginal supports 3-component mixture posterior", {
  summarydata <- data.frame(
    SNP = "rs10",
    Z = 0.6,
    N = 36,
    LD.score.correct = 1.2,
    Nstar = 1,
    TaggingSNPs = "rs10",
    betahat = 0.1,
    varbetahat = 1 / 36,
    extra1 = 0,
    extra2 = 0
  )

  est <- c(0.25, 0.7, 0.05, 0.01, 0)
  result <- postmarginal(summarydata, est, c0 = 1)

  pic <- est[1]
  p1 <- est[2]
  sig1 <- est[3]
  sig2 <- est[4]
  betahat <- summarydata$betahat
  varbetahat <- summarydata$varbetahat
  ldscore <- summarydata$LD.score.correct
  Nstar <- summarydata$Nstar

  q0 <- (1 - pic)^Nstar * 1 / sqrt(2 * pi * varbetahat) *
    exp(-0.5 * betahat^2 / varbetahat)

  delta1 <- sig1 * ldscore / Nstar
  qtemp1 <- choose(Nstar, 1) * (1 - pic)^(Nstar - 1) * (p1 * pic) *
    1 / sqrt(2 * pi * (delta1 + varbetahat)) *
    exp(-0.5 * betahat^2 / (delta1 + varbetahat))

  delta2 <- sig2 * ldscore / Nstar
  qtemp2 <- choose(Nstar, 1) * (1 - pic)^(Nstar - 1) * ((1 - p1) * pic) *
    1 / sqrt(2 * pi * (delta2 + varbetahat)) *
    exp(-0.5 * betahat^2 / (delta2 + varbetahat))

  qsum <- q0 + qtemp1 + qtemp2
  beta_exp <- (qtemp1 * (varbetahat)^(-1) * betahat / (1 / delta1 + (varbetahat)^(-1))) +
    (qtemp2 * (varbetahat)^(-1) * betahat / (1 / delta2 + (varbetahat)^(-1)))

  expected_pbeta0 <- q0 / qsum
  expected_beta <- beta_exp / qsum

  expect_equal(result$prob.beta0, expected_pbeta0)
  expect_equal(result$posteriormean.marginal, expected_beta)
  expect_gt(result$posteriormean.marginal, 0)
})
