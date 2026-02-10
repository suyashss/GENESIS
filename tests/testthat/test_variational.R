simulate_preprocessed_data <- function(K=120, pi1=0.02, sigsq=0.02, a=1e-6,
                                       c0=10, N=20000, seed=123) {
  set.seed(seed)
  SNP <- paste0("rs", seq_len(K))
  N <- rep(N, K)
  Nstar <- rep(50, K)
  ldscore <- rgamma(K, shape=2, rate=1)
  varbetahat <- 1 / N
  j <- rbinom(K, size=pmin(Nstar, c0), prob=pi1)
  variance <- (j * sigsq) * ldscore / Nstar + varbetahat + a
  betahat <- rnorm(K, mean=0, sd=sqrt(variance))
  Z <- betahat * sqrt(N)
  data.frame(
    SNP=SNP,
    Z=Z,
    N=N,
    betahat=betahat,
    varbetahat=varbetahat,
    LD.score.correct=ldscore,
    Nstar=Nstar,
    TaggingSNPs=SNP,
    stringsAsFactors=FALSE
  )
}

test_that("loglikelihood prefers signal parameters on simulated data", {
  df <- simulate_preprocessed_data(K=80, pi1=0.05, sigsq=0.03, a=2e-6, seed=101)
  llk_signal <- loglikelihood(c(0.05, 0.03, 2e-6),
                              df$betahat, df$varbetahat, df$LD.score.correct, 10, df$Nstar, 1)
  llk_null <- loglikelihood(c(1e-4, 1e-4, 2e-6),
                            df$betahat, df$varbetahat, df$LD.score.correct, 10, df$Nstar, 1)
  expect_gt(llk_signal, llk_null)
})

test_that("variational approximation returns finite estimates and covariance", {
  df <- simulate_preprocessed_data(K=100, pi1=0.03, sigsq=0.02, a=1e-6, seed=202)
  fit <- variational_genesis(df, modelcomponents=2, cores=1, c0=10, M=1e6, maxit=200)
  expect_equal(length(fit$estimates), 3)
  expect_true(all(is.finite(fit$estimates)))
  expect_true(all(is.finite(diag(fit$covariance))))
})

test_that("variational estimates track EM results on simulated data", {
  df <- simulate_preprocessed_data(K=90, pi1=0.04, sigsq=0.02, a=1e-6, seed=303)
  em <- EM_func(c(0.04, 0.02, 1e-6),
                df$betahat, df$varbetahat, df$LD.score.correct, df$Nstar,
                1e6, 10, 1e-5, 1e-6, 1e-7, 1e-6, 150, 2, 1, FALSE, 10, TRUE)
  em_est <- em[3:5]
  fit <- variational_genesis(df, modelcomponents=2, cores=1, c0=10, M=1e6, maxit=250)
  expect_true(all(is.finite(em_est)))
  expect_lt(abs(fit$estimates[1] - em_est[1]), 0.05)
  expect_lt(abs(fit$estimates[2] - em_est[2]), 0.05)
})

test_that("variational approximation supports 3-component models", {
  df <- simulate_preprocessed_data(K=60, pi1=0.03, sigsq=0.02, a=1e-6, seed=404)
  fit <- variational_genesis(df, modelcomponents=3, cores=1, c0=10, M=1e6, maxit=200)
  expect_equal(length(fit$estimates), 5)
  expect_true(all(is.finite(fit$estimates)))
})
