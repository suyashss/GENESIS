#' Variational approximation for GENESIS models
#'
#' Uses a Laplace variational approximation with a full-covariance Gaussian on the
#' transformed parameter space to approximate the EM solution.
#' @param summarydata summary-level GWAS data with 3 columns (SNP, Z, N) or a
#' preprocessed data.frame containing betahat, varbetahat, LD.score.correct, and Nstar.
#' @param filter logical; if TRUE, the input summary data will be filtered.
#' @param modelcomponents 2 or 3, indicating fitting 2-component or 3-component model.
#' @param cores number of CPU threads in parallel computing.
#' @param LDcutoff a number from (0.05, 0.1, 0.2); LD cutoff used in preprocessing.
#' @param LDwindow a number from (0.5, 1, 2); LD window size used in preprocessing.
#' @param M total number of SNPs in the reference panel.
#' @param c0 assumed maximum number of underlying susceptibility SNPs.
#' @param starting starting values for the model.
#' @param startingpic starting value for pic when starting is NA.
#' @param prior_sd standard deviation for Gaussian priors on transformed parameters.
#' @param maxit maximum number of optimizer iterations.
#' @param tol optimizer relative tolerance.
#' @keywords
#' @export
#' @examples
#' variational_genesis(summarydata, modelcomponents=2, cores=1)
variational_genesis <- function(summarydata, filter=FALSE, modelcomponents=2, cores=1,
                                LDcutoff=0.1, LDwindow=1, M=1070777, c0=10,
                                starting=NA, startingpic=NA, prior_sd=2.5,
                                maxit=200, tol=1e-6) {
  required_cols <- c("betahat", "varbetahat", "LD.score.correct", "Nstar")
  if (ncol(summarydata) == 3) {
    df <- preprocessing(summarydata, LDcutoff, LDwindow, filter)
  } else if (all(required_cols %in% colnames(summarydata))) {
    df <- summarydata
  } else {
    stop("summarydata must have 3 columns (SNP, Z, N) or include betahat, varbetahat, LD.score.correct, and Nstar.")
  }

  betahat <- as.numeric(as.character(df$betahat))
  varbetahat <- as.numeric(as.character(df$varbetahat))
  ldscore <- as.numeric(as.character(df$LD.score.correct))
  Nstar <- as.numeric(as.character(df$Nstar))

  clamp <- function(x, lower, upper) pmin(pmax(x, lower), upper)

  if (all(is.na(starting))) {
    chisq <- (betahat / sqrt(varbetahat))^2
    tem <- ldscore * mean(1 / varbetahat) / M
    ld.fit <- lm(chisq ~ tem)
    if (modelcomponents == 2) {
      starting <- rep(0, 3)
      starting[1] <- if (is.na(startingpic)) 0.01 else startingpic
      starting[2] <- ld.fit$coefficients[2] / (M * starting[1])
      starting[3] <- (ld.fit$coefficients[1] - 1) / M
      if (starting[2] < 0) {
        starting[2] <- 1e-5
        starting[3] <- 2e-6
      }
    }
    if (modelcomponents == 3) {
      starting <- rep(0, 5)
      starting[1] <- if (is.na(startingpic)) 0.01 else startingpic
      starting[3] <- ld.fit$coefficients[2] / (M * starting[1])
      starting[5] <- (ld.fit$coefficients[1] - 1) / M
      if (starting[3] < 0) {
        starting[3] <- 1e-5
        starting[5] <- 2e-6
      }
      starting[2] <- 1 / 9
      starting[4] <- starting[3] / 10
    }
  }

  if (modelcomponents == 2 && length(starting) != 3) {
    stop("2-component model: starting must be a 3-dim vector (pic, sigmasq, a).")
  }
  if (modelcomponents == 3 && length(starting) != 5) {
    stop("3-component model: starting must be a 5-dim vector (pic, p1, sigmasq1, sigmasq2, a).")
  }

  if (modelcomponents == 2) {
    starting[1] <- clamp(starting[1], 1e-8, 1 - 1e-8)
    starting[2] <- max(starting[2], 1e-12)
    starting[3] <- max(starting[3], 1e-12)
    theta0 <- c(qlogis(starting[1]), log(starting[2]), log(starting[3]))
    logpost <- function(theta) {
      par <- c(plogis(theta[1]), exp(theta[2]), exp(theta[3]))
      llk <- loglikelihood(par, betahat, varbetahat, ldscore, c0, Nstar, cores)
      prior <- sum(dnorm(theta, mean=0, sd=prior_sd, log=TRUE))
      -(llk + prior)
    }
    opt <- optim(theta0, logpost, method="BFGS", hessian=TRUE,
                 control=list(maxit=maxit, reltol=tol))
    theta_hat <- opt$par
    est <- c(plogis(theta_hat[1]), exp(theta_hat[2]), exp(theta_hat[3]))
    cov_theta <- tryCatch(solve(opt$hessian), error=function(e) diag(NA, length(theta_hat)))
    jac <- diag(c(est[1] * (1 - est[1]), est[2], est[3]))
    cov_par <- jac %*% cov_theta %*% t(jac)
  }

  if (modelcomponents == 3) {
    starting[1] <- clamp(starting[1], 1e-8, 1 - 1e-8)
    starting[2] <- clamp(starting[2], 1e-8, 1 - 1e-8)
    starting[3:5] <- pmax(starting[3:5], 1e-12)
    theta0 <- c(qlogis(starting[1]), qlogis(starting[2]),
                log(starting[3]), log(starting[4]), log(starting[5]))
    logpost <- function(theta) {
      par <- c(plogis(theta[1]), plogis(theta[2]),
               exp(theta[3]), exp(theta[4]), exp(theta[5]))
      llk <- loglikelihood3(par, betahat, varbetahat, ldscore, c0, Nstar, cores)
      prior <- sum(dnorm(theta, mean=0, sd=prior_sd, log=TRUE))
      -(llk + prior)
    }
    opt <- optim(theta0, logpost, method="BFGS", hessian=TRUE,
                 control=list(maxit=maxit, reltol=tol))
    theta_hat <- opt$par
    est <- c(plogis(theta_hat[1]), plogis(theta_hat[2]),
             exp(theta_hat[3]), exp(theta_hat[4]), exp(theta_hat[5]))
    cov_theta <- tryCatch(solve(opt$hessian), error=function(e) diag(NA, length(theta_hat)))
    jac <- diag(c(est[1] * (1 - est[1]), est[2] * (1 - est[2]), est[3], est[4], est[5]))
    cov_par <- jac %*% cov_theta %*% t(jac)
  }

  list(
    estimates=est,
    covariance=cov_par,
    covariance_theta=cov_theta,
    log_posterior=-opt$value,
    convergence=opt$convergence,
    iterations=opt$counts[["function"]],
    method="variational_laplace"
  )
}
