# Benchmark GENESIS EM vs variational approximation

simulate_preprocessed_data <- function(K=200, pi1=0.02, sigsq=0.02, a=1e-6,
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

benchmark_once <- function(K, seed) {
  df <- simulate_preprocessed_data(K=K, seed=seed)
  em_time <- system.time(
    EM_func(c(0.02, 0.02, 1e-6),
            df$betahat, df$varbetahat, df$LD.score.correct, df$Nstar,
            1e6, 10, 1e-5, 1e-6, 1e-7, 1e-6, 200, 2, 1, FALSE, 10, TRUE)
  )[3]
  vi_time <- system.time(
    variational_genesis(df, modelcomponents=2, cores=1, c0=10, M=1e6, maxit=200)
  )[3]
  c(em_time, vi_time)
}

sizes <- c(200, 500, 1000, 2000, 4000)
results <- lapply(seq_along(sizes), function(i) {
  times <- benchmark_once(sizes[i], seed=100 + i)
  data.frame(
    num_snps=sizes[i],
    em_seconds=times[1],
    variational_seconds=times[2]
  )
})
results <- do.call(rbind, results)

dir.create("reports", showWarnings=FALSE, recursive=TRUE)
write.csv(results, file="reports/variational_runtime_report.csv", row.names=FALSE)

pdf("reports/variational_runtime_report.pdf", width=7, height=4.5)
plot(results$num_snps, results$em_seconds, type="o", pch=19,
     xlab="Number of SNPs", ylab="Seconds",
     main="GENESIS runtime comparison (empirical)")
lines(results$num_snps, results$variational_seconds, type="o", pch=19, col="firebrick")
legend("topleft", legend=c("EM (baseline)", "Variational Laplace"),
       col=c("black", "firebrick"), lty=1, pch=19, bty="n")
grid()
dev.off()
