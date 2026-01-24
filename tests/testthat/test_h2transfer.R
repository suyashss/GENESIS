test_that("h2transfer converts heritability across scales", {
  h2.log <- 0.3
  se.h2.log <- 0.05
  population.prevalence <- 0.1
  sample.prevalence <- 0.2

  result <- h2transfer(h2.log, se.h2.log, population.prevalence, sample.prevalence)

  z <- dnorm(qnorm(1 - population.prevalence))
  expected_h2_observed <- h2.log * sample.prevalence * (1 - sample.prevalence)
  expected_se_observed <- se.h2.log * sample.prevalence * (1 - sample.prevalence)
  expected_h2_liability <- expected_h2_observed * (population.prevalence^2) *
    ((1 - population.prevalence)^2) / ((z^2) * sample.prevalence * (1 - sample.prevalence))
  expected_se_liability <- expected_se_observed * (population.prevalence^2) *
    ((1 - population.prevalence)^2) / ((z^2) * sample.prevalence * (1 - sample.prevalence))

  expect_equal(result$h2.observed, expected_h2_observed)
  expect_equal(result$se.h2.observed, expected_se_observed)
  expect_equal(result$h2.liability, expected_h2_liability)
  expect_equal(result$se.h2.liability, expected_se_liability)
})
