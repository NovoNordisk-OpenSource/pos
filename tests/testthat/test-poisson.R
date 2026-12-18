test_that("poisson_rr equals negbin_rr with dispersion = 0", {
  expect_equal(
    poisson_rr(effect = log(0.7), effect_sd = 0.3, mean2 = 1.2, n1 = 100, direction = "less"),
    negbin_rr(effect = log(0.7), effect_sd = 0.3, mean2 = 1.2, dispersion = 0, n1 = 100, direction = "less")
  )
})

test_that("poisson_rr_n equals negbin_rr_n with dispersion = 0", {
  expect_equal(
    poisson_rr_n(effect = log(0.7), effect_sd = 0.3, mean2 = 1.2, pos = 0.8, direction = "less"),
    negbin_rr_n(effect = log(0.7), effect_sd = 0.3, mean2 = 1.2, dispersion = 0, pos = 0.8, direction = "less")
  )
})

test_that("poisson_rr_n roundtrip with crit_value recovers n", {
  target = poisson_rr(effect = log(0.7), effect_sd = 0.2, mean2 = 1.2, n1 = 123, direction = "less", crit_value = log(0.9))
  expect_equal(
    poisson_rr_n(effect = log(0.7), effect_sd = 0.2, mean2 = 1.2, pos = target, direction = "less", crit_value = log(0.9)),
    123,
    tolerance = 0.01
  )
})

test_that("poisson_rr equals PASSED power when effect_sd = 0", {
  skip_if_not_installed("PASSED")
  expect_equal(
    poisson_rr(effect = log(1.9 / 2.5), effect_sd = 0, mean2 = 2.5, n1 = 100, direction = "less", alpha = 0.05),
    PASSED::power_Poisson(n1 = 100, n2 = 100, lambda1 = 1.9, lambda2 = 2.5, alternative = "one.sided")$power,
    tolerance = 0.02
  )
})

test_that("poisson_rr_n corresponds to PASSED when effect_sd = 0", {
  skip_if_not_installed("PASSED")
  expect_equal(
    poisson_rr_n(effect = log(1.9 / 2.5), effect_sd = 0, mean2 = 2.5, pos = 0.8, direction = "less", alpha = 0.05),
    PASSED::power_Poisson(power = 0.8, lambda1 = 1.9, lambda2 = 2.5, alternative = "one.sided")$N,
    tolerance = 0.1
  )
})

test_that("poisson_rr one-sample equals simulated power when effect_sd = 0", {
  # Simulates the Wald test that poisson_rr models: reject when log(x_bar/mean2) / true_se < qnorm(alpha)
  set.seed(42)
  n1 = 70; effect = log(0.7); mean2 = 1.2; alpha = 0.05
  mean1 = mean2 * exp(effect)
  x = matrix(rpois(5000 * n1, mean1), nrow = 5000)
  x_bar = rowMeans(x)
  z = log(x_bar / mean2) / sqrt(1 / (n1 * mean1))
  power_sim = mean(z < qnorm(alpha))
  expect_equal(power_sim, poisson_rr(effect, 0, mean2, n1, n2 = Inf, direction = "less", alpha = 0.05), tolerance = 0.02)
})

test_that("poisson_rr_n one-sample roundtrip recovers n", {
  target = poisson_rr(effect = log(0.7), effect_sd = 0.2, mean2 = 1.2, n1 = 123, n2 = Inf, direction = "less")
  expect_equal(
    poisson_rr_n(effect = log(0.7), effect_sd = 0.2, mean2 = 1.2, pos = target, n2 = Inf, direction = "less"),
    123,
    tolerance = 0.01
  )
})


# poisson_rd ----------------------------------------------------------

test_that("poisson_rd equals negbin_rd with dispersion = 0", {
  expect_equal(
    poisson_rd(effect = -0.5, effect_sd = 0.2, mean2 = 1.2, n1 = 100, direction = "less"),
    negbin_rd(effect = -0.5, effect_sd = 0.2, mean2 = 1.2, dispersion = 0, n1 = 100, direction = "less")
  )
})

test_that("poisson_rd_n equals negbin_rd_n with dispersion = 0", {
  expect_equal(
    poisson_rd_n(effect = -0.5, effect_sd = 0.2, mean2 = 1.2, pos = 0.8, direction = "less"),
    negbin_rd_n(effect = -0.5, effect_sd = 0.2, mean2 = 1.2, dispersion = 0, pos = 0.8, direction = "less")
  )
})

test_that("poisson_rd_n roundtrip with crit_value recovers n", {
  target = poisson_rd(effect = -0.5, effect_sd = 0.2, mean2 = 1.2, n1 = 123, direction = "less", crit_value = -0.3)
  expect_equal(
    poisson_rd_n(effect = -0.5, effect_sd = 0.2, mean2 = 1.2, pos = target, direction = "less", crit_value = -0.3),
    123,
    tolerance = 0.01
  )
})

test_that("poisson_rd two-sample equals simulated power when effect_sd = 0", {
  # Independent validation: no external package computes Poisson rate-difference power, so
  # simulate the Wald test directly. Reject when (x1_bar - x2_bar) / true_se < qnorm(alpha).
  set.seed(42)
  n1 = 50; n2 = 50; effect = -0.5; mean2 = 1.2; alpha = 0.05
  mean1 = mean2 + effect
  x1 = matrix(rpois(5000 * n1, mean1), nrow = 5000)
  x2 = matrix(rpois(5000 * n2, mean2), nrow = 5000)
  se = sqrt(mean1 / n1 + mean2 / n2)
  power_sim = mean((rowMeans(x1) - rowMeans(x2)) / se < qnorm(alpha))
  expect_equal(power_sim, poisson_rd(effect, 0, mean2, n1, n2, direction = "less", alpha = 0.05), tolerance = 0.02)
})

test_that("poisson_rd one-sample equals simulated power when effect_sd = 0", {
  set.seed(42)
  n1 = 30; effect = -0.5; mean2 = 1.2; alpha = 0.05
  mean1 = mean2 + effect
  x1 = matrix(rpois(5000 * n1, mean1), nrow = 5000)
  se = sqrt(mean1 / n1)
  power_sim = mean((rowMeans(x1) - mean2) / se < qnorm(alpha))
  expect_equal(power_sim, poisson_rd(effect, 0, mean2, n1, n2 = Inf, direction = "less", alpha = 0.05), tolerance = 0.02)
})

test_that("poisson_rd_n one-sample roundtrip recovers n", {
  target = poisson_rd(effect = -0.5, effect_sd = 0.2, mean2 = 1.2, n1 = 123, n2 = Inf, direction = "less")
  expect_equal(
    poisson_rd_n(effect = -0.5, effect_sd = 0.2, mean2 = 1.2, pos = target, n2 = Inf, direction = "less"),
    123,
    tolerance = 0.01
  )
})


# RBesT mix input to _sim() ------------------------------------------

test_that("poisson_rr_sim matches closed-form PoS with RBesT::mixnorm effect prior", {
  skip_if_not_installed("RBesT")
  set.seed(42)
  expect_equal(
    poisson_rr_sim(effect = RBesT::mixnorm(c(1, log(0.7), 0.3), sigma = 1), mean2 = 1.2, n1 = 100, direction = "less", ndraws = 1e5),
    poisson_rr(effect = log(0.7), effect_sd = 0.3, mean2 = 1.2, n1 = 100, direction = "less"),
    tolerance = 0.01
  )
})
