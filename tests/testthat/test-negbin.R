test_that("negbin_rr equals power when effect_sd = 0", {
  skip_if_not_installed("PASSED")
  expect_equal(
    negbin_rr(effect = log(1.9 / 2.5), effect_sd = 0, mean2 = 2.5, dispersion = 1 / 3, n1 = 100, direction = "less", alpha = 0.05),
    PASSED::power_NegativeBinomial(n1 = 100, n2 = 100, mu1 = 1.9, mu2 = 2.5, theta = 3, alternative = "one.sided", approach = 2)$power
  )
})

test_that("negbin_rr equals power with unequal n when effect_sd = 0", {
  skip_if_not_installed("PASSED")
  expect_equal(
    negbin_rr(effect = log(1.9 / 2.5), effect_sd = 0, mean2 = 2.5, dispersion = 1 / 3, n1 = 80, n2 = 120, direction = "less", alpha = 0.05),
    PASSED::power_NegativeBinomial(n1 = 80, n2 = 120, mu1 = 1.9, mu2 = 2.5, theta = 3, alternative = "one.sided", approach = 2)$power
  )
})

test_that("negbin_rr crit_value reduces PoS", {
  expect_equal(negbin_rr(effect = log(0.7), effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5, n1 = 300, direction = "less"), 0.7626, tolerance = 1e-4)
  expect_equal(negbin_rr(effect = log(0.7), effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5, n1 = 300, direction = "less", crit_value = log(0.8)), 0.7246, tolerance = 1e-4)
})

test_that("negbin_rr decreases with larger effect_sd", {
  expect_equal(negbin_rr(effect = log(0.7), effect_sd = 0.1, mean2 = 1.2, dispersion = 0.5, n1 = 200, direction = "less"), 0.7673, tolerance = 1e-4)
  expect_equal(negbin_rr(effect = log(0.7), effect_sd = 0.4, mean2 = 1.2, dispersion = 0.5, n1 = 350, direction = "less"), 0.6646, tolerance = 1e-4)
})

test_that("negbin_rr increases when null_value is a non-inferiority margin", {
  expect_equal(negbin_rr(effect = log(0.7), effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less", null_value = log(1.1)), 0.6626, tolerance = 1e-4)
})

test_that("negbin_rr_n roundtrip with crit_value recovers n", {
  target = negbin_rr(effect = log(0.7), effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5, n1 = 123, direction = "less", crit_value = log(0.9))
  expect_equal(
    negbin_rr_n(effect = log(0.7), effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5, pos = target, direction = "less", crit_value = log(0.9)),
    123,
    tolerance = 0.01
  )
})

test_that("negbin_rr_n corresponds to PASSED when effect_sd = 0", {
  skip_if_not_installed("PASSED")
  expect_equal(
    negbin_rr_n(effect = log(1.9 / 2.5), effect_sd = 0, mean2 = 2.5, dispersion = 1 / 3, pos = 0.8, direction = "less", alpha = 0.05),
    PASSED::power_NegativeBinomial(power = 0.8, mu1 = 1.9, mu2 = 2.5, theta = 3, alternative = "one.sided", approach = 2)$N,
    tolerance = 1e-4
  )
})

test_that("negbin_rr integration matches closed-form value (prior integration check)", {
  # Numerical integration check: integrate classical power over the prior must match the closed-form
  # PoS. SE depends on effect (through mean1), so the closed-form formula fixes SE at the prior mean -
  # a small approximation. The integrate() result is the true value; tolerance covers this gap.
  effect = log(0.7); effect_sd = 0.3; mean2 = 1.2; dispersion = 0.5; n1 = 100; crit_value = log(0.9)

  integrated = integrate(
    function(db) negbin_rr(db, effect_sd = 0, mean2 = mean2, dispersion = dispersion, n1 = n1, direction = "less", crit_value = crit_value) * dnorm(db, effect, effect_sd),
    lower = effect - 8 * effect_sd, upper = effect + 8 * effect_sd
  )$value

  expect_equal(
    integrated,
    negbin_rr(effect, effect_sd, mean2 = mean2, dispersion = dispersion, n1 = n1, direction = "less", crit_value = crit_value),
    tolerance = 0.012
  )
})

test_that("negbin_rr one-sample equals simulated power when effect_sd = 0", {
  # Simulates the Wald test that negbin_rr models: reject when log(x_bar/mean2) / true_se < qnorm(alpha)
  set.seed(42)
  n1 = 100; effect = log(0.7); mean2 = 1.2; dispersion = 0.5; alpha = 0.05
  mean1 = mean2 * exp(effect)
  x = matrix(rnbinom(5000 * n1, size = 1 / dispersion, mu = mean1), nrow = 5000)
  x_bar = rowMeans(x)
  z = log(x_bar / mean2) / sqrt((1 / n1) * (1 / mean1 + dispersion))
  power_sim = mean(z < qnorm(alpha))
  expect_equal(power_sim, negbin_rr(effect, 0, mean2, dispersion, n1, n2 = Inf, direction = "less", alpha = 0.05), tolerance = 0.02)
})

test_that("negbin_rr_n one-sample roundtrip recovers n", {
  target = negbin_rr(effect = log(0.7), effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5, n1 = 123, n2 = Inf, direction = "less")
  expect_equal(
    negbin_rr_n(effect = log(0.7), effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5, pos = target, n2 = Inf, direction = "less"),
    123,
    tolerance = 0.01
  )
})


# negbin_rr_sim -------------------------------------------------------

test_that("negbin_rr_sim with dist_normal effect converges to closed-form PoS", {
  set.seed(42)
  expect_equal(
    negbin_rr_sim(distributional::dist_normal(log(0.7), 0.3), mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less", ndraws = 1e5),
    negbin_rr(effect = log(0.7), effect_sd = 0.3, mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less"),
    tolerance = 0.01
  )
})


# negbin_rd -----------------------------------------------------------

test_that("negbin_rd crit_value reduces PoS", {
  expect_equal(negbin_rd(effect = -0.5, effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less"), 0.7396, tolerance = 1e-4)
  expect_equal(negbin_rd(effect = -0.5, effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less", crit_value = -0.35), 0.7165, tolerance = 1e-4)
})

test_that("negbin_rd decreases with larger effect_sd", {
  # Baseline effect_sd = 0.2 gives 0.7396 (see above)
  expect_equal(negbin_rd(effect = -0.5, effect_sd = 0.35, mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less"), 0.6674, tolerance = 1e-4)
})

test_that("negbin_rd increases when null_value is a non-inferiority margin", {
  expect_equal(negbin_rd(effect = -0.5, effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less", null_value = 0.1), 0.8470, tolerance = 1e-4)
})

test_that("negbin_rd_n roundtrip with crit_value recovers n", {
  target = negbin_rd(effect = -0.5, effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5, n1 = 123, direction = "less", crit_value = -0.3)
  expect_equal(
    negbin_rd_n(effect = -0.5, effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5, pos = target, direction = "less", crit_value = -0.3),
    123,
    tolerance = 0.01
  )
})

test_that("negbin_rd integration matches closed-form value (prior integration check)", {
  # Integrate classical power over the prior; SE depends on effect (through mean1), so the
  # closed-form formula fixes SE at the prior mean - a small approximation the tolerance covers.
  effect = -0.5; effect_sd = 0.2; mean2 = 1.2; dispersion = 0.5; n1 = 100; crit_value = -0.3

  integrated = integrate(
    function(d) negbin_rd(d, effect_sd = 0, mean2 = mean2, dispersion = dispersion, n1 = n1, direction = "less", crit_value = crit_value) * dnorm(d, effect, effect_sd),
    lower = max(effect - 8 * effect_sd, -mean2 + 1e-9), upper = effect + 8 * effect_sd  # mean1 > 0 only
  )$value

  expect_equal(
    integrated,
    negbin_rd(effect, effect_sd, mean2 = mean2, dispersion = dispersion, n1 = n1, direction = "less", crit_value = crit_value),
    tolerance = 0.012
  )
})

test_that("negbin_rd two-sample equals simulated power when effect_sd = 0", {
  # Independent validation: no external package computes NB rate-difference power, so simulate
  # the Wald test directly. Reject when (x1_bar - x2_bar) / true_se < qnorm(alpha).
  set.seed(42)
  n1 = 70; n2 = 70; effect = -0.5; mean2 = 1.2; dispersion = 0.5; alpha = 0.05
  mean1 = mean2 + effect
  x1 = matrix(rnbinom(5000 * n1, size = 1 / dispersion, mu = mean1), nrow = 5000)
  x2 = matrix(rnbinom(5000 * n2, size = 1 / dispersion, mu = mean2), nrow = 5000)
  se = sqrt((mean1 + dispersion * mean1^2) / n1 + (mean2 + dispersion * mean2^2) / n2)
  power_sim = mean((rowMeans(x1) - rowMeans(x2)) / se < qnorm(alpha))
  expect_equal(power_sim, negbin_rd(effect, 0, mean2, dispersion, n1, n2, direction = "less", alpha = 0.05), tolerance = 0.02)
})

test_that("negbin_rd one-sample equals simulated power when effect_sd = 0", {
  set.seed(42)
  n1 = 45; effect = -0.5; mean2 = 1.2; dispersion = 0.5; alpha = 0.05
  mean1 = mean2 + effect
  x1 = matrix(rnbinom(5000 * n1, size = 1 / dispersion, mu = mean1), nrow = 5000)
  se = sqrt((mean1 + dispersion * mean1^2) / n1)
  power_sim = mean((rowMeans(x1) - mean2) / se < qnorm(alpha))
  expect_equal(power_sim, negbin_rd(effect, 0, mean2, dispersion, n1, n2 = Inf, direction = "less", alpha = 0.05), tolerance = 0.02)
})

test_that("negbin_rd_n one-sample roundtrip recovers n", {
  target = negbin_rd(effect = -0.5, effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5, n1 = 123, n2 = Inf, direction = "less")
  expect_equal(
    negbin_rd_n(effect = -0.5, effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5, pos = target, n2 = Inf, direction = "less"),
    123,
    tolerance = 0.01
  )
})


# negbin_rd_sim -------------------------------------------------------

test_that("negbin_rd_sim with dist_normal effect converges to closed-form PoS", {
  # The closed form fixes SE at the prior mean (a small Jensen bias); negbin_rd_sim
  # integrates SE over the prior and is more accurate, so they differ by ~0.01.
  set.seed(42)
  expect_equal(
    # ~0.02% of draws have mean1 <= 0 and are dropped with a warning
    suppressWarnings(negbin_rd_sim(distributional::dist_normal(-0.5, 0.2), mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less", ndraws = 1e5)),
    negbin_rd(effect = -0.5, effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less"),
    tolerance = 0.015
  )
})

test_that("negbin direction='greater' mirrors 'less' with groups swapped", {
  # Swapping groups (mean2 = mean1, n1 <-> n2) and negating effect/crit_value gives
  # the same SE and threshold, so the PoS is identical across directions.
  cases = list(
    list(fn = negbin_rr, effect = log(0.6), direction = "less", crit_value = log(0.7), mean1 = 1.2 * 0.6),
    list(fn = negbin_rd, effect = -0.5, direction = "less", crit_value = -0.4, mean1 = 1.2 - 0.5)
  )
  for (x in cases) {
    expect_equal(
      x$fn(x$effect, 0.2, mean2 = 1.2, dispersion = 0.5, n1 = 150, n2 = 100, crit_value = x$crit_value, direction = "less"),
      x$fn(-x$effect, 0.2, mean2 = x$mean1, dispersion = 0.5, n1 = 100, n2 = 150, crit_value = -x$crit_value, direction = "greater"),
      tolerance = 1e-10
    )
  }
})


# RBesT mix input to _sim() ------------------------------------------

test_that("negbin_rr_sim matches closed-form PoS with RBesT::mixnorm effect prior", {
  skip_if_not_installed("RBesT")
  set.seed(42)
  expect_equal(
    negbin_rr_sim(effect = RBesT::mixnorm(c(1, log(0.7), 0.3), sigma = 1), mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less", ndraws = 1e5),
    negbin_rr(effect = log(0.7), effect_sd = 0.3, mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less"),
    tolerance = 0.01
  )
})

test_that("negbin_rr_sim matches distributional::dist_gamma when mean2 is RBesT::mixgamma", {
  # mixgamma(ms): mean = 1.2, sd = 0.4 => shape = (1.2/0.4)^2 = 9, rate = 1.2/0.4^2 = 7.5
  # distributional::dist_gamma(9, 7.5) is the same gamma parameterized by shape and rate.
  skip_if_not_installed("RBesT")
  set.seed(42)
  val_rbest = negbin_rr_sim(effect = log(0.7), mean2 = RBesT::mixgamma(c(1, 1.2, 0.4), param = "ms"), dispersion = 0.5, n1 = 100, direction = "less", ndraws = 1e5)
  set.seed(42)
  val_dist  = negbin_rr_sim(effect = log(0.7), mean2 = distributional::dist_gamma(9, 7.5), dispersion = 0.5, n1 = 100, direction = "less", ndraws = 1e5)
  expect_equal(val_rbest, val_dist, tolerance = 0.01)
})

test_that("negbin_rd_sim matches closed-form PoS with RBesT::mixnorm effect prior", {
  skip_if_not_installed("RBesT")
  set.seed(42)
  expect_equal(
    suppressWarnings(negbin_rd_sim(effect = RBesT::mixnorm(c(1, -0.5, 0.2), sigma = 1), mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less", ndraws = 1e5)),
    negbin_rd(effect = -0.5, effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less"),
    tolerance = 0.015  # negbin_rd has Jensen bias (SE depends on effect); same as dist_normal test above
  )
})


test_that("negbin_rd_sim drops draws with mean1 <= 0, matching a truncated prior", {
  prior = distributional::dist_normal(-0.5, 0.4)
  set.seed(3)
  expect_warning(
    dropped <- negbin_rd_sim(effect = prior, mean2 = 0.8, dispersion = 0.5, n1 = 100, direction = "less", ndraws = 2e5),
    "of draws had mean1 <= 0 and were dropped"
  )
  set.seed(3)
  truncated = negbin_rd_sim(effect = distributional::dist_truncated(prior, lower = -0.8), mean2 = 0.8, dispersion = 0.5, n1 = 100, direction = "less", ndraws = 2e5)
  expect_equal(dropped, truncated, tolerance = 0.005)
  expect_warning(poisson_rd_sim(effect = prior, mean2 = 0.8, n1 = 100, direction = "less", ndraws = 1e3), "mean1 <= 0")
})
