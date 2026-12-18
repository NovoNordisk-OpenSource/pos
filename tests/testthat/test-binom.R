test_that("binom_or equals power when effect_sd = 0", {
  skip_if_not_installed("pwrss")
  # Small tolerance: slight difference due to Demidenko variance correction in pwrss
  expect_equal(
    binom_or(effect = log(1.5), effect_sd = 0, prob2 = 0.3, n1 = 300, direction = "greater", alpha = 0.05),
    pwrss::power.z.logistic(base.prob = 0.3, odds.ratio = 1.5, n = 600,
      alpha = 0.05, alternative = "one.sided", distribution = "bernoulli", verbose = 0)$power,
    tolerance = 0.005
  )
})

test_that("binom_or equals power with unequal n when effect_sd = 0", {
  skip_if_not_installed("pwrss")
  expect_equal(
    binom_or(effect = log(1.5), effect_sd = 0, prob2 = 0.3, n1 = 240, n2 = 360, direction = "greater", alpha = 0.05),
    pwrss::power.z.logistic(base.prob = 0.3, odds.ratio = 1.5, n = 600,
      alpha = 0.05, alternative = "one.sided", distribution = "bernoulli", verbose = 0)$power,
    tolerance = 0.02
  )
})

test_that("binom_or_n corresponds to pwrss when effect_sd = 0", {
  skip_if_not_installed("pwrss")
  expect_equal(
    binom_or_n(effect = log(1.5), effect_sd = 0, prob2 = 0.3, pos = 0.8, direction = "greater", alpha = 0.05),
    pwrss::power.z.logistic(base.prob = 0.3, odds.ratio = 1.5, power = 0.8,
      alpha = 0.05, alternative = "one.sided", distribution = "bernoulli", verbose = 0)$n / 2,
    tolerance = 0.01
  )
})

test_that("binom_or_n roundtrip with crit_value recovers n", {
  target = binom_or(effect = log(1.5), effect_sd = 0.2, prob2 = 0.3, n1 = 123, direction = "greater", crit_value = log(1.2))
  expect_equal(
    binom_or_n(effect = log(1.5), effect_sd = 0.2, prob2 = 0.3, pos = target, direction = "greater", crit_value = log(1.2)),
    123,
    tolerance = 0.01
  )
})

test_that("binom_or crit_value reduces PoS", {
  expect_equal(binom_or(effect = log(2), effect_sd = 0.2, prob2 = 0.3, n1 = 200, direction = "greater"), 0.8351, tolerance = 1e-4)
  expect_equal(binom_or(effect = log(2), effect_sd = 0.2, prob2 = 0.3, n1 = 200, direction = "greater", crit_value = log(1.6)), 0.7794, tolerance = 1e-4)
})

test_that("binom_or decreases with larger effect_sd", {
  expect_equal(binom_or(effect = log(1.5), effect_sd = 0.1, prob2 = 0.3, n1 = 500, direction = "greater"), 0.8041, tolerance = 1e-4)
  expect_equal(binom_or(effect = log(1.5), effect_sd = 0.3, prob2 = 0.3, n1 = 500, direction = "greater"), 0.6684, tolerance = 1e-4)
})

test_that("binom_or increases when null_value is a non-inferiority margin", {
  expect_equal(binom_or(effect = log(1.5), effect_sd = 0.2, prob2 = 0.3, n1 = 300, direction = "greater", null_value = -log(1.1)), 0.7301, tolerance = 1e-4)
})

test_that("binom_or integration matches closed-form value (prior integration check)", {
  # Numerical integration check: integrate classical power over the prior must match the closed-form
  # PoS. SE depends on effect (through p1), so the closed-form formula fixes SE at the prior mean -
  # a small approximation. The integrate() result is the true value; tolerance covers this gap.
  effect = log(1.5); effect_sd = 0.3; prob2 = 0.3; n1 = 300; crit_value = log(1.2)

  integrated = integrate(
    function(db) binom_or(db, effect_sd = 0, prob2 = prob2, n1 = n1, direction = "greater", crit_value = crit_value) * dnorm(db, effect, effect_sd),
    lower = effect - 8 * effect_sd, upper = effect + 8 * effect_sd
  )$value

  expect_equal(
    integrated,
    binom_or(effect, effect_sd, prob2 = prob2, n1 = n1, direction = "greater", crit_value = crit_value),
    tolerance = 0.005
  )
})

test_that("binom_or one-sample equals simulated power when effect_sd = 0", {
  # Simulates the Wald test that binom_or models: reject when Wald z > qnorm(1-alpha),
  # using the true Fisher information SE (1/sqrt(n*p1*(1-p1)))
  set.seed(42)
  n1 = 100; effect = log(1.5); prob2 = 0.3; alpha = 0.05
  p1 = plogis(qlogis(prob2) + effect)
  x = matrix(rbinom(5000 * n1, 1, p1), nrow = 5000)
  p_hat = rowMeans(x)
  z = (log(p_hat / (1 - p_hat)) - log(prob2 / (1 - prob2))) / sqrt(1 / (n1 * p1 * (1 - p1)))
  power_sim = mean(z > qnorm(1 - alpha))
  expect_equal(power_sim, binom_or(effect, 0, prob2, n1, n2 = Inf, direction = "greater", alpha = 0.05), tolerance = 0.02)
})

test_that("binom_or_n one-sample roundtrip recovers n", {
  target = binom_or(effect = log(1.5), effect_sd = 0.2, prob2 = 0.3, n1 = 123, n2 = Inf, direction = "greater")
  expect_equal(
    binom_or_n(effect = log(1.5), effect_sd = 0.2, prob2 = 0.3, pos = target, n2 = Inf, direction = "greater"),
    123,
    tolerance = 0.01
  )
})


# binom_or_sim --------------------------------------------------------

test_that("binom_or_sim with dist_normal effect converges to closed-form PoS", {
  set.seed(42)
  expect_equal(
    binom_or_sim(distributional::dist_normal(log(1.5), 0.3), prob2 = 0.3, n1 = 300, direction = "greater", ndraws = 1e5),
    binom_or(effect = log(1.5), effect_sd = 0.3, prob2 = 0.3, n1 = 300, direction = "greater"),
    tolerance = 0.005
  )
})


# binom_rr ------------------------------------------------------------

test_that("binom_rr one-sample equals simulated Wald power when effect_sd = 0", {
  # Simulates the one-sample log-risk-ratio Wald test that binom_rr models:
  # reject when the estimate exceeds qnorm(1-alpha) * SE, using the true SE at p1.
  set.seed(42)
  n1 = 45; effect = log(1.5); prob2 = 0.3; alpha = 0.05
  p1 = prob2 * exp(effect)
  se = sqrt((1 - p1) / (n1 * p1))
  p_hat = rowMeans(matrix(rbinom(8000 * n1, 1, p1), nrow = 8000))
  p_hat[p_hat == 0] = NA
  z = log(p_hat / prob2) / se
  power_sim = mean(z > qnorm(1 - alpha), na.rm = TRUE)
  expect_equal(power_sim, binom_rr(effect, 0, prob2, n1, n2 = Inf, direction = "greater", alpha = 0.05), tolerance = 0.02)
})

test_that("binom_rr two-sample equals simulated Wald power when effect_sd = 0", {
  set.seed(123)
  n1 = 120; effect = log(1.5); prob2 = 0.3; alpha = 0.05
  p1 = prob2 * exp(effect)
  se = sqrt((1 - p1) / (n1 * p1) + (1 - prob2) / (n1 * prob2))
  ph1 = rowMeans(matrix(rbinom(2e4 * n1, 1, p1), nrow = 2e4))
  ph2 = rowMeans(matrix(rbinom(2e4 * n1, 1, prob2), nrow = 2e4))
  ph1[ph1 == 0] = NA; ph2[ph2 == 0] = NA
  power_sim = mean(log(ph1 / ph2) / se > qnorm(1 - alpha), na.rm = TRUE)
  expect_equal(power_sim, binom_rr(effect, 0, prob2, n1, direction = "greater", alpha = 0.05), tolerance = 0.02)
})

test_that("binom_rr_n roundtrip with crit_value recovers n", {
  target = binom_rr(effect = log(1.5), effect_sd = 0.2, prob2 = 0.3, n1 = 123, direction = "greater", crit_value = log(1.2))
  expect_equal(
    binom_rr_n(effect = log(1.5), effect_sd = 0.2, prob2 = 0.3, pos = target, direction = "greater", crit_value = log(1.2)),
    123,
    tolerance = 0.01
  )
})

test_that("binom_rr crit_value reduces PoS", {
  expect_equal(binom_rr(effect = log(1.5), effect_sd = 0.2, prob2 = 0.3, n1 = 300, direction = "greater"), 0.8005, tolerance = 1e-4)
  expect_equal(binom_rr(effect = log(1.5), effect_sd = 0.2, prob2 = 0.3, n1 = 300, direction = "greater", crit_value = log(1.3)), 0.7351, tolerance = 1e-4)
})

test_that("binom_rr decreases with larger effect_sd", {
  expect_equal(binom_rr(effect = log(1.5), effect_sd = 0.1, prob2 = 0.3, n1 = 150, direction = "greater"), 0.7139, tolerance = 1e-4)
  expect_equal(binom_rr(effect = log(1.5), effect_sd = 0.4, prob2 = 0.3, n1 = 300, direction = "greater"), 0.6785, tolerance = 1e-4)
})

test_that("binom_rr integration matches closed-form value (prior integration check)", {
  # SE depends on effect (through p1), so the closed-form formula fixes SE at the prior
  # mean - a small approximation. The integrate() result is the true value.
  # Low prob2 keeps prob1 = prob2 * exp(effect) < 1 across the integration range.
  effect = log(1.5); effect_sd = 0.2; prob2 = 0.1; n1 = 500; crit_value = log(1.2)

  integrated = integrate(
    function(db) binom_rr(db, effect_sd = 0, prob2 = prob2, n1 = n1, direction = "greater", crit_value = crit_value) * dnorm(db, effect, effect_sd),
    lower = effect - 8 * effect_sd, upper = effect + 8 * effect_sd
  )$value

  expect_equal(
    integrated,
    binom_rr(effect, effect_sd, prob2 = prob2, n1 = n1, direction = "greater", crit_value = crit_value),
    tolerance = 0.01
  )
})


# binom_rr_sim --------------------------------------------------------

test_that("binom_rr_sim with dist_normal effect converges to closed-form PoS", {
  set.seed(42)
  expect_equal(
    binom_rr_sim(distributional::dist_normal(log(1.5), 0.3), prob2 = 0.1, n1 = 450, direction = "greater", ndraws = 1e5),
    binom_rr(effect = log(1.5), effect_sd = 0.3, prob2 = 0.1, n1 = 450, direction = "greater"),
    tolerance = 0.005
  )
})


# binom_rd ------------------------------------------------------------

test_that("binom_rd equals power when effect_sd = 0", {
  skip_if_not_installed("pwrss")
  # pwrss with unpooled SE is the same unpooled Wald test that binom_rd models
  expect_equal(
    binom_rd(effect = 0.1, effect_sd = 0, prob2 = 0.3, n1 = 300, direction = "greater", alpha = 0.05),
    pwrss::power.z.twoprops(prob1 = 0.4, prob2 = 0.3, n2 = 300, alpha = 0.05,
      alternative = "one.sided", std.error = "unpooled", verbose = FALSE)$power,
    tolerance = 1e-4
  )
})

test_that("binom_rd equals power with unequal n when effect_sd = 0", {
  skip_if_not_installed("pwrss")
  expect_equal(
    binom_rd(effect = 0.1, effect_sd = 0, prob2 = 0.3, n1 = 240, n2 = 360, direction = "greater", alpha = 0.05),
    pwrss::power.z.twoprops(prob1 = 0.4, prob2 = 0.3, n2 = 360, n.ratio = 240 / 360, alpha = 0.05,
      alternative = "one.sided", std.error = "unpooled", verbose = FALSE)$power,
    tolerance = 1e-4
  )
})

test_that("binom_rd_n roundtrip with crit_value recovers n", {
  target = binom_rd(effect = 0.1, effect_sd = 0.03, prob2 = 0.3, n1 = 123, direction = "greater", crit_value = 0.05)
  expect_equal(
    binom_rd_n(effect = 0.1, effect_sd = 0.03, prob2 = 0.3, pos = target, direction = "greater", crit_value = 0.05),
    123,
    tolerance = 0.01
  )
})

test_that("binom_rd crit_value reduces PoS", {
  expect_equal(binom_rd(effect = 0.1, effect_sd = 0.03, prob2 = 0.3, n1 = 300, direction = "greater"), 0.6886, tolerance = 1e-4)
  expect_equal(binom_rd(effect = 0.1, effect_sd = 0.03, prob2 = 0.3, n1 = 300, direction = "greater", crit_value = 0.08), 0.6585, tolerance = 1e-4)
})

test_that("binom_rd decreases with larger effect_sd", {
  expect_equal(binom_rd(effect = 0.1, effect_sd = 0.01, prob2 = 0.3, n1 = 300, direction = "greater"), 0.7265, tolerance = 1e-4)
  expect_equal(binom_rd(effect = 0.1, effect_sd = 0.05, prob2 = 0.3, n1 = 400, direction = "greater"), 0.7153, tolerance = 1e-4)
})

test_that("binom_rd integration matches closed-form value (prior integration check)", {
  # SE depends on effect (through p1), so the closed-form formula fixes SE at the prior
  # mean - a small approximation. The integrate() result is the true value.
  effect = 0.1; effect_sd = 0.03; prob2 = 0.3; n1 = 300; crit_value = 0.05

  integrated = integrate(
    function(db) binom_rd(db, effect_sd = 0, prob2 = prob2, n1 = n1, direction = "greater", crit_value = crit_value) * dnorm(db, effect, effect_sd),
    lower = effect - 8 * effect_sd, upper = effect + 8 * effect_sd
  )$value

  expect_equal(
    integrated,
    binom_rd(effect, effect_sd, prob2 = prob2, n1 = n1, direction = "greater", crit_value = crit_value),
    tolerance = 0.005
  )
})


# binom_rd_sim --------------------------------------------------------

test_that("binom_rd_sim with dist_normal effect converges to closed-form PoS", {
  set.seed(42)
  expect_equal(
    binom_rd_sim(distributional::dist_normal(0.1, 0.03), prob2 = 0.3, n1 = 300, direction = "greater", ndraws = 1e5),
    binom_rd(effect = 0.1, effect_sd = 0.03, prob2 = 0.3, n1 = 300, direction = "greater"),
    tolerance = 0.005
  )
})


test_that("binom direction='less' mirrors 'greater' with groups swapped", {
  # Swapping groups (prob2 = prob1, n1 <-> n2) and negating effect/crit_value gives
  # the same SE and threshold, so the PoS is identical across directions.
  cases = list(
    list(fn = binom_or, effect = log(1.5), effect_sd = 0.2, direction = "greater", crit_value = log(1.4), prob1 = plogis(qlogis(0.3) + log(1.5))),
    list(fn = binom_rr, effect = log(1.4), effect_sd = 0.15, direction = "greater", crit_value = log(1.25), prob1 = 0.3 * 1.4),
    list(fn = binom_rd, effect = 0.1, effect_sd = 0.05, direction = "greater", crit_value = 0.08, prob1 = 0.4)
  )
  for (x in cases) {
    expect_equal(
      x$fn(x$effect, x$effect_sd, prob2 = 0.3, n1 = 400, n2 = 300, crit_value = x$crit_value, direction = "greater"),
      x$fn(-x$effect, x$effect_sd, prob2 = x$prob1, n1 = 300, n2 = 400, crit_value = -x$crit_value, direction = "less"),
      tolerance = 1e-10
    )
  }
})


# RBesT mix input to _sim() ------------------------------------------

test_that("binom_or_sim matches closed-form PoS with RBesT::mixnorm effect prior", {
  skip_if_not_installed("RBesT")
  set.seed(42)
  expect_equal(
    binom_or_sim(effect = RBesT::mixnorm(c(1, log(1.5), 0.3), sigma = 1), prob2 = 0.3, n1 = 300, direction = "greater", ndraws = 1e5),
    binom_or(effect = log(1.5), effect_sd = 0.3, prob2 = 0.3, n1 = 300, direction = "greater"),
    tolerance = 0.005
  )
})


# Impossible draws (prob1 outside (0, 1)) ------------------------------

test_that("_sim() drops draws with prob1 outside (0, 1), matching a truncated prior", {
  prior = distributional::dist_normal(log(1.5), 0.3)
  set.seed(1)
  expect_warning(
    dropped <- binom_rr_sim(effect = prior, prob2 = 0.5, n1 = 100, direction = "greater", ndraws = 2e5),
    "of draws had prob1 outside \\(0, 1\\) and were dropped"
  )
  set.seed(1)
  truncated = binom_rr_sim(effect = distributional::dist_truncated(prior, upper = log(2)), prob2 = 0.5, n1 = 100, direction = "greater", ndraws = 2e5)
  expect_equal(dropped, truncated, tolerance = 0.005)

  prior = distributional::dist_normal(0.15, 0.1)
  set.seed(2)
  expect_warning(dropped <- binom_rd_sim(effect = prior, prob2 = 0.8, n1 = 100, direction = "greater", ndraws = 2e5), "prob1 outside")
  set.seed(2)
  truncated = binom_rd_sim(effect = distributional::dist_truncated(prior, upper = 0.2 - 1e-12), prob2 = 0.8, n1 = 100, direction = "greater", ndraws = 2e5)
  expect_equal(dropped, truncated, tolerance = 0.005)

  # Dropped draws are kept in the draws output with power = NaN and success = NA
  d = suppressWarnings(binom_rd_sim(effect = prior, prob2 = 0.8, n1 = 100, direction = "greater", ndraws = 1e3, output = "draws"))
  expect_identical(is.nan(d$power), d$effect >= 0.2)
  expect_identical(is.na(d$success), d$effect >= 0.2)
})

test_that("impossible point inputs give NaN, an error in _n() and _sim()", {
  expect_true(is.nan(binom_rd(effect = 0.3, effect_sd = 0.1, prob2 = 0.8, n1 = 100, direction = "greater")))
  expect_true(is.nan(binom_rr(effect = log(2), effect_sd = 0.1, prob2 = 0.6, n1 = 100, direction = "greater")))
  expect_error(binom_rd_n(effect = 0.3, effect_sd = 0.1, prob2 = 0.8, pos = 0.8, direction = "greater"), "PoS is undefined")
  expect_error(binom_rd_sim(effect = 0.3, prob2 = 0.8, n1 = 100, direction = "greater", ndraws = 10), "All draws had prob1 outside")
  expect_no_warning(binom_rd_sim(effect = 0.1, prob2 = 0.3, n1 = 100, direction = "greater", ndraws = 10))
})
