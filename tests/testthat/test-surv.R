# surv_hr ----------------------------------------------------------
# Note: events1/events2 are event counts (not participants) - see ?surv_hr.

test_that("surv_hr with events split by randomization ratio equals rpact (Schoenfeld)", {
  skip_if_not_installed("rpact")
  effect = log(0.75); events1 = 160; events2 = 80; alpha = 0.025

  design      = rpact::getDesignGroupSequential(kMax = 1, alpha = alpha, sided = 1)
  rpact_power = rpact::getPowerSurvival(
    design                 = design,
    hazardRatio            = exp(effect),
    directionUpper         = FALSE,
    allocationRatioPlanned = events1 / events2,
    maxNumberOfEvents      = events1 + events2,
    maxNumberOfSubjects    = 100000  # large and otherwise unused; only maxNumberOfEvents drives Schoenfeld power
  )$overallReject

  expect_equal(
    surv_hr(effect = effect, effect_sd = 0, events1 = events1, events2 = events2, direction = "less", alpha = alpha),
    rpact_power,
    tolerance = 1e-6
  )
})

test_that("surv_hr crit_value reduces PoS", {
  expect_equal(surv_hr(log(0.65), 0.2, events1 = 150, direction = "less"), 0.81202, tolerance = 1e-4)
  expect_equal(surv_hr(log(0.65), 0.2, events1 = 150, direction = "less", crit_value = log(0.72)), 0.67107, tolerance = 1e-4)
})

test_that("surv_hr decreases with larger effect_sd", {
  expect_equal(surv_hr(log(0.65), 0.1, events1 = 150, direction = "less"), 0.90964, tolerance = 1e-4)
  expect_equal(surv_hr(log(0.65), 0.35, events1 = 150, direction = "less"), 0.71048, tolerance = 1e-4)
})

test_that("surv_hr increases when null_value is a non-inferiority margin", {
  expect_equal(surv_hr(log(0.8), 0.2, events1 = 150, direction = "less", null_value = log(1.25)), 0.82958, tolerance = 1e-4)
})

test_that("surv_hr increases with more events", {
  expect_equal(surv_hr(log(0.65), 0.2, events1 = 120, direction = "less"), 0.77238, tolerance = 1e-4)
  expect_equal(surv_hr(log(0.65), 0.2, events1 = 200, direction = "less"), 0.85314, tolerance = 1e-4)
})

test_that("surv_hr integration matches closed-form value (prior integration check)", {
  # SE does not depend on `effect`, so the closed form involves no plug-in approximation and the tolerance can be tight.
  effect = log(0.7); effect_sd = 0.3; events1 = 150; crit_value = log(0.8)

  integrated = integrate(
    function(db) surv_hr(db, effect_sd = 0, events1 = events1, direction = "less", crit_value = crit_value) *
      dnorm(db, effect, effect_sd),
    lower = effect - 8 * effect_sd, upper = effect + 8 * effect_sd
  )$value

  expect_equal(
    integrated,
    surv_hr(effect, effect_sd, events1 = events1, direction = "less", crit_value = crit_value),
    tolerance = 1e-6
  )
})


test_that("surv_hr one-sample matches exact exponential power when effect_sd = 0", {
  # With d events from Exp(rate = HR) vs a known rate 1, total time T ~ Gamma(d, HR)
  # and the test rejects when log(d/T) * sqrt(d) < qnorm(alpha). Gap ~0.015 is the Wald approximation.
  d = 60; hr = 0.7; alpha = 0.05
  exact = pgamma(d * exp(qnorm(1 - alpha) / sqrt(d)), shape = d, rate = hr, lower.tail = FALSE)
  expect_equal(surv_hr(log(hr), 0, events1 = d, events2 = Inf, direction = "less", alpha = alpha), exact, tolerance = 0.02)
})

test_that("surv_hr with the expected event split matches the Cox Wald test under rare events", {
  # Rare events: Cox information = D * q * (1 - q) with q = pi * HR / (pi * HR + 1 - pi)
  hr = 0.5; pi1 = 1 / 3; D = 60; q = pi1 * hr / (pi1 * hr + 1 - pi1)
  expect_equal(
    surv_hr(log(hr), 0, events1 = q * D, events2 = (1 - q) * D, direction = "less"),
    pnorm(-log(hr) * sqrt(D * q * (1 - q)) - qnorm(0.975)),
    tolerance = 1e-10
  )
})


# surv_hr_n --------------------------------------------------------

test_that("surv_hr_n roundtrip recovers events1", {
  target = surv_hr(log(0.7), 0.2, events1 = 250, direction = "less", crit_value = log(0.8))
  expect_equal(
    surv_hr_n(log(0.7), 0.2, pos = target, direction = "less", crit_value = log(0.8)),
    250,
    tolerance = 0.1
  )
})

test_that("surv_hr_n with a 2:1 event split corresponds to rpact when effect_sd = 0", {
  skip_if_not_installed("rpact")
  effect = log(0.7); alpha = 0.05; target = 0.8

  events1 = surv_hr_n(effect, 0, pos = target, direction = "less", alpha = alpha, events2 = \(e1) e1 / 2)

  design      = rpact::getDesignGroupSequential(kMax = 1, alpha = alpha, sided = 1)
  rpact_power = rpact::getPowerSurvival(
    design                 = design,
    hazardRatio            = exp(effect),
    directionUpper         = FALSE,
    allocationRatioPlanned = 2,
    maxNumberOfEvents      = 1.5 * events1,
    maxNumberOfSubjects    = 100000
  )$overallReject

  expect_equal(rpact_power, target, tolerance = 0.005)
})


# surv_hr_sim ------------------------------------------------------

test_that("surv_hr_sim with dist_normal effect converges to closed-form PoS", {
  set.seed(42)
  expect_equal(
    surv_hr_sim(distributional::dist_normal(log(0.7), 0.3), events1 = 150, direction = "less", ndraws = 1e5),
    surv_hr(effect = log(0.7), effect_sd = 0.3, events1 = 150, direction = "less"),
    tolerance = 0.01
  )
})

test_that("surv_hr direction='greater' mirrors 'less' with negated effect", {
  # SE does not depend on effect/direction, so negating effect and flipping
  # direction is an exact mirror.
  expect_equal(
    surv_hr(effect = log(0.6), effect_sd = 0.2, events1 = 150, direction = "less"),
    surv_hr(effect = -log(0.6), effect_sd = 0.2, events1 = 150, direction = "greater"),
    tolerance = 1e-10
  )
})


# RBesT mix input to _sim() ------------------------------------------

test_that("surv_hr_sim matches closed-form PoS with RBesT::mixnorm effect prior", {
  skip_if_not_installed("RBesT")
  set.seed(42)
  expect_equal(
    surv_hr_sim(effect = RBesT::mixnorm(c(1, log(0.7), 0.3), sigma = 1), events1 = 150, direction = "less", ndraws = 1e5),
    surv_hr(effect = log(0.7), effect_sd = 0.3, events1 = 150, direction = "less"),
    tolerance = 0.01
  )
})
