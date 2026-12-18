test_that("normal_diff equals z-test power when effect_sd = 0", {
  # normal_diff uses a z critical value (resid_sd known); this tests the closed-form formula it implements.
  se = 0.9 * sqrt(2 / 100)
  expect_equal(
    normal_diff(effect = 0.3, effect_sd = 0, resid_sd = 0.9, n1 = 100, direction = "greater"),
    pnorm(0.3 / se - qnorm(0.975)),
    tolerance = 1e-10
  )
})

test_that("normal_diff is close to pwr (z vs t approximation)", {
  skip_if_not_installed("pwr")
  # pwr uses noncentral-t (resid_sd unknown); tolerance covers the z vs t gap at n = 100.
  expect_equal(
    normal_diff(effect = 0.3, effect_sd = 0, resid_sd = 0.9, n1 = 100, direction = "greater", alpha = 0.05),
    pwr::pwr.t.test(d = 0.3 / 0.9, n = 100, alternative = "greater")$power,
    tolerance = 0.004
  )
  expect_equal(
    normal_diff(effect = 0.3, effect_sd = 0, resid_sd = 0.9, n1 = 80, n2 = 120, direction = "greater", alpha = 0.05),
    pwr::pwr.t2n.test(d = 0.3 / 0.9, n1 = 80, n2 = 120, alternative = "greater")$power,
    tolerance = 0.004
  )
})

test_that("normal_diff_n corresponds to pwr when effect_sd = 0", {
  skip_if_not_installed("pwr")
  expect_equal(
    normal_diff_n(effect = 0.3, effect_sd = 0, resid_sd = 0.9, pos = 0.8, direction = "greater", alpha = 0.05),
    pwr::pwr.t.test(d = 0.3 / 0.9, power = 0.8, alternative = "greater")$n,
    tolerance = 0.007
  )
})

test_that("normal_diff_n roundtrip with crit_value recovers n", {
  target = normal_diff(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 123, direction = "greater", crit_value = 0.1)
  expect_equal(
    normal_diff_n(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, pos = target, direction = "greater", crit_value = 0.1),
    123,
    tolerance = 0.01
  )
})

test_that("normal_diff_n finds the smallest n when PoS peaks before its cap", {
  # effect < crit_value: PoS peaks at ~0.39 (n ~ 100) and falls towards the cap 0.31
  target = normal_diff(effect = 0.3, effect_sd = 0.1, resid_sd = 1, n1 = 40, direction = "greater", crit_value = 0.35)
  expect_equal(normal_diff_n(0.3, 0.1, 1, pos = target, direction = "greater", crit_value = 0.35), 40, tolerance = 0.01)
  expect_error(normal_diff_n(0.3, 0.1, 1, pos = 0.45, direction = "greater", crit_value = 0.35), "maximum achievable PoS")
  # Target already reached at the lower bound of `interval`
  expect_equal(normal_diff_n(effect = 5, effect_sd = 0, resid_sd = 1, pos = 0.8, direction = "greater"), 1)
})

test_that("normal_diff_n holds a 2:1 allocation when n2 is a function of n1", {
  target = normal_diff(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 150, n2 = 75, direction = "greater")
  expect_equal(
    normal_diff_n(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, pos = target, n2 = \(n1) n1 / 2, direction = "greater"),
    150,
    tolerance = 1e-4
  )
})

test_that("normal_diff two-sided formula equals power when effect_sd = 0", {
  skip_if_not_installed("pwr")
  # pwr uses noncentral-t; tolerance covers the z vs t gap (larger than one-sided: alpha/2 = 0.025).
  two_sided_pos = normal_diff(0.3, 0, 0.9, 100, direction = "greater", alpha = 0.025) +
                   normal_diff(0.3, 0, 0.9, 100, alpha = 0.025, direction = "less")
  expect_equal(
    two_sided_pos,
    pwr::pwr.t.test(d = 0.3 / 0.9, n = 100, alternative = "two.sided")$power,
    tolerance = 0.007
  )
})

test_that("normal_diff crit_value reduces PoS", {
  expect_equal(normal_diff(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 200, direction = "greater"), 0.7135, tolerance = 1e-4)
  expect_equal(normal_diff(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 200, direction = "greater", crit_value = 0.20), 0.6758, tolerance = 1e-4)
})

test_that("normal_diff invert treats non-significance as success", {
  args = list(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 100, direction = "greater")
  expect_equal(do.call(normal_diff, c(args, list(invert = TRUE))),
               1 - do.call(normal_diff, args))
  expect_error(do.call(normal_diff, c(args, list(crit_value = 0.1, invert = TRUE))),
               "requires `crit_value = null_value`")
})


test_that("normal_diff decreases with larger effect_sd", {
  expect_equal(normal_diff(effect = 0.3, effect_sd = 0.1, resid_sd = 0.9, n1 = 200, direction = "greater"), 0.8209, tolerance = 1e-4)
  expect_equal(normal_diff(effect = 0.3, effect_sd = 0.3, resid_sd = 0.9, n1 = 200, direction = "greater"), 0.6534, tolerance = 1e-4)
})

test_that("normal_diff increases when null_value is a non-inferiority margin", {
  expect_equal(normal_diff(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 100, direction = "greater", null_value = -0.1), 0.7373, tolerance = 1e-4)
})

test_that("normal_diff integration matches closed-form value (prior integration check)", {
  # Numerical integration check: integrate power over the prior must match the closed-form
  # PoS. SE is constant (independent of effect), so the closed-form formula involves no plug-in
  # approximation, and a tight tolerance is appropriate.
  effect = 0.3; effect_sd = 0.2; resid_sd = 0.9; n1 = 100; crit_value = 0.1

  integrated = integrate(
    function(db) normal_diff(db, effect_sd = 0, resid_sd = resid_sd, n1 = n1, direction = "greater", crit_value = crit_value) * dnorm(db, effect, effect_sd),
    lower = -Inf, upper = Inf
  )$value

  expect_equal(
    integrated,
    normal_diff(effect, effect_sd, resid_sd = resid_sd, n1 = n1, direction = "greater", crit_value = crit_value),
    tolerance = 1e-5
  )
})

test_that("normal_diff one-sample equals power.t.test when effect_sd = 0", {
  # Uses df = Inf (z-approximation) vs exact df = n1-1; tolerance covers this for n1 = 60
  expect_equal(
    normal_diff(effect = 0.3, effect_sd = 0, resid_sd = 0.9, n1 = 60, n2 = Inf, direction = "greater", alpha = 0.05),
    power.t.test(delta = 0.3, sd = 0.9, n = 60, type = "one.sample", alternative = "one.sided")$power,
    tolerance = 0.01
  )
})

test_that("normal_diff_n one-sample corresponds to power.t.test when effect_sd = 0", {
  expect_equal(
    normal_diff_n(effect = 0.3, effect_sd = 0, resid_sd = 0.9, pos = 0.8, n2 = Inf, direction = "greater", alpha = 0.05),
    power.t.test(delta = 0.3, sd = 0.9, power = 0.8, type = "one.sample", alternative = "one.sided")$n,
    tolerance = 0.05
  )
})


# normal_diff_sim -----------------------------------------------------

test_that("normal_diff_sim with dist_normal effect converges to closed-form PoS", {
  set.seed(42)
  expect_equal(
    normal_diff_sim(distributional::dist_normal(0.3, 0.2), resid_sd = 0.9, n1 = 100, direction = "greater", ndraws = 1e5),
    normal_diff(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 100, direction = "greater"),
    tolerance = 0.005
  )
})


# RBesT external PoS validation ----------------------------------------
# RBesT uses a one-sample normal model with known resid_sd. To match the two-sample
# z-test in normal_diff, set sigma_eff = resid_sd * sqrt(2) (SD of the difference).
# An approximate flat analysis prior and a normal design prior N(effect, effect_sd^2)
# are used. The flat prior uses resid_sd = 1e6 (not exactly improper), introducing
# a small numerical discrepancy (~5e-5); tolerance is set accordingly.

test_that("normal_diff two-sample PoS matches RBesT pos1S (two-sample setup)", {
  skip_if_not_installed("RBesT")
  effect = 0.8; effect_sd = 0.3; resid_sd = 2; n1 = 100; alpha = 0.025
  sigma_eff = resid_sd * sqrt(2)
  flat     = RBesT::mixnorm(c(1, 0, 1e6), sigma = sigma_eff)
  dprior   = RBesT::mixnorm(c(1, effect, effect_sd), sigma = sigma_eff)
  dec      = RBesT::decision1S(pc = 1 - alpha, 0, lower.tail = FALSE)
  pos_rbest = RBesT::pos1S(flat, n = n1, decision = dec, sigma = sigma_eff)(dprior)
  expect_equal(
    normal_diff(effect = effect, effect_sd = effect_sd, resid_sd = resid_sd, n1 = n1, direction = "greater", alpha = alpha),
    pos_rbest,
    tolerance = 1e-4
  )
})

test_that("normal_diff one-sample PoS matches RBesT pos1S (one-sample setup)", {
  skip_if_not_installed("RBesT")
  effect = 0.3; effect_sd = 0.2; resid_sd = 0.9; n1 = 100; alpha = 0.05
  sigma_eff = resid_sd
  flat     = RBesT::mixnorm(c(1, 0, 1e6), sigma = sigma_eff)
  dprior   = RBesT::mixnorm(c(1, effect, effect_sd), sigma = sigma_eff)
  dec      = RBesT::decision1S(pc = 1 - alpha, 0, lower.tail = FALSE)
  pos_rbest = RBesT::pos1S(flat, n = n1, decision = dec, sigma = sigma_eff)(dprior)
  expect_equal(
    normal_diff(effect = effect, effect_sd = effect_sd, resid_sd = resid_sd, n1 = n1, direction = "greater", alpha = alpha, n2 = Inf),
    pos_rbest,
    tolerance = 1e-4
  )
})

test_that("normal_diff direction='less' mirrors 'greater' with signs flipped", {
  # Superiority (symmetric null): PoS is identical under sign flip
  expect_equal(
    normal_diff(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 120, direction = "greater"),
    normal_diff(effect = -0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 120, direction = "less"),
    tolerance = 1e-10
  )
  # Non-inferiority: mirror requires negating effect, null_value and crit_value
  expect_equal(
    normal_diff(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 120, null_value = 0.1, crit_value = 0.15, direction = "greater"),
    normal_diff(effect = -0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 120, null_value = -0.1, crit_value = -0.15, direction = "less"),
    tolerance = 1e-10
  )
})

test_that("normal_diff direction flows through _n and _sim", {
  expect_equal(
    normal_diff_n(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, pos = 0.8, direction = "greater"),
    normal_diff_n(effect = -0.3, effect_sd = 0.2, resid_sd = 0.9, pos = 0.8, direction = "less"),
    tolerance = 1e-6
  )
  set.seed(1)
  expect_equal(
    normal_diff_sim(effect = distributional::dist_normal(-0.3, 0.2), resid_sd = 0.9, n1 = 120, direction = "less", ndraws = 1e5),
    normal_diff(effect = -0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 120, direction = "less"),
    tolerance = 0.005
  )
})


# RBesT mix input to _sim() ------------------------------------------

test_that("normal_diff_sim matches closed-form PoS with RBesT::mixnorm effect prior", {
  skip_if_not_installed("RBesT")
  set.seed(42)
  expect_equal(
    normal_diff_sim(effect = RBesT::mixnorm(c(1, 0.3, 0.2), sigma = 1), resid_sd = 0.9, n1 = 100, direction = "greater", ndraws = 1e5),
    normal_diff(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 100, direction = "greater"),
    tolerance = 0.005
  )
})


# bayesmeta fit input to _sim() -------------------------------------------

# All family *_sim() functions draw their inputs through .draw_param().
test_that("normal_diff_sim samples the posterior predictive bayesmeta effect", {
  skip_if_not_installed("bayesmeta")
  fit = bayesmeta_fit()

  set.seed(42)
  actual = normal_diff_sim(fit, resid_sd = 0.9, n1 = 100, crit_value = -0.1,
                           direction = "less", ndraws = 1000)
  set.seed(42)
  support = fit$support
  component = sample.int(nrow(support), 1000, replace = TRUE, prob = support[, "weight"])
  theta = rnorm(1000, support[component, "mean"], support[component, "sd.pred"])
  expected = mean(normal_diff(theta, effect_sd = 0, resid_sd = 0.9, n1 = 100,
                              crit_value = -0.1, direction = "less"))

  expect_equal(actual, expected)
})

test_that("normal_diff_sim matches bayesmeta's Gaussian posterior predictive mixture", {
  skip_if_not_installed("bayesmeta")
  fit = bayesmeta_fit()
  support = fit$support
  expected = sum(support[, "weight"] * normal_diff(
    effect = support[, "mean"], effect_sd = support[, "sd.pred"],
    resid_sd = 0.9, n1 = 100, crit_value = -0.1, direction = "less"
  ))

  set.seed(42)
  actual = normal_diff_sim(fit, resid_sd = 0.9, n1 = 100, crit_value = -0.1,
                           direction = "less", ndraws = 2000)

  expect_equal(actual, expected, tolerance = 0.04)
})

test_that("normal_diff_sim plots a posterior predictive bayesmeta fit", {
  skip_if_not_installed("bayesmeta")
  pdf(NULL)
  on.exit(dev.off())

  expect_no_error(
    normal_diff_sim(bayesmeta_fit(), resid_sd = 0.9, n1 = 100,
                    crit_value = -0.1, direction = "less", ndraws = 100, plot = TRUE)
  )
})

test_that("normal_diff equals RBesT with a flat analysis prior (oc2S power, pos2S PoS)", {
  skip_if_not_installed("RBesT")
  flat = RBesT::mixnorm(c(1, 0, 1e3), sigma = 1)  # flat analysis prior
  n1 = 60; n2 = 40
  oc = function(decision, effect) {
    RBesT::oc2S(flat, flat, n1, n2, decision, sigma1 = 1, sigma2 = 1)(effect, 0)
  }

  # Significance only: decision2S(1 - alpha, null_value)
  sig = RBesT::decision2S(0.975, 0, lower.tail = FALSE)
  expect_equal(normal_diff(0.5, 0, 1, n1, n2, direction = "greater"), oc(sig, 0.5), tolerance = 1e-4)

  # Non-inferiority margin
  ni = RBesT::decision2S(0.975, -0.2, lower.tail = FALSE)
  expect_equal(normal_diff(0, 0, 1, n1, n2, direction = "greater", null_value = -0.2), oc(ni, 0), tolerance = 1e-4)

  # Dual criterion: the relevance criterion is decision2S(0.5, crit_value), in both directions
  dual = RBesT::decision2S(c(0.975, 0.5), c(0, 0.3), lower.tail = FALSE)
  expect_equal(normal_diff(0.5, 0, 1, n1, n2, direction = "greater", crit_value = 0.3), oc(dual, 0.5), tolerance = 1e-4)
  dual_less = RBesT::decision2S(c(0.975, 0.5), c(0, -0.3), lower.tail = TRUE)
  expect_equal(normal_diff(-0.5, 0, 1, n1, n2, direction = "less", crit_value = -0.3),
               oc(dual_less, -0.5), tolerance = 1e-4)

  # PoS: design prior on the group 1 mean, group 2 mean known
  pos2S = RBesT::pos2S(flat, flat, n1, n2, dual, sigma1 = 1, sigma2 = 1)
  expect_equal(normal_diff(0.5, 0.2, 1, n1, n2, direction = "greater", crit_value = 0.3),
               pos2S(RBesT::mixnorm(c(1, 0.5, 0.2), sigma = 1), RBesT::mixnorm(c(1, 0, 1e-6), sigma = 1)),
               tolerance = 1e-4)
})
