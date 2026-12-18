test_that("a single unit matches its family function with and without inversion", {
  for (family in names(family_cases)) {
    args = c(family_cases[[family]], effect_sd = 0.2)
    unit = c(list(fn = get(family)), args)
    pos = do.call(family, args)
    expect_equal(joint(list(s = list(e = unit))), pos, label = family)
    unit$invert = TRUE
    expect_equal(joint(list(s = list(e = unit))), 1 - pos, label = family)
  }
})

test_that("joint rejects an inverted endpoint with a distinct crit_value", {
  studies = list(
    study_a = list(ep = list(fn = normal_diff, effect = 0.3, effect_sd = 0.2,
                             resid_sd = 0.9, n1 = 100, direction = "greater", crit_value = 0.1, invert = TRUE))
  )
  expect_error(joint(studies), "requires `crit_value = null_value`")
  studies_sim = list(
    study_a = list(ep = list(fn = normal_diff, effect = distributional::dist_normal(0.3, 0.2),
                             resid_sd = 0.9, n1 = 100, direction = "greater", crit_value = 0.1, invert = TRUE))
  )
  expect_error(joint_sim(studies_sim, ndraws = 10), "requires `crit_value = null_value`")
})

test_that("joint_sim honors invert and matches closed-form joint", {
  # One efficacy endpoint plus one inverted (anti-success) endpoint, correlated.
  studies = list(study_a = list(
    eff = list(fn = normal_diff, effect = 0.3, effect_sd = 0.10, resid_sd = 1, n1 = 300, direction = "greater"),
    saf = list(fn = negbin_rr, effect = log(1.1), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5, n1 = 300, direction = "less", invert = TRUE)
  ))
  studies_sim = list(study_a = list(
    eff = list(fn = normal_diff, effect = distributional::dist_normal(0.3, 0.10), resid_sd = 1, n1 = 300, direction = "greater"),
    saf = list(fn = negbin_rr, effect = distributional::dist_normal(log(1.1), 0.15), mean2 = 1.2, dispersion = 0.5, n1 = 300, direction = "less", invert = TRUE)
  ))
  cor_e = matrix(c(1, 0.4, 0.4, 1), 2, 2, dimnames = list(c("eff", "saf"), c("eff", "saf")))

  set.seed(1)
  expect_equal(
    joint_sim(studies_sim, cor_estimate = cor_e, cor_effect = cor_e, ndraws = 2e5),
    joint(studies, cor_estimate = cor_e, cor_effect = cor_e),
    tolerance = 0.01
  )
})

test_that("joint with effect_sd = 0 equals the product of classical powers", {
  # Two independent studies, shared endpoint. With effect_sd = 0 the true effect
  # is deterministic, so the joint PoS is the product of the classical
  # powers - each of which is validated against rpact elsewhere.
  studies = list(
    study_a = list(ep = list(fn = surv_hr, effect = log(0.7), effect_sd = 0, events1 = 160, direction = "less")),
    study_b = list(ep = list(fn = surv_hr, effect = log(0.7), effect_sd = 0, events1 = 160, direction = "less"))
  )
  p = surv_hr(effect = log(0.7), effect_sd = 0, events1 = 160, direction = "less")
  expect_equal(joint(studies, cor_study = 1), p^2, tolerance = 1e-6)
})

test_that("joint reduces to the product of marginals when units are independent", {
  # Different families, no shared effect (cor_study = 0) and no endpoint correlation
  studies = list(
    study_a = list(ep = list(fn = normal_diff, effect = 0.4, effect_sd = 0.10, resid_sd = 1, n1 = 100, direction = "greater")),
    study_b = list(ep = list(fn = negbin_rr, effect = log(0.8), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5, n1 = 300, direction = "less"))
  )
  p1 = normal_diff(effect = 0.4, effect_sd = 0.10, resid_sd = 1, n1 = 100, direction = "greater")
  p2 = negbin_rr(effect = log(0.8), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5, n1 = 300, direction = "less")
  expect_equal(joint(studies, cor_estimate = 0, cor_study = 0), p1 * p2, tolerance = 1e-6)
})

test_that("joint passes per-entry null_value and crit_value to each unit", {
  # Independent units (cor = 0) so the joint PoS is the product of marginals.
  # Each entry carries different criteria: one crit_value only, one null_value
  # only, one both. Equality to the product confirms they flow through per unit.
  studies = list(
    study_a = list(ep = list(fn = normal_diff, effect = 0.4, effect_sd = 0.10, resid_sd = 1, n1 = 110, direction = "greater", crit_value = 0.2)),
    study_b = list(ep = list(fn = negbin_rr, effect = log(0.8), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5, n1 = 150, direction = "less", null_value = log(1.25))),
    study_c = list(ep = list(fn = binom_or, effect = log(1.5), effect_sd = 0.20, prob2 = 0.3, n1 = 450, direction = "greater", null_value = log(1.1), crit_value = log(1.2)))
  )
  p1 = normal_diff(effect = 0.4, effect_sd = 0.10, resid_sd = 1, n1 = 110, direction = "greater", crit_value = 0.2)
  p2 = negbin_rr(effect = log(0.8), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5, n1 = 150, direction = "less", null_value = log(1.25))
  p3 = binom_or(effect = log(1.5), effect_sd = 0.20, prob2 = 0.3, n1 = 450, direction = "greater", null_value = log(1.1), crit_value = log(1.2))
  expect_equal(joint(studies, cor_estimate = 0, cor_study = 0), p1 * p2 * p3, tolerance = 1e-6)
})

test_that("joint matches a participant-level simulation with distinct effect and sampling correlations", {
  # Independent of package internals: draw true effects correlated by rho_effect,
  # then participant outcomes correlated by rho_participant per arm, and apply two
  # one-sided z-tests.
  rho_effect = 0.9; rho_participant = 0.3; n = 100; ndraws = 2e4
  resid_sd = c(0.7, 1.4); effect = c(0.3, 0.6); effect_sd = c(0.1, 0.15)
  set.seed(11)
  z = matrix(rnorm(2 * ndraws), ndraws)
  true1 = effect[1] + effect_sd[1] * z[, 1]
  true2 = effect[2] + effect_sd[2] * (rho_effect * z[, 1] + sqrt(1 - rho_effect^2) * z[, 2])
  arm_means = function(mean1, mean2) {
    y1 = matrix(rnorm(n * ndraws), n)
    y2 = rho_participant * y1 + sqrt(1 - rho_participant^2) * matrix(rnorm(n * ndraws), n)
    cbind(mean1 + resid_sd[1] * colMeans(y1), mean2 + resid_sd[2] * colMeans(y2))
  }
  diff = arm_means(true1, true2) - arm_means(0, 0)
  se = resid_sd * sqrt(2 / n)
  sim = mean(diff[, 1] / se[1] > qnorm(0.975) & diff[, 2] / se[2] > qnorm(0.975))

  studies = list(study_a = list(
    e1 = list(fn = normal_diff, effect = effect[1], effect_sd = effect_sd[1], resid_sd = resid_sd[1], n1 = n, direction = "greater"),
    e2 = list(fn = normal_diff, effect = effect[2], effect_sd = effect_sd[2], resid_sd = resid_sd[2], n1 = n, direction = "greater")
  ))
  expect_equal(joint(studies, cor_estimate = rho_participant, cor_effect = rho_effect), sim, tolerance = 0.02)
  # The effect correlation matters: ignoring it, or reusing the participant-level
  # correlation for it, is clearly off.
  expect_gt(abs(joint(studies, cor_estimate = rho_participant, cor_effect = 0) - sim), 0.025)
  expect_gt(abs(joint(studies, cor_estimate = rho_participant, cor_effect = rho_participant) - sim), 0.015)
})

test_that("cor_effect is required only when it affects the result", {
  two_endpoints = function(sd2) list(study_a = list(
    e1 = list(fn = normal_diff, effect = 0.3, effect_sd = 0.1, resid_sd = 1, n1 = 200, direction = "greater"),
    e2 = list(fn = normal_diff, effect = 0.3, effect_sd = sd2, resid_sd = 1, n1 = 200, direction = "greater")
  ))
  # Two endpoints with uncertain effects: must be stated
  expect_error(joint(two_endpoints(0.1), cor_estimate = 0.5), "`cor_effect` must be given")
  expect_error(joint(two_endpoints(0.1), cor_estimate = 0.5, output = "units"), "`cor_effect` must be given")
  # Only one uncertain effect: not needed, and any value gives the same result
  expect_equal(joint(two_endpoints(0), cor_estimate = 0.5),
               joint(two_endpoints(0), cor_estimate = 0.5, cor_effect = 0.9), tolerance = 1e-6)
  # Different endpoints in independent studies: not needed
  ragged = list(
    study_a = list(e1 = list(fn = normal_diff, effect = 0.3, effect_sd = 0.1, resid_sd = 1, n1 = 200, direction = "greater")),
    study_b = list(e2 = list(fn = normal_diff, effect = 0.3, effect_sd = 0.1, resid_sd = 1, n1 = 200, direction = "greater"))
  )
  expect_error(joint(ragged), "`cor_effect` must be given")
  expect_equal(joint(ragged, cor_study = 0), normal_diff(0.3, 0.1, 1, 200, direction = "greater")^2, tolerance = 1e-6)

  # Same rule in joint_sim(), where "uncertain" means a prior on `effect`
  sim_endpoints = function(effect2) list(study_a = list(
    e1 = list(fn = normal_diff, effect = distributional::dist_normal(0.3, 0.1), resid_sd = 1, n1 = 200, direction = "greater"),
    e2 = list(fn = normal_diff, effect = effect2, resid_sd = 1, n1 = 200, direction = "greater")
  ))
  expect_error(joint_sim(sim_endpoints(distributional::dist_normal(0.3, 0.1)), cor_estimate = 0.5, ndraws = 10),
               "`cor_effect` must be given")
  expect_error(joint_sim(sim_endpoints(distributional::dist_normal(0.3, 0.1)), cor_estimate = 0.5, ndraws = 10, output = "units"),
               "`cor_effect` must be given")
  expect_no_error(joint_sim(sim_endpoints(0.3), cor_estimate = 0.5, ndraws = 10))
})

test_that("cor_estimate is required only when a study has two or more endpoints", {
  ep = list(fn = normal_diff, effect = 0.3, effect_sd = 0, resid_sd = 1, n1 = 200, direction = "greater")
  expect_error(joint(list(s = list(a = ep, b = ep))), "`cor_estimate` must be given when a study has two or more endpoints")
  sim_ep = ep[names(ep) != "effect_sd"]
  expect_error(joint_sim(list(s = list(a = sim_ep, b = sim_ep)), ndraws = 10), "`cor_estimate` must be given")
  # One endpoint per study, or the same endpoint in several studies: not needed
  expect_no_error(joint(list(s1 = list(a = ep), s2 = list(a = ep))))
  expect_no_error(joint(list(s1 = list(a = ep), s2 = list(b = ep))))
})

test_that("joint_sim accepts RBesT mixture priors", {
  skip_if_not_installed("RBesT")
  prior = RBesT::mixnorm(c(1, 0.3, 0.1))
  set.seed(1)
  ep = list(fn = normal_diff, effect = prior, resid_sd = 1, n1 = 200, direction = "greater")
  p = joint_sim(list(s = list(e = ep)), ndraws = 1e5)
  expect_equal(p, normal_diff(0.3, 0.1, 1, 200, direction = "greater"), tolerance = 0.01)
  expect_error(joint_sim(list(s1 = list(a = ep), s2 = list(a = ep))), "cor_study")
  expect_error(joint_sim(list(s = list(a = ep, b = ep)), cor_estimate = 0), "cor_effect")
})

test_that("cor_study must be given only when it affects the result", {
  two_studies = function(sd2) list(
    study_a = list(e = list(fn = normal_diff, effect = 0.3, effect_sd = 0.1, resid_sd = 1, n1 = 200, direction = "greater")),
    study_b = list(e = list(fn = normal_diff, effect = 0.3, effect_sd = sd2, resid_sd = 1, n1 = 200, direction = "greater"))
  )
  # Two studies with uncertain effects on the same endpoint: must be stated
  expect_error(joint(two_studies(0.1)), "`cor_study` must be given")
  expect_error(joint(two_studies(0.1), output = "units"), "`cor_study` must be given")
  expect_error(joint_sim(list(
    study_a = list(e = list(fn = normal_diff, effect = distributional::dist_normal(0.3, 0.1), resid_sd = 1, n1 = 200, direction = "greater")),
    study_b = list(e = list(fn = normal_diff, effect = distributional::dist_normal(0.3, 0.1), resid_sd = 1, n1 = 200, direction = "greater"))
  ), ndraws = 10), "`cor_study` must be given")
  # Only one uncertain effect: not needed, and any value gives the same result
  expect_equal(joint(two_studies(0)), joint(two_studies(0), cor_study = 0.3), tolerance = 1e-6)
  # Different endpoints with independent effects: not needed
  ragged = list(
    study_a = list(e1 = list(fn = normal_diff, effect = 0.3, effect_sd = 0.1, resid_sd = 1, n1 = 200, direction = "greater")),
    study_b = list(e2 = list(fn = normal_diff, effect = 0.3, effect_sd = 0.1, resid_sd = 1, n1 = 200, direction = "greater"))
  )
  expect_equal(joint(ragged, cor_effect = 0), normal_diff(0.3, 0.1, 1, 200, direction = "greater")^2, tolerance = 1e-6)
})

test_that("joint_sim rejects effect_sd instead of silently ignoring it", {
  studies = list(study_a = list(ep = list(fn = normal_diff, effect = 0.3, effect_sd = 0.3, resid_sd = 1, n1 = 200, direction = "greater")))
  expect_error(joint_sim(studies, ndraws = 10), "`effect_sd` is not supported.*study_a\\$ep")
  expect_error(joint_sim(studies, ndraws = 10, output = "units"), "`effect_sd` is not supported")
})

test_that("joint and joint_sim reject vector parameters instead of truncating them", {
  unit = function(...) list(s = list(e = modifyList(list(fn = normal_diff, effect = 0.3, resid_sd = 1, n1 = 200, direction = "greater"), list(...))))
  expect_error(joint(unit(n1 = c(10, 200), effect_sd = 0)), "`n1` in s\\$e must be a single value")
  expect_error(joint(unit(effect_sd = c(0.1, 0.5))), "`effect_sd` in s\\$e must be a single value")
  expect_error(joint(unit(effect = distributional::dist_normal(0.3, 0.1), effect_sd = 0)), "use joint_sim\\(\\) for priors")
  expect_error(joint_sim(unit(effect = c(0.3, 3)), ndraws = 10), "`effect` in s\\$e must be a single value or a prior")
  expect_error(joint_sim(unit(direction = c("less", "greater")), ndraws = 10), "`direction` in s\\$e must be a single value\\.")
  expect_error(joint(list(s = list(e = list(effect = 0.3, resid_sd = 1, n1 = 200)))), "`fn` is missing in s\\$e")
  expect_error(joint(unit()), "`effect_sd` is missing in s\\$e")
  expect_error(joint_sim(unit(effect = distributional::dist_normal(c(0, 1), 0.1))), "single distribution")
  expect_error(joint_sim(unit(effect = distributional::dist_sample(list(1:3, 4:6)))), "single distribution")
  expect_error(joint_sim(unit(effect = distributional::dist_sample(list(matrix(1:6, 3))))), "univariate")
})

test_that("joint and joint_sim require at least one endpoint even for unit summaries", {
  expect_error(joint(list()), "at least one endpoint")
  expect_error(joint(list(), output = "units"), "at least one endpoint")
  expect_error(joint_sim(list(), output = "units"), "at least one endpoint")
})

test_that("studies and endpoints must be named", {
  ep = list(fn = normal_diff, effect = 0.3, resid_sd = 1, n1 = 200, direction = "greater")
  expect_error(joint(list(list(e = ep))), "named list of studies")
  expect_error(joint(list(s = list(ep))), "named list of studies")
  expect_error(joint(list(s = list(e = ep, ep))), "named list of studies")
  expect_error(joint_sim(list(s = list(e = ep), s = list(e = ep)), output = "units"), "Study names must be unique")
  expect_error(joint_sim(list(s = list(e = ep, e = ep))), "Endpoint names must be unique")
})

test_that("scalar correlations must have length 1", {
  ep = list(fn = normal_diff, effect = 0.3, effect_sd = 0, resid_sd = 1, n1 = 200, direction = "greater")
  expect_error(joint(list(s1 = list(e = ep), s2 = list(e = ep)), cor_study = c(0.1, 0.9)), "single number")
  expect_error(joint(list(s = list(a = ep, b = ep, c = ep)), cor_estimate = c(0.1, 0.9)), "single number")
})

test_that("correlation matrices must be symmetric with ones on the diagonal", {
  ep = list(fn = normal_diff, effect = 0, effect_sd = 0, resid_sd = 1, n1 = 50, direction = "less")
  studies = list(s = list(a = ep, b = ep))
  m = matrix(1, 2, 2, dimnames = list(c("a", "b"), c("a", "b")))
  expect_equal(joint(studies, cor_estimate = m), 0.025)
  m[1, 2] = 0
  expect_error(joint(studies, cor_estimate = m), "symmetric")
  m[2, 1] = 0
  diag(m) = 4
  expect_error(joint(studies, cor_estimate = m), "ones on the diagonal")
})

test_that("correlations must be positive semi-definite", {
  ep = list(fn = normal_diff, effect = 0.3, effect_sd = 0.1, resid_sd = 1, n1 = 200, direction = "greater")
  three = list(s = list(a = ep, b = ep, c = ep))
  expect_error(joint(three, cor_estimate = 1.5, cor_effect = 0), "`cor_estimate` is not a valid correlation")
  expect_error(joint(three, cor_estimate = 0, cor_effect = -0.9), "`cor_effect` is not a valid correlation")
  expect_error(joint(list(s1 = list(e = ep), s2 = list(e = ep), s3 = list(e = ep)), cor_study = -0.9),
               "`cor_study` is not a valid correlation")
  bad = matrix(c(1, 0.9, -0.9, 0.9, 1, 0.9, -0.9, 0.9, 1), 3, 3, dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
  ep_sim = ep[names(ep) != "effect_sd"]
  expect_error(joint_sim(list(s = list(a = ep_sim, b = ep_sim, c = ep_sim)), cor_estimate = bad, ndraws = 10),
               "`cor_estimate` is not a valid correlation")
  expect_no_error(joint(three, cor_estimate = 1, cor_effect = -0.5))  # singular / boundary cases are valid
})

test_that("effect_sd must be non-negative", {
  ep = list(fn = normal_diff, effect = 0.3, effect_sd = 0.1, resid_sd = 1, n1 = 200, direction = "greater")
  expect_error(joint(list(s = list(a = ep, b = modifyList(ep, list(effect_sd = -0.1)))), cor_estimate = 0, cor_effect = 0.5),
               "`effect_sd` must be >= 0 \\(in s\\$b\\)")
})

test_that("joint_sim separates cor_effect from cor_estimate and matches closed-form", {
  studies = list(study_a = list(
    e1 = list(fn = normal_diff, effect = distributional::dist_normal(0.30, 0.15), resid_sd = 1, n1 = 300, direction = "greater"),
    e2 = list(fn = binom_or,    effect = distributional::dist_normal(log(1.6), 0.25), prob2 = 0.3, n1 = 300, direction = "greater")
  ))
  studies_closed = list(study_a = list(
    e1 = list(fn = normal_diff, effect = 0.30,     effect_sd = 0.15, resid_sd = 1,   n1 = 300, direction = "greater"),
    e2 = list(fn = binom_or,    effect = log(1.6), effect_sd = 0.25, prob2 = 0.3, n1 = 300, direction = "greater")
  ))
  set.seed(21)
  sim = joint_sim(studies, cor_estimate = 0.2, cor_effect = 0.9, ndraws = 2e5)
  expect_equal(sim, joint(studies_closed, cor_estimate = 0.2, cor_effect = 0.9), tolerance = 0.01)
  # Not the same as applying either correlation to both parts
  expect_gt(abs(sim - joint(studies_closed, cor_estimate = 0.2, cor_effect = 0.2)), 0.02)
})

test_that("joint_sim with Gaussian priors matches closed-form (correlated endpoints)", {
  studies = list(
    study_a = list(
      e1 = list(fn = normal_diff, effect = distributional::dist_normal(0.30, 0.10), resid_sd = 1, n1 = 300, direction = "greater"),
      e2 = list(fn = normal_diff, effect = distributional::dist_normal(0.35, 0.12), resid_sd = 1, n1 = 300, direction = "greater")
    )
  )
  studies_closed = list(
    study_a = list(
      e1 = list(fn = normal_diff, effect = 0.30, effect_sd = 0.10, resid_sd = 1, n1 = 300, direction = "greater"),
      e2 = list(fn = normal_diff, effect = 0.35, effect_sd = 0.12, resid_sd = 1, n1 = 300, direction = "greater")
    )
  )
  cor_e = matrix(c(1, 0.5, 0.5, 1), 2, 2, dimnames = list(c("e1", "e2"), c("e1", "e2")))
  closed_form = joint(studies_closed, cor_estimate = cor_e, cor_effect = cor_e)
  set.seed(1)
  sim = joint_sim(studies, cor_estimate = cor_e, cor_effect = cor_e, ndraws = 2e5)
  expect_equal(closed_form, sim, tolerance = 0.005)
})

test_that("joint_sim handles ragged designs and matches closed-form there too", {
  studies = list(
    study_a = list(
      primary = list(fn = normal_diff, effect = distributional::dist_normal(0.4, 0.10),      resid_sd = 1,   n1 = 100, direction = "greater"),
      responder = list(fn = binom_or,  effect = distributional::dist_normal(log(1.6), 0.20), prob2 = 0.2, n1 = 300, direction = "greater")
    ),
    study_b = list(
      primary = list(fn = normal_diff, effect = distributional::dist_normal(0.4, 0.10),      resid_sd = 1,   n1 = 90, direction = "greater"),
      count   = list(fn = negbin_rr,   effect = distributional::dist_normal(log(0.75), 0.15), mean2 = 1.2, dispersion = 0.4, n1 = 250, direction = "less")
    )
  )
  studies_closed = list(
    study_a = list(
      primary = list(fn = normal_diff, effect = 0.4,      effect_sd = 0.10, resid_sd = 1,   n1 = 100, direction = "greater"),
      responder = list(fn = binom_or,  effect = log(1.6), effect_sd = 0.20, prob2 = 0.2, n1 = 300, direction = "greater")
    ),
    study_b = list(
      primary = list(fn = normal_diff, effect = 0.4,      effect_sd = 0.10, resid_sd = 1,   n1 = 90, direction = "greater"),
      count   = list(fn = negbin_rr,   effect = log(0.75), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.4, n1 = 250, direction = "less")
    )
  )
  cor_e = matrix(0.3, 3, 3); diag(cor_e) = 1
  dimnames(cor_e) = list(c("primary", "responder", "count"), c("primary", "responder", "count"))
  closed_form = joint(studies_closed, cor_estimate = cor_e, cor_effect = cor_e, cor_study = 0.8)
  set.seed(2)
  sim = joint_sim(studies, cor_estimate = cor_e, cor_effect = cor_e, cor_study = 0.8, ndraws = 2e5)
  # Small gap expected: sim recomputes se per draw (no plug-in/Jensen bias).
  expect_equal(closed_form, sim, tolerance = 0.012)
  expect_true(closed_form > 0 && closed_form < 1)
})

test_that("the Gaussian copula preserves empirical prior values and frequencies", {
  prior = distributional::dist_sample(list(c(1, 0, 0, 2)))
  u = c(0.125, 0.375, 0.625, 0.875)
  expect_equal(.quantile_param(prior, u), c(0, 0, 1, 2))
})

test_that("joint_sim single unit equals the per-unit _sim() (incl. non-Gaussian prior)", {
  # No correlation for a single endpoint, so it reduces to the family _sim.
  studies = list(
    S = list(ep = list(fn = binom_or, effect = distributional::dist_normal(log(1.5), 0.3),
                       prob2 = distributional::dist_beta(3, 7), n1 = 300, direction = "greater"))
  )
  set.seed(3)
  joint_result = joint_sim(studies, ndraws = 2e5)
  marginal = binom_or_sim(effect = distributional::dist_normal(log(1.5), 0.3),
                          prob2 = distributional::dist_beta(3, 7), n1 = 300, direction = "greater", ndraws = 2e5)
  expect_equal(joint_result, marginal, tolerance = 0.005)
})

test_that("joint_sim passes per-entry null_value and crit_value to each unit", {
  # Independent units (cor = 0) so the joint PoS is the product of marginals.
  studies = list(
    study_a = list(ep = list(fn = normal_diff, effect = distributional::dist_normal(0.4, 0.10), resid_sd = 1, n1 = 110, direction = "greater", crit_value = 0.2)),
    study_b = list(ep = list(fn = negbin_rr, effect = distributional::dist_normal(log(0.8), 0.15), mean2 = 1.2, dispersion = 0.5, n1 = 150, direction = "less", null_value = log(1.25)))
  )
  # Independent units reduce to the product of the per-unit _sim() PoS.
  set.seed(41)
  p1 = normal_diff_sim(effect = distributional::dist_normal(0.4, 0.10), resid_sd = 1, n1 = 110, direction = "greater", crit_value = 0.2, ndraws = 2e5)
  set.seed(42)
  p2 = negbin_rr_sim(effect = distributional::dist_normal(log(0.8), 0.15), mean2 = 1.2, dispersion = 0.5, n1 = 150, direction = "less", null_value = log(1.25), ndraws = 2e5)
  set.seed(4)
  expect_equal(joint_sim(studies, cor_estimate = 0, cor_study = 0, ndraws = 2e5), p1 * p2, tolerance = 0.01)
})

test_that("joint_sim output = 'draws' returns a data frame with a success column", {
  studies = list(study_a = list(
    e1 = list(fn = normal_diff, effect = distributional::dist_normal(0.4, 0.1), resid_sd = 1, n1 = 200, direction = "greater"),
    e2 = list(fn = binom_or,    effect = distributional::dist_normal(log(1.5), 0.2), prob2 = 0.3, n1 = 200, direction = "greater")
  ))
  set.seed(5)
  draws = joint_sim(studies, cor_estimate = 0, cor_effect = 0, ndraws = 1000, output = "draws")
  expect_s3_class(draws, "data.frame")
  expect_equal(nrow(draws), 1000)
  expect_true(all(c("study_a_e1", "study_a_e2", "success") %in% names(draws)))
  expect_type(draws$success, "logical")
})

test_that("joint_sim output = 'draws_long' is tidy and keeps only varying inputs", {
  studies = list(study_a = list(
    cont = list(fn = normal_diff, effect = distributional::dist_normal(0.4, 0.1), resid_sd = 1, n1 = 200, direction = "greater"),
    bin  = list(fn = binom_or,    effect = distributional::dist_normal(log(1.6), 0.2),
                prob2 = distributional::dist_beta(3, 7), n1 = 200, direction = "greater")
  ))
  set.seed(7)
  d = joint_sim(studies, cor_estimate = 0, cor_effect = 0, ndraws = 500, output = "draws_long")
  expect_s3_class(d, "data.frame")
  expect_setequal(names(d), c("draw", "study", "endpoint", "variable", "value", "met", "success"))
  expect_type(d$value, "double")
  expect_type(d$met, "logical")
  expect_type(d$success, "logical")

  vars_cont = unique(d$variable[d$endpoint == "cont"])
  vars_bin  = unique(d$variable[d$endpoint == "bin"])
  # effect and the derived quantities are always present
  expect_equal(vars_cont, c("effect", "se", "crit_alpha", "threshold", "estimate"))
  expect_equal(vars_bin, c("effect", "prob2", "se", "crit_alpha", "threshold", "estimate"))
  # constant inputs are dropped; a varying input (prob2 ~ Beta) is kept
  expect_false(any(c("resid_sd", "n1") %in% c(vars_cont, vars_bin)))
  expect_true("prob2" %in% vars_bin)
})

test_that("joint_sim outputs agree draw by draw across studies and success directions", {
  unit = list(fn = normal_diff, effect = 0.25, resid_sd = 1, n1 = 100, direction = "greater")
  studies = list(first = list(a = unit, b = c(unit, invert = TRUE)),
                 second = list(a = modifyList(unit, list(effect = -0.25, direction = "less"))))
  simulate = function(output) {
    set.seed(5)
    joint_sim(studies, cor_estimate = 0.4, ndraws = 100, output = output)
  }
  wide = simulate("draws")
  long = simulate("draws_long")
  estimates = long[long$variable == "estimate", ]
  thresholds = long[long$variable == "threshold", ]
  # Only first_a succeeds above its success threshold. The other units
  # use invert = TRUE and direction = "less", respectively.
  columns = paste(estimates$study, estimates$endpoint, sep = "_")
  for (column in c("first_a", "first_b", "second_a")) {
    rows = columns == column
    expect_identical(estimates$value[rows], wide[[column]])
    expect_identical(estimates$success[rows], wide$success)
    above = wide[[column]] > thresholds$value[rows]
    expect_identical(estimates$met[rows], if (column == "first_a") above else !above)
  }
  met = split(estimates$met, columns)
  expect_identical(wide$success, met$first_a & met$first_b & met$second_a)
  expect_identical(simulate("pos"), mean(wide$success))
})

test_that("joint_sim 'draws_long' met recovers the marginal PoS", {
  studies = list(study_a = list(
    e1 = list(fn = normal_diff, effect = distributional::dist_normal(0.35, 0.1), resid_sd = 1, n1 = 170, direction = "greater")
  ))
  set.seed(8)
  d = joint_sim(studies, ndraws = 1e5, output = "draws_long")
  eff = d[d$variable == "effect", ]
  # Single endpoint: every draw's `met` equals joint `success`, and averages to PoS.
  expect_equal(mean(eff$met), mean(eff$success))
  set.seed(9)
  marg = normal_diff_sim(effect = distributional::dist_normal(0.35, 0.1), resid_sd = 1, n1 = 170, direction = "greater", ndraws = 1e5)
  expect_equal(mean(eff$met), marg, tolerance = 0.01)
})

test_that("joint_sim accepts a posterior predictive bayesmeta effect", {
  skip_if_not_installed("bayesmeta")
  fit = bayesmeta_fit()
  support = as.data.frame(fit$support)
  expected = sum(support$weight * surv_hr(
    effect = support$mean, effect_sd = support$sd.pred,
    events1 = 150, direction = "less", crit_value = log(0.8)
  ))
  studies = list(S = list(hr = list(
    fn = surv_hr, effect = fit, events1 = 150, direction = "less", crit_value = log(0.8)
  )))

  # qposterior() is interpolated on a grid, so many draws are cheap
  set.seed(42)
  actual = joint_sim(studies, ndraws = 1e5)

  expect_equal(actual, expected, tolerance = 0.01)
})

test_that("joint increases with stronger between-study sharing (cor_study)", {
  # Increasing the correlation raises the chance that both estimates exceed their thresholds.
  studies = list(
    study_a = list(ep = list(fn = normal_diff, effect = 0.4, effect_sd = 0.2, resid_sd = 1, n1 = 200, direction = "greater")),
    study_b = list(ep = list(fn = normal_diff, effect = 0.4, effect_sd = 0.2, resid_sd = 1, n1 = 200, direction = "greater"))
  )
  expect_gt(
    joint(studies, cor_study = 1),
    joint(studies, cor_study = 0)
  )
})

test_that("joint honors per-endpoint direction and composes with invert", {
  # Single endpoint with direction='less' equals the marginal in that direction
  studies_less = list(study_a = list(ep = list(fn = normal_diff, effect = -0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 120, direction = "less")))
  expect_equal(
    joint(studies_less),
    normal_diff(effect = -0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 120, direction = "less"),
    tolerance = 1e-6
  )
  # direction + invert = complement of the directed success region
  studies_inv = list(study_a = list(ep = list(fn = normal_diff, effect = -0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 120, direction = "less", invert = TRUE)))
  expect_equal(
    joint(studies_inv),
    1 - normal_diff(effect = -0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 120, direction = "less"),
    tolerance = 1e-6
  )
})

test_that("joint and joint_sim honor 'less' for named scalars and factors", {
  for (direction in list(c(primary = "less"), factor("less"))) {
    unit = list(fn = normal_diff, effect = -0.3, resid_sd = 1, n1 = 100, direction = direction)
    expected = normal_diff(-0.3, 0, 1, n1 = 100, direction = "less")
    expect_equal(joint(list(s = list(ep = c(unit, effect_sd = 0)))), expected)

    draws = joint_sim(list(s = list(ep = unit)), ndraws = 10, output = "draws")
    expect_equal(draws$success, draws$s_ep < -qnorm(0.975) * sqrt(2 / 100))
  }
})

# --- output = "units" ---------------------------------------------------------

test_that("joint units pos column matches per-unit functions and invert", {
  # Two studies x two endpoints; use independent case (cor = 0) for clarity.
  studies = list(
    study_a = list(
      cont  = list(fn = normal_diff, effect = 0.3, effect_sd = 0.10, resid_sd = 1, n1 = 200, direction = "greater"),
      count = list(fn = negbin_rr,   effect = log(0.8), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5, n1 = 200,
                   direction = "greater", invert = TRUE)
    ),
    study_b = list(
      cont  = list(fn = normal_diff, effect = 0.3, effect_sd = 0.10, resid_sd = 1, n1 = 150, direction = "greater"),
      count = list(fn = negbin_rr,   effect = log(0.8), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5, n1 = 150,
                   direction = "greater", invert = TRUE)
    )
  )
  d = joint(studies, cor_estimate = 0, cor_effect = 0, cor_study = 1, output = "units")
  tol = 1e-6

  # Normal endpoints: pos equals the per-unit function
  expect_equal(d$pos[d$study == "study_a" & d$endpoint == "cont"],
               normal_diff(0.3, 0.10, 1, 200, direction = "greater"), tolerance = tol)
  expect_equal(d$pos[d$study == "study_b" & d$endpoint == "cont"],
               normal_diff(0.3, 0.10, 1, 150, direction = "greater"), tolerance = tol)

  # Inverted count endpoints: pos = 1 - family_fn
  expect_equal(d$pos[d$study == "study_a" & d$endpoint == "count"],
               1 - negbin_rr(log(0.8), 0.15, 1.2, 0.5, 200, direction = "greater"), tolerance = tol)
  expect_equal(d$pos[d$study == "study_b" & d$endpoint == "count"],
               1 - negbin_rr(log(0.8), 0.15, 1.2, 0.5, 150, direction = "greater"), tolerance = tol)
})

test_that("joint units pos_study column matches joint() per study", {
  studies = list(
    study_a = list(
      cont  = list(fn = normal_diff, effect = 0.3, effect_sd = 0.10, resid_sd = 1, n1 = 200, direction = "greater"),
      count = list(fn = negbin_rr,   effect = log(0.8), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5, n1 = 200, direction = "less")
    ),
    study_b = list(
      cont  = list(fn = normal_diff, effect = 0.3, effect_sd = 0.10, resid_sd = 1, n1 = 150, direction = "greater"),
      count = list(fn = negbin_rr,   effect = log(0.8), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5, n1 = 150, direction = "less")
    )
  )
  cor_e = matrix(c(1, 0.4, 0.4, 1), 2, 2, dimnames = list(c("cont", "count"), c("cont", "count")))
  d = joint(studies, cor_estimate = cor_e, cor_effect = cor_e, cor_study = 1, output = "units")
  tol = 1e-6

  expect_equal(unique(d$pos_study[d$study == "study_a"]),
               joint(studies["study_a"], cor_estimate = cor_e, cor_effect = cor_e), tolerance = tol)
  expect_equal(unique(d$pos_study[d$study == "study_b"]),
               joint(studies["study_b"], cor_estimate = cor_e, cor_effect = cor_e), tolerance = tol)
  # pos_study is replicated: all rows in a study share the same value
  expect_equal(d$pos_study[d$study == "study_a"][1],
               d$pos_study[d$study == "study_a"][2])
})

test_that("joint units pos_endpoint column matches joint() per endpoint across studies", {
  # With cor_study = 0, independent studies: pos_endpoint = product of marginals.
  studies = list(
    study_a = list(
      cont  = list(fn = normal_diff, effect = 0.3, effect_sd = 0.10, resid_sd = 1, n1 = 200, direction = "greater"),
      count = list(fn = negbin_rr,   effect = log(0.8), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5, n1 = 200, direction = "less")
    ),
    study_b = list(
      cont  = list(fn = normal_diff, effect = 0.3, effect_sd = 0.10, resid_sd = 1, n1 = 150, direction = "greater"),
      count = list(fn = negbin_rr,   effect = log(0.8), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5, n1 = 150, direction = "less")
    )
  )
  d = joint(studies, cor_estimate = 0, cor_effect = 0, cor_study = 0, output = "units")
  tol = 1e-6

  # Independent studies: pos_endpoint = product of the two marginals
  p_cont_a  = normal_diff(0.3, 0.10, 1, 200, direction = "greater")
  p_cont_b  = normal_diff(0.3, 0.10, 1, 150, direction = "greater")
  p_count_a = negbin_rr(log(0.8), 0.15, 1.2, 0.5, 200, direction = "less")
  p_count_b = negbin_rr(log(0.8), 0.15, 1.2, 0.5, 150, direction = "less")
  expect_equal(unique(d$pos_endpoint[d$endpoint == "cont"]),  p_cont_a  * p_cont_b,  tolerance = tol)
  expect_equal(unique(d$pos_endpoint[d$endpoint == "count"]), p_count_a * p_count_b, tolerance = tol)
  # pos_endpoint is replicated across all studies for a given endpoint
  expect_equal(d$pos_endpoint[d$endpoint == "cont"][1],
               d$pos_endpoint[d$endpoint == "cont"][2])
})

test_that("joint units handles ragged studies: missing endpoint excluded from pos_endpoint", {
  # bolus has no 'tir'; its pos_endpoint should not appear for tir.
  studies = list(
    naive  = list(
      a1c = list(fn = normal_diff, effect = 0.2, effect_sd = 0.035, resid_sd = 0.8, n1 = 500, n2 = 250, direction = "greater"),
      tir = list(fn = normal_diff, effect = 4.5, effect_sd = 1.0,   resid_sd = 18,  n1 = 500, n2 = 250, direction = "greater")
    ),
    bolus  = list(
      a1c = list(fn = normal_diff, effect = 0.0, effect_sd = 0.035, resid_sd = 0.8, n1 = 300, n2 = 150, direction = "greater", null_value = -0.3)
    )
  )
  d = joint(studies, cor_estimate = 0, cor_effect = 0, cor_study = 0, output = "units")

  # tir only exists in naive: pos_endpoint for tir should equal its own marginal pos
  pos_ep_tir = unique(d$pos_endpoint[d$endpoint == "tir"])
  pos_tir    = d$pos[d$study == "naive" & d$endpoint == "tir"]
  expect_equal(pos_ep_tir, pos_tir, tolerance = 1e-6)

  # a1c exists in both; pos_endpoint < min(marginals) since it is a joint
  pos_ep_a1c   = unique(d$pos_endpoint[d$endpoint == "a1c"])
  pos_a1c_min  = min(d$pos[d$endpoint == "a1c"])
  expect_lt(pos_ep_a1c, pos_a1c_min)
})

test_that("joint_sim units agrees with closed-form for Gaussian priors", {
  # joint_sim() requires distributional priors (dist_normal) to integrate over effect
  # uncertainty, matching the closed-form effect_sd path in joint().
  studies_closed = list(
    study_a = list(
      cont  = list(fn = normal_diff, effect = 0.3, effect_sd = 0.10, resid_sd = 1, n1 = 300, direction = "greater"),
      count = list(fn = negbin_rr,   effect = log(0.8), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5, n1 = 300, direction = "less")
    ),
    study_b = list(
      cont  = list(fn = normal_diff, effect = 0.3, effect_sd = 0.10, resid_sd = 1, n1 = 200, direction = "greater"),
      count = list(fn = negbin_rr,   effect = log(0.8), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5, n1 = 200, direction = "less")
    )
  )
  studies_sim = list(
    study_a = list(
      cont  = list(fn = normal_diff, effect = distributional::dist_normal(0.3, 0.10), resid_sd = 1, n1 = 300, direction = "greater"),
      count = list(fn = negbin_rr,   effect = distributional::dist_normal(log(0.8), 0.15), mean2 = 1.2, dispersion = 0.5, n1 = 300, direction = "less")
    ),
    study_b = list(
      cont  = list(fn = normal_diff, effect = distributional::dist_normal(0.3, 0.10), resid_sd = 1, n1 = 200, direction = "greater"),
      count = list(fn = negbin_rr,   effect = distributional::dist_normal(log(0.8), 0.15), mean2 = 1.2, dispersion = 0.5, n1 = 200, direction = "less")
    )
  )
  cor_e = matrix(c(1, 0.4, 0.4, 1), 2, 2, dimnames = list(c("cont", "count"), c("cont", "count")))
  closed_form = joint(studies_closed, cor_estimate = cor_e, cor_effect = cor_e, cor_study = 1, output = "units")
  set.seed(10)
  sim = joint_sim(studies_sim, cor_estimate = cor_e, cor_effect = cor_e, cor_study = 1, ndraws = 2e5, output = "units")

  expect_equal(sim$pos,          closed_form$pos,          tolerance = 0.01)
  expect_equal(sim$pos_study,    closed_form$pos_study,    tolerance = 0.01)
  expect_equal(sim$pos_endpoint, closed_form$pos_endpoint, tolerance = 0.01)
})

test_that("joint_sim matches closed-form joint with a mixed-direction endpoint", {
  studies = list(study_a = list(
    eff = list(fn = normal_diff, effect = 0.3, effect_sd = 0.10, resid_sd = 1, n1 = 300, direction = "greater"),
    saf = list(fn = negbin_rr, effect = log(1.15), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5, n1 = 300, direction = "greater", invert = TRUE)
  ))
  studies_sim = list(study_a = list(
    eff = list(fn = normal_diff, effect = distributional::dist_normal(0.3, 0.10), resid_sd = 1, n1 = 300, direction = "greater"),
    saf = list(fn = negbin_rr, effect = distributional::dist_normal(log(1.15), 0.15), mean2 = 1.2, dispersion = 0.5, n1 = 300, direction = "greater", invert = TRUE)
  ))
  cor_e = matrix(c(1, 0.4, 0.4, 1), 2, 2, dimnames = list(c("eff", "saf"), c("eff", "saf")))
  set.seed(1)
  expect_equal(
    joint_sim(studies_sim, cor_estimate = cor_e, cor_effect = cor_e, ndraws = 2e5),
    joint(studies, cor_estimate = cor_e, cor_effect = cor_e),
    tolerance = 0.01
  )
})


test_that("an infinite SE makes success undefined in family and joint simulations", {
  ep = list(fn = binom_or, effect = 0.3, prob2 = 0, n1 = 100, direction = "greater")
  expect_error(joint(list(s = list(a = c(ep, effect_sd = 0)))), "Undefined SE")
  expect_error(joint_sim(list(s = list(a = ep)), ndraws = 10), "All draws")

  set.seed(42)
  ep$prob2 = distributional::dist_sample(list(c(0, 0.3)))
  expect_warning(d <- binom_or_sim(0.3, ep$prob2, 100, direction = "greater", ndraws = 100, output = "draws"), "dropped")
  expect_identical(is.na(d$success), d$prob2 == 0)
  expect_identical(is.nan(d$power), d$prob2 == 0)
  expect_warning(j <- joint_sim(list(s = list(a = ep)), ndraws = 100, output = "draws_long"), "dropped")
  se = j[j$variable == "se", ]
  expect_identical(is.na(se$met), !is.finite(se$value))
  expect_identical(is.na(se$success), !is.finite(se$value))
})

test_that("joint_sim drops draws with impossible parameters, matching a truncated prior", {
  prior = distributional::dist_normal(0.15, 0.1)
  studies = function(effect) list(s1 = list(
    a = list(fn = binom_rd, effect = effect, prob2 = 0.8, n1 = 100, direction = "greater"),
    b = list(fn = normal_diff, effect = 0.3, resid_sd = 1, n1 = 200, direction = "greater")
  ))
  set.seed(4)
  expect_warning(
    dropped <- joint_sim(studies(prior), cor_estimate = 0, ndraws = 2e5),
    "prob1 outside \\(0, 1\\) in s1/a and were dropped"
  )
  set.seed(4)
  truncated = joint_sim(studies(distributional::dist_truncated(prior, upper = 0.2 - 1e-12)), cor_estimate = 0, ndraws = 2e5)
  expect_equal(dropped, truncated, tolerance = 0.005)

  d = suppressWarnings(joint_sim(studies(prior), cor_estimate = 0, ndraws = 1e3, output = "draws"))
  expect_true(anyNA(d$success))
})
