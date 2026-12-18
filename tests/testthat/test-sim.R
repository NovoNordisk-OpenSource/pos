# Cross-family tests of the shared *_sim() engine (.pos_sim_engine()).
# With scalar inputs, power is constant across draws. The estimates still vary.

test_that("*_sim() with scalar inputs equals the closed form with effect_sd = 0", {
  for (family in names(family_cases)) {
    args = family_cases[[family]]
    expect_equal(do.call(sim_fn(family), c(args, ndraws = 10)),
                 do.call(family, c(args, effect_sd = 0)), label = family)
  }
})

test_that("each family uses the stricter criterion in both directions", {
  for (family in names(family_cases)) {
    args = family_cases[[family]]
    args$null_value = 0.02
    for (direction in c("greater", "less")) {
      args$direction = direction
      draws = do.call(sim_fn(family), c(args, list(ndraws = 1, output = "draws")))
      lower_tail = direction == "less"
      crit_alpha = qnorm(draws$alpha, args$null_value, draws$se, lower.tail = lower_tail)
      expect_equal(draws$crit_alpha, crit_alpha, label = family)

      # Put the relevance criterion on either side of the significance criterion.
      crit_value = crit_alpha + c(-1, 1) * draws$se
      sd_pred = sqrt(0.1^2 + draws$se^2)
      tail_prob = function(x) pnorm(x, args$effect, sd_pred, lower.tail = lower_tail)
      expected = pmin(tail_prob(crit_alpha), tail_prob(crit_value))
      actual = do.call(family, c(args, list(effect_sd = 0.1, crit_value = crit_value)))
      expect_equal(actual, expected, label = family)
    }
  }
})

test_that("invert requires a single TRUE or FALSE", {
  msg = "`invert` must be TRUE or FALSE"
  for (value in list(1, 0, NA, NULL, c(TRUE, FALSE)))
    expect_error(normal_diff(0.3, 0, 1, 100, direction = "greater", invert = value), msg)
  expect_error(normal_diff_sim(0.3, 1, 100, direction = "greater", invert = 1, ndraws = 10), msg)

  unit = c(list(fn = normal_diff, invert = 1), family_cases$normal_diff)
  expect_error(joint(list(s = list(e = c(unit, effect_sd = 0)))), msg)
  expect_error(joint_sim(list(s = list(e = unit)), ndraws = 10), msg)
})

test_that("family *_sim() functions invert per-draw power", {
  for (family in names(family_cases)) {
    args = family_cases[[family]]
    set.seed(1)
    regular = do.call(sim_fn(family), c(args, list(ndraws = 10, output = "draws")))
    set.seed(1)
    inverted = do.call(sim_fn(family), c(args, list(ndraws = 10, output = "draws", invert = TRUE)))
    expect_equal(inverted$power, 1 - regular$power)
    expect_equal(inverted$success, !regular$success)
    expect_error(do.call(sim_fn(family), c(args, list(crit_value = 0.1, ndraws = 10, invert = TRUE))),
                 "requires `crit_value = null_value`")
  }
})

test_that("*_sim() output = 'draws' has the drawn parameters plus derived columns, in order", {
  for (family in names(family_cases)) {
    draws = do.call(sim_fn(family), c(family_cases[[family]], list(ndraws = 50, output = "draws")))
    expect_equal(nrow(draws), 50)
    drawn = setdiff(names(formals(sim_fn(family))), c("ndraws", "output", "plot", "direction", "invert"))
    expect_equal(names(draws), c(setdiff(drawn, "crit_value"), "se", "crit_alpha", "crit_value", "threshold",
                                 "power", "estimate", "success"))
  }
})

test_that("*_sim() reuses draws for linked defaults and draws explicit priors independently", {
  set.seed(42)
  for (family in names(family_cases)) {
    args = family_cases[[family]]
    n_names = if (family == "surv_hr") c("events1", "events2") else c("n1", "n2")
    args[[n_names[1]]] = distributional::dist_uniform(200, 400)
    args$null_value = distributional::dist_normal(0, 0.01)
    draws = do.call(sim_fn(family), c(args, list(ndraws = 100, output = "draws")))
    expect_identical(draws[[n_names[1]]], draws[[n_names[2]]])
    expect_identical(draws$crit_value, draws$null_value)

    args[[n_names[2]]] = args[[n_names[1]]]
    args$crit_value = args$null_value
    draws = do.call(sim_fn(family), c(args, list(ndraws = 100, output = "draws")))
    expect_false(identical(draws[[n_names[1]]], draws[[n_names[2]]]))
    expect_false(identical(draws$crit_value, draws$null_value))
  }
})

test_that("*_sim() draws: mean(success) matches the PoS in both directions", {
  for (direction in c("greater", "less")) {
    effect = if (direction == "greater") 0.3 else -0.3
    set.seed(3)
    d = normal_diff_sim(effect = distributional::dist_normal(effect, 0.2), resid_sd = 0.9, n1 = 100,
                        crit_value = effect / 3, direction = direction, ndraws = 1e5, output = "draws")
    expect_equal(mean(d$success), mean(d$power), tolerance = 0.01)
    expect_identical(d$success, if (direction == "less") d$estimate < d$threshold else d$estimate > d$threshold)
  }
})

test_that("a misspelled `direction` gives a clear error in *_sim() and joint functions", {
  msg = '`direction` must be "greater" (higher estimates are better) or "less" (lower estimates are better)'
  for (family in names(family_cases)) {
    args = c(modifyList(family_cases[[family]], list(direction = "lower")), ndraws = 10)
    expect_error(do.call(sim_fn(family), args), msg, fixed = TRUE, label = family)
  }
  unit = list(fn = normal_diff, effect = 0.3, resid_sd = 1, n1 = 100, direction = "lower")
  expect_error(joint(list(s = list(e = c(unit, effect_sd = 0)))), msg, fixed = TRUE)
  expect_error(joint_sim(list(s = list(e = unit)), ndraws = 10), msg, fixed = TRUE)
})

test_that("`direction` is required in every function", {
  msg = 'argument "direction" is missing, with no default'
  for (family in names(family_cases)) {
    args = family_cases[[family]]
    args$direction = NULL
    n_name = if (family == "surv_hr") "events1" else "n1"
    expect_error(do.call(family, c(args, effect_sd = 0.1)), msg, fixed = TRUE, label = family)
    expect_error(do.call(paste0(family, "_n"), c(args[names(args) != n_name], effect_sd = 0.1, pos = 0.5)),
                 msg, fixed = TRUE, label = paste0(family, "_n"))
    expect_error(do.call(sim_fn(family), c(args, ndraws = 10)), msg, fixed = TRUE, label = paste0(family, "_sim"))
  }
  unit = list(fn = normal_diff, effect = 0.3, resid_sd = 1, n1 = 100)
  expect_error(joint(list(s = list(e = c(unit, effect_sd = 0)))), "`direction` is missing in s$e.", fixed = TRUE)
  expect_error(joint_sim(list(s = list(e = unit)), ndraws = 10), "`direction` is missing in s$e.", fixed = TRUE)
})

test_that("*_sim() rejects vector inputs instead of recycling them", {
  expect_error(normal_diff_sim(effect = c(0.2, 0.3), resid_sd = 1, n1 = 100, direction = "greater", ndraws = 10),
               "`effect` must be a single value or a single distribution, not length 2")
  expect_error(normal_diff_sim(effect = 0.3, resid_sd = 1, n1 = 100, direction = "greater", ndraws = 10,
                               null_value = distributional::dist_normal(c(0, 0.1), 0.1)),
               "`null_value` must be a single value or a single distribution, not length 2")
})

test_that("*_sim() treats an RBesT mixture matrix as a single prior", {
  skip_if_not_installed("RBesT")
  prior = RBesT::mixnorm(c(1, 0.3, 0.1))
  expect_no_error(normal_diff_sim(prior, resid_sd = 1, n1 = 100, direction = "greater", ndraws = 10))
})
