test_that("plot accepts custom labels and graphics settings", {
  options = .plot_options(TRUE, "Estimated difference", c(-1, 1))
  expect_identical(options$ylab, "")
  expect_identical(options$yaxt, "n")
  expect_identical(.plot_xlab("Estimated mean difference", Inf, 0, identity),
                   "Estimated mean difference (null: 0)")
  expect_identical(.plot_xlab("Estimated risk ratio (RR)", Inf, log(1.25), exp),
                   "Estimated risk ratio (RR) (null: 1.25)")
  expect_identical(.plot_xlab("Estimated mean difference", 100, 0, identity),
                   "Estimated mean difference")

  file = tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit({ grDevices::dev.off(); unlink(file) }, add = TRUE)

  expect_silent(normal_diff(
    effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 100,
    direction = "greater",
    plot = list(main = "Endpoint assurance", xlab = "Estimated difference", xlim = c(-0.2, 0.8), ylab = "Density", yaxt = "s",
          lines = c("null_value", crit_value = "MCID"), regions = c(success = "Responder"))
  ))
  expect_silent(normal_diff(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 100,
                            direction = "greater",
                            plot = list(lines = NULL, regions = character(0))))
  expect_error(
    normal_diff(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 100,
                direction = "greater",
                plot = list(unknown = "x")),
    "Unknown `plot` option"
  )
})

test_that("plot lines/regions selections resolve to key -> label", {
  opts = .plot_options(list(lines = c("null_value", crit_value = "MCID"), regions = NULL), "x", c(0, 1))
  expect_identical(opts$lines, c(null_value = "null_value", crit_value = "MCID"))
  expect_length(opts$regions, 0)
  expect_identical(.plot_options(TRUE, "x", c(0, 1))$regions, c(success = "success", failure = "failure"))
})

test_that("every family plots in both directions, closed-form and simulated", {
  pdf(NULL)
  on.exit(dev.off())
  for (family in names(family_cases)) {
    args = family_cases[[family]]
    flipped = modifyList(args, list(effect = -args$effect,
                                    direction = if (args$direction == "greater") "less" else "greater"))
    for (a in list(args, flipped)) {
      expect_no_error(do.call(family, c(a, effect_sd = 0.1, plot = TRUE, invert = TRUE)))
      # A prior on `effect` makes the SE (except normal_diff/surv_hr) and hence the success threshold vary across draws
      a$effect = distributional::dist_normal(a$effect, abs(a$effect) / 4)
      expect_no_error(do.call(sim_fn(family), c(a, ndraws = 200, plot = TRUE)))
    }
  }
})

test_that("simulation plot draws varying reference lines as curves", {
  pdf(NULL)
  on.exit(dev.off())
  # Varying n1 and null_value make crit_alpha, null_value and the success threshold vary across draws
  expect_no_error(normal_diff_sim(
    effect = distributional::dist_normal(0.3, 0.2), resid_sd = 0.9, n1 = distributional::dist_uniform(50, 150),
    direction = "greater",
    null_value = distributional::dist_uniform(-0.1, 0), crit_value = 0.1, ndraws = 500, plot = TRUE
  ))
})

test_that("binom_or_sim plot = TRUE produces a plot without error", {
  pdf(NULL)
  on.exit(dev.off())
  expect_no_error(
    binom_or_sim(effect = log(1.5), prob2 = 0.3, n1 = 300, direction = "greater", ndraws = 50, plot = TRUE, invert = TRUE)
  )
})

test_that("log-scale plot densities integrate to 1 after back-transformation", {
  trapz = function(d) sum(diff(d$x) * (head(d$y, -1) + tail(d$y, -1)) / 2)
  set.seed(1)
  expect_equal(trapz(.predictive_density(log(1.5), 0.5, exp)), 1, tolerance = 1e-3)
  expect_equal(trapz(.predictive_density_mix(rnorm(200, log(1.5), 0.4), rep(0.3, 200), exp)), 1, tolerance = 1e-3)
})

test_that("simulation plot density is smooth for wide priors and keeps separate modes", {
  se = sqrt(2 / 100)
  max_err = function(d, true) max(abs(d$y - true)) / max(true)
  set.seed(1)

  # Narrow se relative to the prior: widening the kernels removes Monte Carlo wiggles
  d = .predictive_density_mix(rnorm(1e5, 2, 3), rep(se, 1e5), identity)
  expect_lt(max_err(d, dnorm(d$x, 2, sqrt(9 + se^2))), 0.12)

  # Two narrow modes: the bandwidth must not flatten them (Silverman's rule would, to ~1/3 height)
  effect = ifelse(runif(1e5) < 0.5, rnorm(1e5, -4, 0.2), rnorm(1e5, 4, 0.2))
  d = .predictive_density_mix(effect, rep(se, 1e5), identity)
  true = 0.5 * dnorm(d$x, -4, sqrt(0.04 + se^2)) + 0.5 * dnorm(d$x, 4, sqrt(0.04 + se^2))
  expect_lt(max_err(d, true), 0.05)

  # Fixed effect: falls back to the exact closed-form density
  d = .predictive_density_mix(rep(0.5, 100), rep(se, 100), identity)
  expect_equal(d$y, dnorm(d$x, 0.5, se))
})

test_that("plot graphics options are passed by name, so NULL entries are not misaligned", {
  pdf(NULL)
  on.exit(dev.off())
  expect_silent(normal_diff(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 100, direction = "greater", plot = list(ylim = NULL, main = "x")))
})
