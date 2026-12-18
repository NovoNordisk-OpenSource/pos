# One typical scalar-input call per family function, for cross-family tests.
# Pass `effect_sd` for the closed-form functions; call the *_sim() variant as-is.
family_cases = list(
  normal_diff = list(effect = 0.3, resid_sd = 0.9, n1 = 100, direction = "greater"),
  binom_or = list(effect = log(1.5), prob2 = 0.3, n1 = 400, direction = "greater"),
  binom_rr = list(effect = log(1.5), prob2 = 0.2, n1 = 400, direction = "greater"),
  binom_rd = list(effect = 0.1, prob2 = 0.3, n1 = 400, direction = "greater"),
  negbin_rr = list(effect = log(0.7), mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less"),
  negbin_rd = list(effect = -0.5, mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less"),
  poisson_rr = list(effect = log(0.7), mean2 = 1.2, n1 = 100, direction = "less"),
  poisson_rd = list(effect = -0.5, mean2 = 1.2, n1 = 100, direction = "less"),
  surv_hr = list(effect = log(0.7), events1 = 150, direction = "less")
)

sim_fn = function(family) get(paste0(family, "_sim"))

bayesmeta_fit = function() {
  bayesmeta::bayesmeta(
    y = log(c(0.70, 0.76, 0.66)), sigma = c(0.16, 0.19, 0.21),
    tau.prior = function(tau) bayesmeta::dhalfnormal(tau, scale = 0.25)
  )
}
