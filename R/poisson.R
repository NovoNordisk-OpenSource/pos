#' Probability of Success for a Poisson rate-ratio test
#'
#' - `poisson_rr()` computes the Probability of Success (PoS) for Poisson count
#'   outcomes. It is a wrapper around [negbin_rr()] with `dispersion = 0` (no
#'   overdispersion).
#' - `poisson_rr_n()` finds the sample size in group 1 (`n1`) for a target PoS.
#' - `poisson_rr_sim()` averages power over draws from the design prior
#'   (see Simulation inputs).
#'
#' `poisson_rr_sim()` additionally allows non-normal priors and uncertainty in any
#' parameter, and avoids the plug-in bias of evaluating the standard error (SE) at the point `effect`
#' (relevant when `effect_sd` is large).
#'
#' @details
#' Math is identical to `pos:::.negbin_rr` with `dispersion = 0`; see [negbin_rr()] for
#' the formula.
#'
#' @inheritParams negbin_rr
#'
#' @templateVar fn poisson_rr
#' @template return
#' @template sim_inputs
#' @template core_references
#' @seealso [negbin_rr()], [joint()]
#' @examples
#' # PoS for a two-arm trial: 100 participants/arm
#' pos::poisson_rr(effect = log(0.7/1.2), effect_sd = 0.3, mean2 = 1.2, n1 = 100, direction = "less")
#'
#' # Validate against classical power when effect_sd = 0 (small difference due to Wald approximation):
#' pos::poisson_rr(effect = log(1.9/2.5), effect_sd = 0, mean2 = 2.5,
#'                 n1 = 100, direction = "less", alpha = 0.05)
#' if (requireNamespace("PASSED", quietly = TRUE)) {
#'   PASSED::power_Poisson(lambda1 = 1.9, lambda2 = 2.5, n1 = 100, n2 = 100,
#'     alternative = "one.sided")$power
#' }
#'
#' # One-sample test: set n2 = Inf
#' pos::poisson_rr(effect = log(0.7/1.2), effect_sd = 0.3, mean2 = 1.2,
#'                 n1 = 100, n2 = Inf, direction = "less")
#'
#' # Plot the predictive distribution with success/failure shading
#' pos::poisson_rr(effect = log(0.7), effect_sd = 0.2, mean2 = 1.2,
#'                 n1 = 100, direction = "less", plot = TRUE)
#' @template small_samples
#' @export
poisson_rr = function(effect, effect_sd, mean2, n1, n2 = n1, direction, alpha = 0.025,
                      null_value = 0, crit_value = null_value, plot = FALSE, invert = FALSE) {
  negbin_rr(effect, effect_sd, mean2, dispersion = 0, n1 = n1, n2 = n2,
            direction = direction, alpha = alpha, null_value = null_value, crit_value = crit_value,
            plot = plot, invert = invert)
}


#' @describeIn poisson_rr Minimum sample size for group 1 to achieve a target PoS.
#' @inheritParams negbin_rr_n
#' @examples
#' # Minimum n1 to achieve 80% PoS. n_total = 2*n1 since n2=n1 by default.
#' pos::poisson_rr_n(effect = log(0.7/1.2), effect_sd = 0.3, mean2 = 1.2,
#'                   pos = 0.8, direction = "less")
#'
#' # Close to PASSED when effect_sd = 0 (small difference due to Wald approximation):
#' pos::poisson_rr_n(effect = log(1.9/2.5), effect_sd = 0, mean2 = 2.5,
#'                   pos = 0.8, direction = "less", alpha = 0.05)
#' if (requireNamespace("PASSED", quietly = TRUE)) {
#'   PASSED::power_Poisson(lambda1 = 1.9, lambda2 = 2.5, power = 0.8, alternative = "one.sided")$N
#' }
#'
#' # One-sample: set n2 = Inf
#' pos::poisson_rr_n(effect = log(0.7/1.2), effect_sd = 0.3, mean2 = 1.2,
#'                   pos = 0.8, n2 = Inf, direction = "less")
#' @export
poisson_rr_n = function(effect, effect_sd, mean2, pos, n2 = NULL, direction, alpha = 0.025,
                        null_value = 0, crit_value = null_value, interval = c(1, 10^6)) {
  negbin_rr_n(effect, effect_sd, mean2, dispersion = 0, pos = pos, n2 = n2,
              direction = direction, alpha = alpha, null_value = null_value, crit_value = crit_value,
              interval = interval)
}


#' @describeIn poisson_rr Monte Carlo PoS; inputs may be distributions (see Simulation inputs).
#' @inheritParams negbin_rr_sim
#' @examples
#' library(distributional)
#' set.seed(42)
#'
#' # Scalar inputs: equivalent to pos::poisson_rr(effect_sd = 0)
#' pos::poisson_rr_sim(effect = log(0.7), mean2 = 1.2, n1 = 100, direction = "less")
#'
#' # With distributional priors
#' pos::poisson_rr_sim(effect = dist_normal(log(0.7), 0.3), mean2 = 1.2,
#'                     n1 = 100, direction = "less", ndraws = 1e5)
#' pos::poisson_rr(effect = log(0.7), effect_sd = 0.3, mean2 = 1.2, n1 = 100, direction = "less")
#' @export
poisson_rr_sim = function(effect, mean2, n1, n2 = n1, direction, alpha = 0.025,
                          null_value = 0, crit_value = null_value,
                          ndraws = 1e5, output = c("pos", "draws"), plot = FALSE, invert = FALSE) {
  # Draw parameters
  draws = data.frame(
    effect = .draw_param(effect, ndraws),
    mean2 = .draw_param(mean2, ndraws),
    n1 = .draw_param(n1, ndraws),
    null_value = .draw_param(null_value, ndraws),
    alpha = .draw_param(alpha, ndraws)
  )

  # Draw only if supplied; otherwise reuse the null_value and n1 draws
  draws$crit_value = if (missing(crit_value)) draws$null_value else .draw_param(crit_value, ndraws)
  draws$n2 = if (missing(n2)) draws$n1 else .draw_param(n2, ndraws)

  .pos_sim_engine(draws, poisson_rr, direction, output, plot, invert)
}


# Poisson family - rate difference (identity scale) -----------------------

#' Probability of Success for a Poisson rate-difference test
#'
#' - `poisson_rd()` computes the Probability of Success (PoS) for Poisson count
#'   outcomes. It is a wrapper around [negbin_rd()] with `dispersion = 0` (no
#'   overdispersion).
#' - `poisson_rd_n()` finds the sample size in group 1 (`n1`) for a target PoS.
#' - `poisson_rd_sim()` averages power over draws from the design prior
#'   (see Simulation inputs).
#'
#' Requires `mean1 = mean2 + effect > 0`; for rate ratios prefer [poisson_rr()].
#' `poisson_rd_sim()` drops draws that violate this, with a warning, which is
#' equivalent to truncating the prior (as with `distributional::dist_truncated()`).
#' `poisson_rd_sim()` evaluates the standard error
#' (SE) at each drawn effect. The closed form uses the SE at the prior mean,
#' a plug-in approximation that can matter when `effect_sd` is large.
#'
#' @details
#' Math is identical to `pos:::.negbin_rd` with `dispersion = 0`; see [negbin_rd()] for
#' the formula.
#'
#' @inheritParams negbin_rd
#'
#' @templateVar fn poisson_rd
#' @template return
#' @template sim_inputs
#' @template core_references
#' @seealso [negbin_rd()], [poisson_rr()], [joint()]
#' @examples
#' # PoS for a two-arm trial: 100 participants/arm, expected rate difference -0.5 (group 2 rate 1.2)
#' pos::poisson_rd(effect = -0.5, effect_sd = 0.15, mean2 = 1.2, n1 = 100, direction = "less")
#'
#' # Dual criterion: must also observe a rate difference below -0.3
#' pos::poisson_rd(effect = -0.5, effect_sd = 0.15, mean2 = 1.2,
#'                 n1 = 100, direction = "less", crit_value = -0.3)
#'
#' # One-sample test: set n2 = Inf
#' pos::poisson_rd(effect = -0.5, effect_sd = 0.15, mean2 = 1.2,
#'                 n1 = 100, n2 = Inf, direction = "less")
#'
#' # Plot the predictive distribution with success/failure shading
#' pos::poisson_rd(effect = -0.5, effect_sd = 0.15, mean2 = 1.2,
#'                 n1 = 100, direction = "less", plot = TRUE)
#' @template small_samples
#' @export
poisson_rd = function(effect, effect_sd, mean2, n1, n2 = n1, direction, alpha = 0.025,
                      null_value = 0, crit_value = null_value, plot = FALSE, invert = FALSE) {
  negbin_rd(effect, effect_sd, mean2, dispersion = 0, n1 = n1, n2 = n2,
            direction = direction, alpha = alpha, null_value = null_value, crit_value = crit_value,
            plot = plot, invert = invert)
}


#' @describeIn poisson_rd Minimum sample size for group 1 to achieve a target PoS.
#' @inheritParams negbin_rr_n
#' @examples
#' # Minimum n1 to achieve 80% PoS. n_total = 2*n1 since n2=n1 by default.
#' pos::poisson_rd_n(effect = -0.5, effect_sd = 0.15, mean2 = 1.2, pos = 0.8, direction = "less")
#'
#' # One-sample: set n2 = Inf
#' pos::poisson_rd_n(effect = -0.5, effect_sd = 0.15, mean2 = 1.2,
#'                   pos = 0.8, n2 = Inf, direction = "less")
#' @export
poisson_rd_n = function(effect, effect_sd, mean2, pos, n2 = NULL, direction, alpha = 0.025,
                        null_value = 0, crit_value = null_value, interval = c(1, 10^6)) {
  negbin_rd_n(effect, effect_sd, mean2, dispersion = 0, pos = pos, n2 = n2,
              direction = direction, alpha = alpha, null_value = null_value, crit_value = crit_value,
              interval = interval)
}


#' @describeIn poisson_rd Monte Carlo PoS; inputs may be distributions (see Simulation inputs).
#' @inheritParams negbin_rr_sim
#' @examples
#' library(distributional)
#' set.seed(42)
#'
#' # Scalar inputs: equivalent to pos::poisson_rd(effect_sd = 0)
#' pos::poisson_rd_sim(effect = -0.5, mean2 = 1.2, n1 = 100, direction = "less")
#'
#' # With distributional priors
#' pos::poisson_rd_sim(effect = dist_normal(-0.5, 0.15), mean2 = 1.2,
#'                     n1 = 100, direction = "less", ndraws = 1e5)
#' pos::poisson_rd(effect = -0.5, effect_sd = 0.15, mean2 = 1.2, n1 = 100, direction = "less")
#' @export
poisson_rd_sim = function(effect, mean2, n1, n2 = n1, direction, alpha = 0.025,
                          null_value = 0, crit_value = null_value,
                          ndraws = 1e5, output = c("pos", "draws"), plot = FALSE, invert = FALSE) {
  # Draw parameters
  draws = data.frame(
    effect = .draw_param(effect, ndraws),
    mean2 = .draw_param(mean2, ndraws),
    n1 = .draw_param(n1, ndraws),
    null_value = .draw_param(null_value, ndraws),
    alpha = .draw_param(alpha, ndraws)
  )

  # Draw only if supplied; otherwise reuse the null_value and n1 draws
  draws$crit_value = if (missing(crit_value)) draws$null_value else .draw_param(crit_value, ndraws)
  draws$n2 = if (missing(n2)) draws$n1 else .draw_param(n2, ndraws)

  .pos_sim_engine(draws, poisson_rd, direction, output, plot, invert)
}
