#' Probability of Success for a normal (Gaussian) mean-difference test
#'
#' - `normal_diff()` computes the Probability of Success (PoS) for comparing
#'    means, assuming equal variance. Treats `resid_sd` as a known true value.
#' - `normal_diff_n()` finds the sample size in group 1 (`n1`) for a target PoS.
#' - `normal_diff_sim()` averages power over draws from the design prior
#'   (see Simulation inputs).
#'
#' @details
#' The closed-form solution can be inspected in `pos:::.normal_diff`. In math notation
#' for `direction == "greater"`:
#' \deqn{
#'   \begin{array}{rcll}
#'     \mathrm{SE} &=& \sigma\sqrt{1/n_1 + 1/n_2}
#'       & \quad \text{standard error} \\[4pt]
#'     \sigma_{\mathrm{pred}} &=& \sqrt{\sigma_{\mathrm{eff}}^2 + \mathrm{SE}^2}
#'       & \quad \text{predictive SD} \; (\sigma_{\mathrm{eff}} = \text{effect\_sd}) \\[4pt]
#'     c_\alpha &=& \delta_0 + z_{1-\alpha}\,\mathrm{SE}
#'       & \quad \text{significance criterion} \\[4pt]
#'     c &=& \max\!\bigl(c_\alpha,\;c_{\mathrm{value}}\bigr)
#'       & \quad \text{success threshold} \\[4pt]
#'     \mathrm{PoS} &=& \Phi\!\left(\dfrac{\delta - c}{\sigma_{\mathrm{pred}}}\right)
#'       & \quad \Phi = \text{standard normal CDF}
#'   \end{array}
#' }
#'
#' @inheritParams negbin_rr
#' @param effect Prior mean of the true mean difference, `mean1 - mean2`.
#' @param effect_sd Prior standard deviation of the true mean difference, i.e., the
#'  prior is `Normal(effect, effect_sd)`.
#' @param resid_sd Residual standard deviation (within-group SD). Treated as a known true value,
#'  not an observed estimate.
#' @param null_value Null value for the mean difference.
#'  - Default 0 (no difference) tests superiority.
#'  - Non-inferiority margin: e.g., `null_value = -0.3` (group 1 is no more than 0.3 below group 2).
#' @param crit_value Relevance criterion (dual criterion): the observed mean difference must be beyond this value in `direction`.
#'  - Default `null_value` means that significance is the only criterion.
#'  - E.g. with `direction = "greater"`, `crit_value = 0.1` requires an observed mean difference > 0.1 in addition to significance.
#'
#' @templateVar fn normal_diff
#' @template return
#' @template sim_inputs
#' @template core_references
#' @seealso [joint()]
#' @examples
#' # PoS for a two-arm trial: 100 participants/arm
#' pos::normal_diff(effect = 1, effect_sd = 0.5, resid_sd = 2, n1 = 100, direction = "greater")
#'
#' # Dual criterion: trial is successful if p < 2.5% (one-sided; default) and observed difference > 0.1
#' pos::normal_diff(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9,
#'                  n1 = 100, direction = "greater", crit_value = 0.1)
#'
#' # Validate against classical power when effect_sd = 0
#' # (using z; slightly above pwr::pwr.t.test() which uses t):
#' pos::normal_diff(effect = 0.3, effect_sd = 0, resid_sd = 0.9,
#'                  n1 = 100, direction = "greater", alpha = 0.05)
#' if (requireNamespace("pwr", quietly = TRUE)) {
#'   pwr::pwr.t.test(d = 0.3/0.9, n = 100, alternative = "greater")$power
#' }
#'
#' # One-sample test: set n2 = Inf
#' pos::normal_diff(effect = 0.3, effect_sd = 0, resid_sd = 0.9,
#'                  n1 = 100, n2 = Inf, direction = "greater", alpha = 0.05)
#' power.t.test(delta = 0.3, sd = 0.9, n = 100, type = "one.sample", alternative = "one.sided")$power
#'
#' # "Less" direction (group 1 mean < group 2 mean): pass a negative effect with direction = "less".
#' # With null_value = 0 the PoS mirrors the "greater" call with the sign flipped:
#' pos::normal_diff(effect = -0.3, effect_sd = 0.2, resid_sd = 0.9, n1 = 100, direction = "less")
#'
#' # A "less"-direction non-inferiority margin
#' # (lower is better; group 1 no more than 0.2 above group 2):
#' pos::normal_diff(effect = 0, effect_sd = 0.2, resid_sd = 0.9,
#'                  n1 = 100, null_value = 0.2, direction = "less")
#'
#' # Plot the predictive distribution with success/failure shading
#' pos::normal_diff(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9,
#'                  n1 = 100, direction = "greater", crit_value = 0.1, plot = TRUE)
#' @template small_samples
#' @export
normal_diff = function(effect, effect_sd, resid_sd, n1, n2 = n1, direction, alpha = 0.025,
                       null_value = 0, crit_value = null_value, plot = FALSE, invert = FALSE) {
  wald = .normal_diff(effect, effect_sd, resid_sd, n1, n2, direction, alpha, null_value, crit_value)
  .pos_closed_engine(wald, plot, invert)
}

# PoS math for normal_diff()
.normal_diff = function(effect, effect_sd = 0, resid_sd, n1, n2 = n1, direction,
                        alpha = 0.025, null_value = 0, crit_value = null_value) {
  .check_args(as.list(environment()))

  # SE with resid_sd known: inverse Fisher information for the mean difference
  se = resid_sd * sqrt(1 / n1 + 1 / n2)

  # Define success and PoS in the chosen direction
  sd_pred = sqrt(effect_sd^2 + se^2)
  if (direction == "greater") {
    crit_alpha = null_value + qnorm(1 - alpha) * se
    threshold = pmax(crit_alpha, crit_value)
    pos = pnorm((effect - threshold) / sd_pred)
  } else if (direction == "less") {
    crit_alpha = null_value - qnorm(1 - alpha) * se
    threshold = pmin(crit_alpha, crit_value)
    pos = pnorm((threshold - effect) / sd_pred)
  }

  # Return all parameters
  list(effect = effect, se = se, crit_alpha = crit_alpha, threshold = threshold, direction = direction,
       sd_pred = sd_pred, pos = pos,
       back_transform = identity, estimate_name = "Estimated mean difference",
       alpha = alpha, null_value = null_value, crit_value = crit_value, n2 = n2)
}


#' @describeIn normal_diff Minimum sample size for group 1 to achieve a target PoS.
#' @inheritParams negbin_rr_n
#' @examples
#' # Minimum n1 to achieve 80% PoS. n_total = 2*n1 since n2=n1 by default.
#' pos::normal_diff_n(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9, pos = 0.8, direction = "greater")
#'
#' # Corresponds to pwr when effect_sd = 0:
#' pos::normal_diff_n(effect = 0.3, effect_sd = 0, resid_sd = 0.9,
#'                    pos = 0.8, direction = "greater", alpha = 0.05)
#' if (requireNamespace("pwr", quietly = TRUE)) {
#'   pwr::pwr.t.test(d = 0.3/0.9, power = 0.8, alternative = "greater")$n
#' }
#'
#' # One-sample: set n2 = Inf
#' pos::normal_diff_n(effect = 0.3, effect_sd = 0, resid_sd = 0.9,
#'                    pos = 0.8, n2 = Inf, direction = "greater", alpha = 0.05)
#' power.t.test(delta = 0.3, sd = 0.9, power = 0.8, type = "one.sample", alternative = "one.sided")$n
#'
#' # 2:1 allocation: hold n2 = n1/2 throughout the search (returns n1 so n_total = n1 + n1/2)
#' pos::normal_diff_n(effect = 0.3, effect_sd = 0.2, resid_sd = 0.9,
#'                    pos = 0.8, n2 = \(n1) n1/2, direction = "greater")
#' @export
normal_diff_n = function(effect, effect_sd, resid_sd, pos, n2 = NULL, direction, alpha = 0.025,
                         null_value = 0, crit_value = null_value, interval = c(1, 10^6)) {
  pos_n = function(n) {
    normal_diff(effect, effect_sd, resid_sd, n1 = n, n2 = .resolve_n2(n2, n),
                direction = direction, alpha = alpha, null_value = null_value, crit_value = crit_value)
  }
  .solve_n(pos_n, pos, interval)
}


#' @describeIn normal_diff Monte Carlo PoS; inputs may be distributions (see Simulation inputs).
#'   A log-normal prior on `resid_sd` is natural (e.g. `dist_lognormal(-1, 0.3)`).
#' @inheritParams negbin_rr_sim
#' @examples
#' library(distributional)
#' set.seed(42)
#'
#' # Scalar inputs: equivalent to pos::normal_diff(effect_sd = 0)
#' pos::normal_diff_sim(effect = 1, resid_sd = 2, n1 = 100, direction = "greater")
#'
#' # With distributional priors: should be close to the closed-form result
#' pos::normal_diff_sim(effect = dist_normal(1, 0.5), resid_sd = 2,
#'                      n1 = 100, direction = "greater", ndraws = 1e5)
#' pos::normal_diff(effect = 1, effect_sd = 0.5, resid_sd = 2,
#'                  n1 = 100, direction = "greater")
#'
#' # Inspect how uncertainty in several parameters affects power
#' draws = pos::normal_diff_sim(
#'   effect = dist_normal(1, 0.5),
#'   resid_sd = dist_lognormal(-1, 0.6),
#'   n1 = dist_uniform(60, 80),
#'   direction = "greater",
#'   null_value = dist_uniform(-0.5, 0),  # sensitivity over the non-inferiority margin
#'   output = "draws"
#' )
#' @export
normal_diff_sim = function(effect, resid_sd, n1, n2 = n1, direction, alpha = 0.025,
                           null_value = 0, crit_value = null_value,
                           ndraws = 1e5, output = c("pos", "draws"), plot = FALSE, invert = FALSE) {
  # Draw parameters
  draws = data.frame(
    effect = .draw_param(effect, ndraws),
    resid_sd = .draw_param(resid_sd, ndraws),
    n1 = .draw_param(n1, ndraws),
    null_value = .draw_param(null_value, ndraws),
    alpha = .draw_param(alpha, ndraws)
  )

  # Draw only if supplied; otherwise reuse the null_value and n1 draws
  draws$crit_value = if (missing(crit_value)) draws$null_value else .draw_param(crit_value, ndraws)
  draws$n2 = if (missing(n2)) draws$n1 else .draw_param(n2, ndraws)

  .pos_sim_engine(draws, normal_diff, direction, output, plot, invert)
}
