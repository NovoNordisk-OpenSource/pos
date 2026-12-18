# Binomial family - odds ratio (log scale) --------------------------------

#' Probability of Success for a binomial odds-ratio test (logistic)
#'
#' - `binom_or()` computes the Probability of Success (PoS) for binary
#'   outcomes, using a one-sided Wald z-test on the log-odds ratio.
#'   This corresponds to logistic regression: `effect` is the coefficient `beta_1`
#'   in `logit(p) = beta_0 + beta_1 * x`, where `x` indicates group 1, i.e. `log(OR)`.
#' - `binom_or_n()` finds the sample size in group 1 (`n1`) for a target PoS.
#' - `binom_or_sim()` averages power over draws from the design prior
#'   (see Simulation inputs).
#'
#' `effect` is the log-odds ratio `log(OR)`. Both `null_value` and `crit_value`
#' are on the same log scale, e.g. a non-inferiority margin of OR = 0.8 is
#' `null_value = log(0.8)`. `binom_or_sim()` additionally allows non-normal priors
#' and uncertainty in any parameter, and avoids the plug-in bias of evaluating the standard error (SE)
#' at the point `effect` (relevant when `effect_sd` is large).
#'
#' @details
#' The closed-form solution can be inspected in `pos:::.binom_or`. In math notation
#' for `direction == "greater"`:
#' \deqn{
#'   \begin{array}{rcll}
#'     \mathrm{SE} &=& \sqrt{\dfrac{1}{n_1 p_1(1-p_1)} + \dfrac{1}{n_2 p_2(1-p_2)}}
#'       & \quad \text{Wald SE, } p_1 = \mathrm{expit}(\mathrm{logit}(p_2) + \delta) \\[8pt]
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
#' @param effect Prior mean of the true log-odds ratio, `log(OR)`.
#' @param effect_sd Prior standard deviation of the true log-odds ratio, i.e., the
#'  prior is `Normal(effect, effect_sd)`.
#' @param prob2 Event probability in group 2 (reference).
#' @param null_value Null value for the log-odds ratio.
#'  - Default 0 (OR = 1) tests superiority.
#'  - Non-inferiority margin (on the log scale): e.g., `log(0.8)`.
#' @param crit_value Relevance criterion (dual criterion): the observed log-odds ratio must be beyond this value in `direction`. Typically has the same sign as `effect`.
#'  - Default `null_value` means that significance is the only criterion.
#'
#' @templateVar fn binom_or
#' @template return
#' @template sim_inputs
#' @template core_references
#' @seealso [binom_rr()], [binom_rd()], [joint()]
#' @examples
#' # PoS for a two-arm trial: 400 participants/arm, expected OR = 1.5 (30% events in group 2)
#' pos::binom_or(effect = log(1.5), effect_sd = 0.2, prob2 = 0.3, n1 = 400, direction = "greater")
#'
#' # Dual criterion: trial is successful only if also observed OR > 1.4
#' pos::binom_or(effect = log(1.5), effect_sd = 0.2, prob2 = 0.3,
#'               n1 = 400, direction = "greater", crit_value = log(1.4))
#'
#' # Validate against classical power when effect_sd = 0
#' # (small difference due to Demidenko variance correction in pwrss):
#' pos::binom_or(effect = log(1.5), effect_sd = 0, prob2 = 0.3,
#'               n1 = 300, direction = "greater", alpha = 0.05)
#' if (requireNamespace("pwrss", quietly = TRUE)) {
#'   pwrss::power.z.logistic(base.prob = 0.3, odds.ratio = 1.5, n = 600, alpha = 0.05,
#'     alternative = "one.sided", distribution = "bernoulli", verbose = FALSE)$power
#' }
#'
#' # One-sample test: set n2 = Inf
#' pos::binom_or(effect = log(1.5), effect_sd = 0.2, prob2 = 0.3,
#'               n1 = 400, n2 = Inf, direction = "greater")
#'
#' # "Less" direction (group 1 odds < group 2 odds): negative effect with direction = "less"
#' pos::binom_or(effect = log(1/1.5), effect_sd = 0.2, prob2 = 0.3, n1 = 400, direction = "less")
#'
#' # Plot the predictive distribution with success/failure shading
#' pos::binom_or(effect = log(1.5), effect_sd = 0.2, prob2 = 0.3,
#'               n1 = 400, direction = "greater", plot = TRUE)
#' @template small_samples
#' @export
binom_or = function(effect, effect_sd, prob2, n1, n2 = n1, direction, alpha = 0.025,
                    null_value = 0, crit_value = null_value, plot = FALSE, invert = FALSE) {
  wald = .binom_or(effect, effect_sd, prob2, n1, n2, direction, alpha, null_value, crit_value)
  .pos_closed_engine(wald, plot, invert)
}

# PoS math for binom_or()
.binom_or = function(effect, effect_sd = 0, prob2, n1, n2 = n1, direction,
                     alpha = 0.025, null_value = 0, crit_value = null_value) {
  .check_args(as.list(environment()))

  # Wald SE: inverse Fisher information for the log-odds MLE
  prob1 = plogis(qlogis(prob2) + effect)
  se = sqrt(1 / (n1 * prob1 * (1 - prob1)) + 1 / (n2 * prob2 * (1 - prob2)))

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
       back_transform = exp, estimate_name = "Estimated odds ratio (OR)",
       alpha = alpha, null_value = null_value, crit_value = crit_value, n2 = n2)
}


#' @describeIn binom_or Minimum sample size for group 1 to achieve a target PoS.
#' @inheritParams negbin_rr_n
#' @examples
#' # Minimum n1 to achieve 80% PoS. n_total = 2*n1 since n2=n1 by default.
#' pos::binom_or_n(effect = log(1.5), effect_sd = 0.3, prob2 = 0.3, pos = 0.8, direction = "greater")
#'
#' # Corresponds approximately to pwrss when effect_sd = 0:
#' pos::binom_or_n(effect = log(1.5), effect_sd = 0, prob2 = 0.3,
#'                 pos = 0.8, direction = "greater", alpha = 0.05)
#' if (requireNamespace("pwrss", quietly = TRUE)) {
#'   pwrss::power.z.logistic(base.prob = 0.3, odds.ratio = 1.5, power = 0.8, alpha = 0.05,
#'     alternative = "one.sided", distribution = "bernoulli", verbose = FALSE)$n / 2
#' }
#'
#' # One-sample: set n2 = Inf
#' pos::binom_or_n(effect = log(1.5), effect_sd = 0.3, prob2 = 0.3,
#'                 pos = 0.8, n2 = Inf, direction = "greater")
#' @export
binom_or_n = function(effect, effect_sd, prob2, pos, n2 = NULL, direction, alpha = 0.025,
                      null_value = 0, crit_value = null_value, interval = c(1, 10^6)) {
  pos_n = function(n) {
    binom_or(effect, effect_sd, prob2, n1 = n, n2 = .resolve_n2(n2, n),
             direction = direction, alpha = alpha, null_value = null_value, crit_value = crit_value)
  }
  .solve_n(pos_n, pos, interval)
}


#' @describeIn binom_or Monte Carlo PoS; inputs may be distributions (see Simulation inputs).
#'   A beta prior on `prob2` is natural (e.g. `dist_beta(3, 7)` for ~30% events in group 2).
#' @inheritParams negbin_rr_sim
#' @examples
#' library(distributional)
#' set.seed(42)
#'
#' # Scalar inputs: equivalent to pos::binom_or(effect_sd = 0)
#' pos::binom_or_sim(effect = log(1.5), prob2 = 0.3, n1 = 300, direction = "greater")
#'
#' # With distributional priors: should be close to the closed-form result
#' pos::binom_or_sim(effect = dist_normal(log(1.5), 0.3), prob2 = 0.3,
#'                   n1 = 300, direction = "greater", ndraws = 1e5)
#' pos::binom_or(effect = log(1.5), effect_sd = 0.3, prob2 = 0.3, n1 = 300, direction = "greater")
#'
#' # Beta prior on prob2
#' pos::binom_or_sim(effect = log(1.5), prob2 = dist_beta(3, 7),
#'                   n1 = 300, direction = "greater", ndraws = 1e5)
#' @export
binom_or_sim = function(effect, prob2, n1, n2 = n1, direction, alpha = 0.025,
                        null_value = 0, crit_value = null_value,
                        ndraws = 1e5, output = c("pos", "draws"), plot = FALSE, invert = FALSE) {
  # Draw parameters
  draws = data.frame(
    effect = .draw_param(effect, ndraws),
    prob2 = .draw_param(prob2, ndraws),
    n1 = .draw_param(n1, ndraws),
    null_value = .draw_param(null_value, ndraws),
    alpha = .draw_param(alpha, ndraws)
  )

  # Draw only if supplied; otherwise reuse the null_value and n1 draws
  draws$crit_value = if (missing(crit_value)) draws$null_value else .draw_param(crit_value, ndraws)
  draws$n2 = if (missing(n2)) draws$n1 else .draw_param(n2, ndraws)

  .pos_sim_engine(draws, binom_or, direction, output, plot, invert)
}


# Binomial family - risk ratio (log scale) --------------------------------

#' Probability of Success for a binomial risk-ratio test
#'
#' - `binom_rr()` computes the Probability of Success (PoS) for binary
#'   outcomes, using a one-sided Wald z-test on the log-risk ratio.
#' - `binom_rr_n()` finds the sample size in group 1 (`n1`) for a target PoS.
#' - `binom_rr_sim()` averages power over draws from the design prior
#'   (see Simulation inputs).
#'
#' `effect` is the log-risk ratio `log(RR)`. Both `null_value` and `crit_value`
#' are on the same log scale, e.g. a non-inferiority margin of RR = 0.8 is
#' `null_value = log(0.8)`. The implied probability `prob1 = prob2 * exp(effect)`
#' must lie in (0, 1). `binom_rr_sim()` warns and drops draws outside this range,
#' which is equivalent to truncating the prior. For high `prob2` prefer [binom_or()].
#' `binom_rr_sim()` additionally allows
#' non-normal priors and uncertainty in any parameter, and avoids the plug-in bias
#' of evaluating the standard error (SE) at the point `effect` (relevant when `effect_sd` is large).
#'
#' @details
#' The closed-form solution can be inspected in `pos:::.binom_rr`. In math notation
#' for `direction == "greater"`:
#' \deqn{
#'   \begin{array}{rcll}
#'     \mathrm{SE} &=& \sqrt{\dfrac{1-p_1}{n_1 p_1} + \dfrac{1-p_2}{n_2 p_2}}
#'       & \quad \text{Wald SE, } p_1 = p_2 e^{\delta} \\[8pt]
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
#' @inheritParams binom_or
#' @param effect Prior mean of the true log-risk ratio, `log(RR)`.
#' @param effect_sd Prior standard deviation of the true log-risk ratio, i.e., the
#'  prior is `Normal(effect, effect_sd)`.
#' @param null_value Null value for the log-risk ratio.
#'  - Default 0 (RR = 1) tests superiority.
#'  - Non-inferiority margin (on the log scale): e.g., `log(0.8)`.
#' @param crit_value Relevance criterion (dual criterion): the observed log-risk ratio must be beyond this value in `direction`. Typically has the same sign as `effect`.
#'  - Default `null_value` means that significance is the only criterion.
#'
#' @templateVar fn binom_rr
#' @template return
#' @template sim_inputs
#' @template core_references
#' @seealso [binom_or()], [binom_rd()], [joint()]
#' @examples
#' # PoS for a two-arm trial: 400 participants/arm, expected RR = 1.5 (30% events in group 2)
#' pos::binom_rr(effect = log(1.5), effect_sd = 0.2, prob2 = 0.3, n1 = 400, direction = "greater")
#'
#' # Dual criterion: trial is successful only if also observed RR > 1.4
#' pos::binom_rr(effect = log(1.5), effect_sd = 0.2, prob2 = 0.3,
#'               n1 = 400, direction = "greater", crit_value = log(1.4))
#'
#' # One-sample test: set n2 = Inf
#' pos::binom_rr(effect = log(1.5), effect_sd = 0.2, prob2 = 0.3,
#'               n1 = 400, n2 = Inf, direction = "greater")
#'
#' # "Less" direction (group 1 risk < group 2 risk): negative effect with direction = "less"
#' pos::binom_rr(effect = log(1/1.5), effect_sd = 0.2, prob2 = 0.3, n1 = 400, direction = "less")
#'
#' # Plot the predictive distribution with success/failure shading
#' pos::binom_rr(effect = log(1.5), effect_sd = 0.2, prob2 = 0.3,
#'               n1 = 400, direction = "greater", plot = TRUE)
#' @template small_samples
#' @export
binom_rr = function(effect, effect_sd, prob2, n1, n2 = n1, direction, alpha = 0.025,
                    null_value = 0, crit_value = null_value, plot = FALSE, invert = FALSE) {
  wald = .binom_rr(effect, effect_sd, prob2, n1, n2, direction, alpha, null_value, crit_value)
  .pos_closed_engine(wald, plot, invert)
}

.binom_rr = function(effect, effect_sd = 0, prob2, n1, n2 = n1, direction,
                     alpha = 0.025, null_value = 0, crit_value = null_value) {
  .check_args(as.list(environment()))

  # Wald SE: delta-method variance of the log-risk ratio
  prob1 = prob2 * exp(effect)
  prob1[prob1 <= 0 | prob1 >= 1] = NaN  # impossible: NaN propagates to se, threshold and pos
  se = sqrt((1 - prob1) / (n1 * prob1) + (1 - prob2) / (n2 * prob2))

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
       back_transform = exp, estimate_name = "Estimated risk ratio (RR)", impossible = "prob1 outside (0, 1)",
       alpha = alpha, null_value = null_value, crit_value = crit_value, n2 = n2)
}


#' @describeIn binom_rr Minimum sample size for group 1 to achieve a target PoS.
#' @inheritParams negbin_rr_n
#' @examples
#' # Minimum n1 to achieve 80% PoS. n_total = 2*n1 since n2=n1 by default.
#' pos::binom_rr_n(effect = log(1.5), effect_sd = 0.3, prob2 = 0.3, pos = 0.8, direction = "greater")
#'
#' # One-sample: set n2 = Inf
#' pos::binom_rr_n(effect = log(1.5), effect_sd = 0.3, prob2 = 0.3,
#'                 pos = 0.8, n2 = Inf, direction = "greater")
#' @export
binom_rr_n = function(effect, effect_sd, prob2, pos, n2 = NULL, direction, alpha = 0.025,
                      null_value = 0, crit_value = null_value, interval = c(1, 10^6)) {
  pos_n = function(n) {
    binom_rr(effect, effect_sd, prob2, n1 = n, n2 = .resolve_n2(n2, n),
             direction = direction, alpha = alpha, null_value = null_value, crit_value = crit_value)
  }
  .solve_n(pos_n, pos, interval)
}


#' @describeIn binom_rr Monte Carlo PoS; inputs may be distributions (see Simulation inputs).
#'   Use a low `prob2` so `prob2 * exp(effect)` stays below 1 across the prior.
#' @inheritParams negbin_rr_sim
#' @examples
#' library(distributional)
#' set.seed(42)
#'
#' # Scalar inputs: equivalent to pos::binom_rr(effect_sd = 0)
#' pos::binom_rr_sim(effect = log(1.5), prob2 = 0.1, n1 = 300, direction = "greater")
#'
#' # With distributional priors: should be close to the closed-form result.
#' # Use a low prob2 so prob2 * exp(effect) stays below 1 across the prior.
#' pos::binom_rr_sim(effect = dist_normal(log(1.5), 0.3), prob2 = 0.1,
#'                   n1 = 300, direction = "greater", ndraws = 1e5)
#' pos::binom_rr(effect = log(1.5), effect_sd = 0.3, prob2 = 0.1, n1 = 300, direction = "greater")
#'
#' # Beta prior on prob2 (a low prob2 keeps prob1 < 1)
#' pos::binom_rr_sim(effect = log(1.5), prob2 = dist_beta(2, 18),
#'                   n1 = 300, direction = "greater", ndraws = 1e5)
#' @export
binom_rr_sim = function(effect, prob2, n1, n2 = n1, direction, alpha = 0.025,
                        null_value = 0, crit_value = null_value,
                        ndraws = 1e5, output = c("pos", "draws"), plot = FALSE, invert = FALSE) {
  # Draw parameters
  draws = data.frame(
    effect = .draw_param(effect, ndraws),
    prob2 = .draw_param(prob2, ndraws),
    n1 = .draw_param(n1, ndraws),
    null_value = .draw_param(null_value, ndraws),
    alpha = .draw_param(alpha, ndraws)
  )

  # Draw only if supplied; otherwise reuse the null_value and n1 draws
  draws$crit_value = if (missing(crit_value)) draws$null_value else .draw_param(crit_value, ndraws)
  draws$n2 = if (missing(n2)) draws$n1 else .draw_param(n2, ndraws)

  .pos_sim_engine(draws, binom_rr, direction, output, plot, invert)
}


# Binomial family - risk difference (identity scale) ----------------------

#' Probability of Success for a binomial risk-difference test
#'
#' - `binom_rd()` computes the Probability of Success (PoS) for binary
#'   outcomes, using a one-sided Wald z-test on the risk difference.
#' - `binom_rd_n()` finds the sample size in group 1 (`n1`) for a target PoS.
#' - `binom_rd_sim()` averages power over draws from the design prior
#'   (see Simulation inputs).
#'
#' `effect` is the risk difference `prob1 - prob2`. Both `null_value` and
#' `crit_value` are on the same (identity) scale, e.g. a non-inferiority margin
#' of 0.05 is `null_value = -0.05`. Requires `prob1 = prob2 + effect` within
#' (0, 1). `binom_rd_sim()` drops draws that violate this, with a warning, which is
#' equivalent to truncating the prior (as with `distributional::dist_truncated()`).
#' `binom_rd_sim()` evaluates the standard error
#' (SE) at each drawn effect. The closed form uses the SE at the prior mean,
#' a plug-in approximation that can matter when `effect_sd` is large.
#'
#' @details
#' The closed-form solution can be inspected in `pos:::.binom_rd`. In math notation
#' for `direction == "greater"`:
#' \deqn{
#'   \begin{array}{rcll}
#'     \mathrm{SE} &=& \sqrt{\dfrac{p_1(1-p_1)}{n_1} + \dfrac{p_2(1-p_2)}{n_2}}
#'       & \quad \text{Wald SE (unpooled), } p_1 = p_2 + \delta \\[8pt]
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
#' @inheritParams binom_or
#' @param effect Prior mean of the true risk difference, `prob1 - prob2`.
#' @param effect_sd Prior standard deviation of the true risk difference, i.e., the
#'  prior is `Normal(effect, effect_sd)`.
#' @param null_value Null value for the risk difference.
#'  - Default 0 (prob1 = prob2) tests superiority.
#'  - Non-inferiority margin: e.g., `null_value = -0.05`.
#' @param crit_value Relevance criterion (dual criterion): the observed risk difference must be beyond this value in `direction`. Typically has the same sign as `effect`.
#'  - Default `null_value` means that significance is the only criterion.
#'
#' @templateVar fn binom_rd
#' @template return
#' @template sim_inputs
#' @template core_references
#' @seealso [binom_or()], [binom_rr()], [joint()]
#' @examples
#' # PoS for a two-arm trial: 400 participants/arm, expected risk difference 0.1
#' # (30% events in group 2)
#' pos::binom_rd(effect = 0.1, effect_sd = 0.03, prob2 = 0.3, n1 = 400, direction = "greater")
#'
#' # Dual criterion: trial is successful only if also observed RD > 0.05
#' pos::binom_rd(effect = 0.1, effect_sd = 0.03, prob2 = 0.3,
#'               n1 = 400, direction = "greater", crit_value = 0.05)
#'
#' # Validate against classical power when effect_sd = 0:
#' pos::binom_rd(effect = 0.1, effect_sd = 0, prob2 = 0.3,
#'               n1 = 300, direction = "greater", alpha = 0.05)
#' if (requireNamespace("pwrss", quietly = TRUE)) {
#'   pwrss::power.z.twoprops(prob1 = 0.4, prob2 = 0.3, n2 = 300, alpha = 0.05,
#'     alternative = "one.sided", std.error = "unpooled", verbose = FALSE)$power
#' }
#'
#' # One-sample test: set n2 = Inf
#' pos::binom_rd(effect = 0.1, effect_sd = 0.03, prob2 = 0.3,
#'               n1 = 400, n2 = Inf, direction = "greater")
#'
#' # "Less" direction (group 1 risk < group 2 risk): negative effect with direction = "less"
#' pos::binom_rd(effect = -0.1, effect_sd = 0.03, prob2 = 0.3, n1 = 400, direction = "less")
#'
#' # Plot the predictive distribution with success/failure shading
#' pos::binom_rd(effect = 0.1, effect_sd = 0.03, prob2 = 0.3,
#'               n1 = 400, direction = "greater", plot = TRUE)
#'
#' # One-sample: PoS of observing an event rate below 8%,
#' # given 100 events in 2000 historical participants
#' pos::binom_rd(
#'   effect = 100 / 2000,  # historical event rate
#'   effect_sd = sqrt((100 / 2000) * (1 - (100 / 2000)) / 2000),  # historical SE as prior SD
#'   prob2 = 0,    # 0 makes `effect` the event probability rather than a risk difference
#'   n1 = 50,      # small sample size to illustrate the Wald approximation
#'   n2 = Inf,     # one-sample design: group 2 is a known value
#'   alpha = 1,    # no significance requirement: crit_value is the only criterion
#'   direction = "less",
#'   crit_value = 0.08,  # success is an observed rate below 8%
#'   plot = TRUE   # notice predictive mass below 0 (Wald approximation)
#' )
#' @template small_samples
#' @export
binom_rd = function(effect, effect_sd, prob2, n1, n2 = n1, direction, alpha = 0.025,
                    null_value = 0, crit_value = null_value, plot = FALSE, invert = FALSE) {
  wald = .binom_rd(effect, effect_sd, prob2, n1, n2, direction, alpha, null_value, crit_value)
  .pos_closed_engine(wald, plot, invert)
}

.binom_rd = function(effect, effect_sd = 0, prob2, n1, n2 = n1, direction,
                     alpha = 0.025, null_value = 0, crit_value = null_value) {
  .check_args(as.list(environment()))

  # Wald SE: unpooled variance of the difference in proportions
  prob1 = prob2 + effect
  prob1[prob1 <= 0 | prob1 >= 1] = NaN  # impossible: NaN propagates to se, threshold and pos
  se = sqrt(prob1 * (1 - prob1) / n1 + prob2 * (1 - prob2) / n2)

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
       back_transform = identity, estimate_name = "Estimated risk difference (RD)", impossible = "prob1 outside (0, 1)",
       alpha = alpha, null_value = null_value, crit_value = crit_value, n2 = n2)
}


#' @describeIn binom_rd Minimum sample size for group 1 to achieve a target PoS.
#' @inheritParams negbin_rr_n
#' @examples
#' # Minimum n1 to achieve 80% PoS. n_total = 2*n1 since n2=n1 by default.
#' pos::binom_rd_n(effect = 0.1, effect_sd = 0.03, prob2 = 0.3, pos = 0.8, direction = "greater")
#'
#' # One-sample: set n2 = Inf
#' pos::binom_rd_n(effect = 0.1, effect_sd = 0.03, prob2 = 0.3,
#'                 pos = 0.8, n2 = Inf, direction = "greater")
#' @export
binom_rd_n = function(effect, effect_sd, prob2, pos, n2 = NULL, direction, alpha = 0.025,
                      null_value = 0, crit_value = null_value, interval = c(1, 10^6)) {
  pos_n = function(n) {
    binom_rd(effect, effect_sd, prob2, n1 = n, n2 = .resolve_n2(n2, n),
             direction = direction, alpha = alpha, null_value = null_value, crit_value = crit_value)
  }
  .solve_n(pos_n, pos, interval)
}


#' @describeIn binom_rd Monte Carlo PoS; inputs may be distributions (see Simulation inputs).
#'   A beta prior on `prob2` is natural (e.g. `dist_beta(3, 7)` for ~30% events in group 2).
#' @inheritParams negbin_rr_sim
#' @examples
#' library(distributional)
#' set.seed(42)
#'
#' # Scalar inputs: equivalent to pos::binom_rd(effect_sd = 0)
#' pos::binom_rd_sim(effect = 0.1, prob2 = 0.3, n1 = 300, direction = "greater")
#'
#' # With distributional priors: should be close to the closed-form result
#' pos::binom_rd_sim(effect = dist_normal(0.1, 0.03), prob2 = 0.3,
#'                   n1 = 300, direction = "greater", ndraws = 1e5)
#' pos::binom_rd(effect = 0.1, effect_sd = 0.03, prob2 = 0.3, n1 = 300, direction = "greater")
#'
#' # Beta prior on prob2
#' pos::binom_rd_sim(effect = 0.1, prob2 = dist_beta(3, 7),
#'                   n1 = 300, direction = "greater", ndraws = 1e5)
#' @export
binom_rd_sim = function(effect, prob2, n1, n2 = n1, direction, alpha = 0.025,
                        null_value = 0, crit_value = null_value,
                        ndraws = 1e5, output = c("pos", "draws"), plot = FALSE, invert = FALSE) {
  # Draw parameters
  draws = data.frame(
    effect = .draw_param(effect, ndraws),
    prob2 = .draw_param(prob2, ndraws),
    n1 = .draw_param(n1, ndraws),
    null_value = .draw_param(null_value, ndraws),
    alpha = .draw_param(alpha, ndraws)
  )

  # Draw only if supplied; otherwise reuse the null_value and n1 draws
  draws$crit_value = if (missing(crit_value)) draws$null_value else .draw_param(crit_value, ndraws)
  draws$n2 = if (missing(n2)) draws$n1 else .draw_param(n2, ndraws)

  .pos_sim_engine(draws, binom_rd, direction, output, plot, invert)
}
