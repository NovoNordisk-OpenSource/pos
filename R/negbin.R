#' Probability of Success for a negative binomial rate-ratio test
#'
#' - `negbin_rr()` computes the Probability of Success (PoS) for negative binomial
#'   count outcomes, using a one-sided Wald z-test on the
#'   log-rate ratio.
#' - `negbin_rr_n()` finds the sample size in group 1 (`n1`) for a target PoS.
#' - `negbin_rr_sim()` averages power over draws from the design prior
#'   (see Simulation inputs).
#'
#' `effect` is the log-rate ratio `log(mean1/mean2)`. Both `null_value` and
#' `crit_value` are on the same log scale, e.g. a non-inferiority margin of
#' RR = 1.25 is `null_value = log(1.25)`. `negbin_rr_sim()` additionally allows
#' non-normal priors and uncertainty in any parameter, and avoids the plug-in bias
#' of evaluating the standard error (SE) at the point `effect` (relevant when `effect_sd` is large).
#'
#' @details
#' The closed-form solution can be inspected in `pos:::.negbin_rr`. In math notation
#' for `direction == "less"`:
#' \deqn{
#'   \begin{array}{rcll}
#'     \mathrm{SE} &=& \sqrt{\dfrac{1/\mu_1 + \phi}{n_1} + \dfrac{1/\mu_2 + \phi}{n_2}}
#'       & \quad \text{Wald SE, } \mu_1 = \mu_2 e^{\delta} \\[8pt]
#'     \sigma_{\mathrm{pred}} &=& \sqrt{\sigma_{\mathrm{eff}}^2 + \mathrm{SE}^2}
#'       & \quad \text{predictive SD} \; (\sigma_{\mathrm{eff}} = \text{effect\_sd}) \\[4pt]
#'     c_\alpha &=& \delta_0 - z_{1-\alpha}\,\mathrm{SE}
#'       & \quad \text{significance criterion} \\[4pt]
#'     c &=& \min\!\bigl(c_\alpha,\;c_{\mathrm{value}}\bigr)
#'       & \quad \text{success threshold} \\[4pt]
#'     \mathrm{PoS} &=& \Phi\!\left(\dfrac{c - \delta}{\sigma_{\mathrm{pred}}}\right)
#'       & \quad \Phi = \text{standard normal CDF}
#'   \end{array}
#' }
#'
#' @param effect Prior mean of the true log-rate ratio, `log(mean1/mean2)`.
#' @param effect_sd Prior standard deviation of the true log-rate ratio, i.e., the
#'  prior is `Normal(effect, effect_sd)`.
#' @param mean2 Mean count per observation in group 2 (reference), i.e. rate x
#'   exposure time. The group 1 mean follows from `mean2` and `effect`.
#' @param dispersion Negative binomial overdispersion parameter \eqn{\phi}, so that
#'   \eqn{\mathrm{Var}(Y) = \mu + \phi\mu^2}. `dispersion = 0` is Poisson. This is
#'   \eqn{\phi = 1/\theta}, the reciprocal of \eqn{\theta}, which is called `size` in `rnbinom()` and
#'   `theta` in `MASS::glm.nb()` and `glmmTMB` (`nbinom2`). So if a fit reports `theta = 2`,
#'   use `dispersion = 0.5`. SAS `PROC GENMOD` reports \eqn{\phi} directly (as "Dispersion").
#' @param n1 Sample size in group 1.
#' @param n2 Sample size in group 2.
#'  - `n2 = n1` is equal allocation (default).
#'  - `n2 != n1` is unequal allocation. E.g., `n2 = 0.5*n1` is 2:1 allocation.
#'  - `n2 = Inf` is a one-sample test.
#'  - In `*_n()`, the default `NULL` is equal allocation. Pass a constant to fix group 2 (e.g. `Inf` for one-sample), or a function of `n1` to hold a ratio (e.g. `n2 = \(n1) n1/2` for 2:1).
#' @param alpha One-sided significance level. Defaults to `0.025` (one side of
#'   a two-sided 5% test, per ICH E9). Set `alpha = 1` to use `crit_value` as
#'   the only success criterion (no significance requirement).
#' @param direction Direction of success, i.e., which side of the success threshold counts
#'  as success: `"greater"` if higher estimates are better, `"less"` if lower estimates are
#'  better. There is no default, since this depends on the endpoint. `effect`, `null_value`,
#'  `crit_value`, and the correlations in [joint()] keep their sign regardless of `direction`.
#' @param null_value Null value for the log-rate ratio.
#'  - Default 0 (RR = 1) tests superiority.
#'  - Non-inferiority margin (on the log scale): e.g., `null_value = log(1.25)`.
#' @param crit_value Relevance criterion (dual criterion): the observed log-rate ratio must be beyond this value in `direction`. Typically has the same sign as `effect`.
#'  - Default `null_value` means that significance is the only criterion.
#'  - E.g. with `direction = "less"`, `log(0.9)` requires an observed rate reduction > 10% in addition to significance.
#' @param invert Logical. If `TRUE`, the opposite side of the success threshold
#'   counts as success (`1 - PoS`). Requires `crit_value = null_value`. Useful in [joint()]
#'   to get the probability of a specific outcome pattern, e.g. one unit succeeds
#'   while another fails. `plot = TRUE` also follows `invert`.
#' @param plot `FALSE` (default), `TRUE`, or a named list configuring the plot.
#'   The closed form requires scalar inputs for plotting. The list passes
#'   `main`, `xlab`, `ylab`, `xlim`, `ylim`, and `yaxt` to `plot()`.
#'   Two further options control \pkg{pos} annotations.
#'  - `lines`: which reference lines to draw, among `"null_value"`, `"crit_alpha"` and
#'    `"crit_value"` (default: all). Named elements also relabel the line, e.g.
#'    `c(crit_value = "MCID")`. `NULL` draws none. A fixed success threshold is always drawn
#'    (dashed black). The criteria `crit_alpha` and `crit_value` are dashed and `null_value` is dotted. In `*_sim()`, when the success threshold varies across draws, success and failure overlap:
#'    the shading is split per draw, its edge is the success boundary, and each varying reference line
#'    is drawn as the curve it alone would split at. See the
#'    \href{https://novonordisk-opensource.github.io/pos/articles/plotting.html}{plotting article} for how to read the plot.
#'  - `regions`: which region labels to write, among `"success"` and `"failure"` (default:
#'    both). Named elements replace the label word, e.g. `c(success = "Target met")`.
#'    `NULL` writes none. The shading is always drawn.
#'
#' @templateVar fn negbin_rr
#' @template return
#' @template sim_inputs
#' @template core_references
#' @seealso [poisson_rr()], [joint()]
#' @examples
#' # PoS for a two-arm trial: 100 participants/arm, expected 1-0.7/1.2 = 42% rate reduction
#' pos::negbin_rr(effect = log(0.7/1.2), effect_sd = 0.3, mean2 = 1.2, dispersion = 0.5,
#'                n1 = 100, direction = "less")
#'
#' # With dual criterion: must also observe log-RR < log(0.9)
#' pos::negbin_rr(effect = log(0.7), effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5,
#'                n1 = 100, direction = "less", crit_value = log(0.9))
#'
#' # If a previous study had RR = 0.7, group 2 rate = 4 events/year, and trial duration = 0.5 years:
#' pos::negbin_rr(effect = log(0.7), effect_sd = 0.2, mean2 = 4 * 0.5, dispersion = 0.5,
#'                n1 = 100, direction = "less")
#'
#' # Exactly matches PASSED (approach = 2) when effect_sd = 0
#' pos::negbin_rr(effect = log(1.9/2.5), effect_sd = 0, mean2 = 2.5, dispersion = 1/3,
#'                n1 = 100, direction = "less", alpha = 0.05)
#' if (requireNamespace("PASSED", quietly = TRUE)) {
#'   PASSED::power_NegativeBinomial(mu1 = 1.9, mu2 = 2.5, theta = 3,
#'     n1 = 100, n2 = 100, alternative = "one.sided", approach = 2)$power
#' }
#'
#' # One-sample test: set n2 = Inf
#' pos::negbin_rr(effect = log(0.7/1.2), effect_sd = 0.3, mean2 = 1.2, dispersion = 0.5,
#'                n1 = 100, n2 = Inf, direction = "less")
#'
#' # "Greater" direction (test for an increased rate): positive effect with direction = "greater"
#' pos::negbin_rr(effect = log(1.3), effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5,
#'                n1 = 100, direction = "greater")
#'
#' # Plot the predictive distribution with success/failure shading
#' pos::negbin_rr(effect = log(0.7), effect_sd = 0.2, mean2 = 1.2, dispersion = 0.5,
#'                n1 = 100, direction = "less", plot = TRUE)
#' @template small_samples
#' @export
negbin_rr = function(effect, effect_sd, mean2, dispersion, n1, n2 = n1, direction, alpha = 0.025,
                     null_value = 0, crit_value = null_value, plot = FALSE, invert = FALSE) {
  wald = .negbin_rr(effect, effect_sd, mean2, dispersion, n1, n2, direction, alpha, null_value, crit_value)
  .pos_closed_engine(wald, plot, invert)
}

# PoS math for negbin_rr()
.negbin_rr = function(effect, effect_sd = 0, mean2, dispersion, n1, n2 = n1, direction,
                      alpha = 0.025, null_value = 0, crit_value = null_value) {
  .check_args(as.list(environment()))

  # Wald SE: inverse Fisher information for the log-rate MLE
  mean1 = mean2 * exp(effect)
  se = sqrt((1 / n1) * (1 / mean1 + dispersion) + (1 / n2) * (1 / mean2 + dispersion))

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
       back_transform = exp, estimate_name = "Estimated rate ratio (RR)",
       alpha = alpha, null_value = null_value, crit_value = crit_value, n2 = n2)
}


#' @describeIn negbin_rr Minimum sample size for group 1 to achieve a target PoS.
#' @param pos PoS to achieve, in (0, 1). With `effect_sd > 0`,
#'   PoS is capped as n grows (SE -> 0), e.g. at
#'   \eqn{\Phi((\delta - \max(\delta_0, c_{\mathrm{value}}))/\sigma_{\mathrm{eff}})} for `direction = "greater"`,
#'   where \eqn{\delta_0} is `null_value`.
#'   PoS may also peak at a finite n and then fall towards the upper bound of `interval`
#'   (e.g. when `effect` is weaker than `crit_value`). The smallest n reaching `pos` is
#'   returned, and a `pos` above the peak gives an error.
#' @param interval Lower and upper search bounds for the group 1 sample size
#'   (`n1`). The result is unrounded.
#' @examples
#' # Minimum n1 to achieve 80% PoS. n_total = 2*n1 since n2=n1 by default.
#' pos::negbin_rr_n(effect = log(0.7/1.2), effect_sd = 0.3, mean2 = 1.2, dispersion = 0.5,
#'                  pos = 0.8, direction = "less")
#'
#' # Exactly matches PASSED (approach = 2) when effect_sd = 0
#' pos::negbin_rr_n(effect = log(1.9/2.5), effect_sd = 0, mean2 = 2.5, dispersion = 1/3,
#'                  pos = 0.8, direction = "less", alpha = 0.05)
#' if (requireNamespace("PASSED", quietly = TRUE)) {
#'   PASSED::power_NegativeBinomial(mu1 = 1.9, mu2 = 2.5, theta = 3, power = 0.8,
#'     alternative = "one.sided", approach = 2)$N
#' }
#'
#' # One-sample: set n2 = Inf
#' pos::negbin_rr_n(effect = log(0.7/1.2), effect_sd = 0.3, mean2 = 1.2, dispersion = 0.5,
#'                  pos = 0.8, n2 = Inf, direction = "less")
#' @export
negbin_rr_n = function(effect, effect_sd, mean2, dispersion, pos, n2 = NULL, direction, alpha = 0.025,
                       null_value = 0, crit_value = null_value, interval = c(1, 10^6)) {
  pos_n = function(n) {
    negbin_rr(effect, effect_sd, mean2, dispersion, n1 = n, n2 = .resolve_n2(n2, n),
              direction = direction, alpha = alpha, null_value = null_value, crit_value = crit_value)
  }
  .solve_n(pos_n, pos, interval)
}


#' @describeIn negbin_rr Monte Carlo PoS; inputs may be distributions (see Simulation inputs).
#' @param ndraws Number of Monte Carlo draws.
#' @param output
#'  - `"pos"` (default) returns a scalar PoS.
#'  - `"draws"` returns a data frame with one row per draw (see Value).
#' @examples
#' library(distributional)
#' set.seed(42)
#'
#' # Scalar inputs: equivalent to pos::negbin_rr(effect_sd = 0)
#' pos::negbin_rr_sim(effect = log(0.7), mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less")
#'
#' # With distributional priors: should be close to the closed-form result
#' pos::negbin_rr_sim(effect = dist_normal(log(0.7), 0.3), mean2 = 1.2, dispersion = 0.5,
#'                    n1 = 100, direction = "less", ndraws = 1e5)
#' pos::negbin_rr(effect = log(0.7), effect_sd = 0.3, mean2 = 1.2, dispersion = 0.5,
#'                n1 = 100, direction = "less")
#' @export
negbin_rr_sim = function(effect, mean2, dispersion, n1, n2 = n1, direction, alpha = 0.025,
                         null_value = 0, crit_value = null_value,
                         ndraws = 1e5, output = c("pos", "draws"), plot = FALSE, invert = FALSE) {
  # Draw parameters
  draws = data.frame(
    effect = .draw_param(effect, ndraws),
    mean2 = .draw_param(mean2, ndraws),
    dispersion = .draw_param(dispersion, ndraws),
    n1 = .draw_param(n1, ndraws),
    null_value = .draw_param(null_value, ndraws),
    alpha = .draw_param(alpha, ndraws)
  )

  # Draw only if supplied; otherwise reuse the null_value and n1 draws
  draws$crit_value = if (missing(crit_value)) draws$null_value else .draw_param(crit_value, ndraws)
  draws$n2 = if (missing(n2)) draws$n1 else .draw_param(n2, ndraws)

  .pos_sim_engine(draws, negbin_rr, direction, output, plot, invert)
}


# Negative binomial family - rate difference (identity scale) -------------

#' Probability of Success for a negative binomial rate-difference test
#'
#' - `negbin_rd()` computes the Probability of Success (PoS) for negative binomial
#'   count outcomes, using a one-sided Wald z-test on the
#'   rate difference.
#' - `negbin_rd_n()` finds the sample size in group 1 (`n1`) for a target PoS.
#' - `negbin_rd_sim()` averages power over draws from the design prior
#'   (see Simulation inputs).
#'
#' `effect` is the rate difference `mean1 - mean2`. Both `null_value` and
#' `crit_value` are on the same (identity) scale, e.g. a non-inferiority margin
#' of 0.1 events is `null_value = 0.1`. Requires `mean1 = mean2 + effect > 0`;
#' for rate ratios prefer [negbin_rr()]. `negbin_rd_sim()` drops draws that violate this, with a
#' warning, which is equivalent to truncating the prior (as with `distributional::dist_truncated()`).
#' `negbin_rd_sim()` additionally allows
#' non-normal priors and uncertainty in any parameter, and avoids the plug-in bias
#' of evaluating the standard error (SE) at the point `effect` (relevant when `effect_sd` is large).
#'
#' @details
#' The closed-form solution can be inspected in `pos:::.negbin_rd`. In math notation
#' for `direction == "less"`:
#' \deqn{
#'   \begin{array}{rcll}
#'     \mathrm{SE} &=& \sqrt{\dfrac{\mu_1(1 + \phi\mu_1)}{n_1} + \dfrac{\mu_2(1 + \phi\mu_2)}{n_2}}
#'       & \quad \text{Wald SE, } \mu_1 = \mu_2 + \delta \\[8pt]
#'     \sigma_{\mathrm{pred}} &=& \sqrt{\sigma_{\mathrm{eff}}^2 + \mathrm{SE}^2}
#'       & \quad \text{predictive SD} \; (\sigma_{\mathrm{eff}} = \text{effect\_sd}) \\[4pt]
#'     c_\alpha &=& \delta_0 - z_{1-\alpha}\,\mathrm{SE}
#'       & \quad \text{significance criterion} \\[4pt]
#'     c &=& \min\!\bigl(c_\alpha,\;c_{\mathrm{value}}\bigr)
#'       & \quad \text{success threshold} \\[4pt]
#'     \mathrm{PoS} &=& \Phi\!\left(\dfrac{c - \delta}{\sigma_{\mathrm{pred}}}\right)
#'       & \quad \Phi = \text{standard normal CDF}
#'   \end{array}
#' }
#'
#' @inheritParams negbin_rr
#' @param effect Prior mean of the true rate difference, `mean1 - mean2`.
#' @param effect_sd Prior standard deviation of the true rate difference, i.e., the
#'  prior is `Normal(effect, effect_sd)`.
#' @param null_value Null value for the rate difference.
#'  - Default 0 (mean1 = mean2) tests superiority.
#'  - Non-inferiority margin: e.g., `null_value = 0.1`.
#' @param crit_value Relevance criterion (dual criterion): the observed rate difference must be beyond this value in `direction`. Typically has the same sign as `effect`.
#'  - Default `null_value` means that significance is the only criterion.
#'  - E.g. with `direction = "less"`, `-0.1` requires an observed rate difference below -0.1 in addition to significance.
#'
#' @templateVar fn negbin_rd
#' @template return
#' @template sim_inputs
#' @template core_references
#' @seealso [negbin_rr()], [poisson_rd()], [joint()]
#' @examples
#' # PoS for a two-arm trial: 100 participants/arm, expected rate difference -0.5 (group 2 rate 1.2)
#' pos::negbin_rd(effect = -0.5, effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5,
#'                n1 = 100, direction = "less")
#'
#' # Dual criterion: must also observe a rate difference below -0.3
#' pos::negbin_rd(effect = -0.5, effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5,
#'                n1 = 100, direction = "less", crit_value = -0.3)
#'
#' # One-sample test: set n2 = Inf
#' pos::negbin_rd(effect = -0.5, effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5,
#'                n1 = 100, n2 = Inf, direction = "less")
#'
#' # "Greater" direction (group 1 rate > group 2 rate): positive effect with direction = "greater"
#' pos::negbin_rd(effect = 0.5, effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5,
#'                n1 = 100, direction = "greater")
#'
#' # Plot the predictive distribution with success/failure shading
#' pos::negbin_rd(effect = -0.5, effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5,
#'                n1 = 100, direction = "less", plot = TRUE)
#' @template small_samples
#' @export
negbin_rd = function(effect, effect_sd, mean2, dispersion, n1, n2 = n1, direction, alpha = 0.025,
                     null_value = 0, crit_value = null_value, plot = FALSE, invert = FALSE) {
  wald = .negbin_rd(effect, effect_sd, mean2, dispersion, n1, n2, direction, alpha, null_value, crit_value)
  .pos_closed_engine(wald, plot, invert)
}

# PoS math for negbin_rd()
.negbin_rd = function(effect, effect_sd = 0, mean2, dispersion, n1, n2 = n1, direction,
                      alpha = 0.025, null_value = 0, crit_value = null_value) {
  .check_args(as.list(environment()))

  # Wald SE: variance of the difference in mean rates (Var(Y) = mu + dispersion*mu^2)
  mean1 = mean2 + effect
  mean1[mean1 <= 0] = NaN  # impossible: NaN propagates to se, threshold and pos
  se = sqrt((mean1 + dispersion * mean1^2) / n1 + (mean2 + dispersion * mean2^2) / n2)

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
       back_transform = identity, estimate_name = "Estimated rate difference (RD)", impossible = "mean1 <= 0",
       alpha = alpha, null_value = null_value, crit_value = crit_value, n2 = n2)
}


#' @describeIn negbin_rd Minimum sample size for group 1 to achieve a target PoS.
#' @inheritParams negbin_rr_n
#' @examples
#' # Minimum n1 to achieve 80% PoS. n_total = 2*n1 since n2=n1 by default.
#' pos::negbin_rd_n(effect = -0.5, effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5,
#'                  pos = 0.8, direction = "less")
#'
#' # One-sample: set n2 = Inf
#' pos::negbin_rd_n(effect = -0.5, effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5,
#'                  pos = 0.8, n2 = Inf, direction = "less")
#' @export
negbin_rd_n = function(effect, effect_sd, mean2, dispersion, pos, n2 = NULL, direction, alpha = 0.025,
                       null_value = 0, crit_value = null_value, interval = c(1, 10^6)) {
  pos_n = function(n) {
    negbin_rd(effect, effect_sd, mean2, dispersion, n1 = n, n2 = .resolve_n2(n2, n),
              direction = direction, alpha = alpha, null_value = null_value, crit_value = crit_value)
  }
  .solve_n(pos_n, pos, interval)
}


#' @describeIn negbin_rd Monte Carlo PoS; inputs may be distributions (see Simulation inputs).
#' @inheritParams negbin_rr_sim
#' @examples
#' library(distributional)
#' set.seed(42)
#'
#' # Scalar inputs: equivalent to pos::negbin_rd(effect_sd = 0)
#' pos::negbin_rd_sim(effect = -0.5, mean2 = 1.2, dispersion = 0.5, n1 = 100, direction = "less")
#'
#' # With distributional priors: should be close to the closed-form result
#' pos::negbin_rd_sim(effect = dist_normal(-0.5, 0.15), mean2 = 1.2, dispersion = 0.5,
#'                    n1 = 100, direction = "less", ndraws = 1e5)
#' pos::negbin_rd(effect = -0.5, effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5,
#'                n1 = 100, direction = "less")
#' @export
negbin_rd_sim = function(effect, mean2, dispersion, n1, n2 = n1, direction, alpha = 0.025,
                         null_value = 0, crit_value = null_value,
                         ndraws = 1e5, output = c("pos", "draws"), plot = FALSE, invert = FALSE) {
  # Draw parameters
  draws = data.frame(
    effect = .draw_param(effect, ndraws),
    mean2 = .draw_param(mean2, ndraws),
    dispersion = .draw_param(dispersion, ndraws),
    n1 = .draw_param(n1, ndraws),
    null_value = .draw_param(null_value, ndraws),
    alpha = .draw_param(alpha, ndraws)
  )

  # Draw only if supplied; otherwise reuse the null_value and n1 draws
  draws$crit_value = if (missing(crit_value)) draws$null_value else .draw_param(crit_value, ndraws)
  draws$n2 = if (missing(n2)) draws$n1 else .draw_param(n2, ndraws)

  .pos_sim_engine(draws, negbin_rd, direction, output, plot, invert)
}
