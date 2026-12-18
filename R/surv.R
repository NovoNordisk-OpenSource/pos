#' Probability of Success for a survival hazard-ratio test
#'
#' **Unlike every other family in this package, sample size is given as events
#' (`events1`, `events2`), not observations**: the variance depends only on the
#' number of events, so planning on events avoids assumptions on accrual,
#' follow-up and dropout.
#'
#' - `surv_hr()` computes the Probability of Success (PoS) for
#'   time-to-event outcomes, using a one-sided Wald z-test on the log-hazard
#'   ratio.
#' - `surv_hr_n()` finds the number of events in group 1 for a target PoS.
#' - `surv_hr_sim()` averages power over draws from the design prior
#'   (see Simulation inputs).
#'
#' Covers the **log-rank test**, **Cox PH score/Wald tests**, and **exponential likelihood
#' ratio test**, all asymptotically equivalent under proportional hazards.
#' The log-rank test applies only to superiority (`null_value = 0`); for
#' non-inferiority margins, use the Wald test.
#' `effect` is the log-hazard ratio `log(HR)`. Both `null_value`
#' and `crit_value` are on the same log scale, e.g. a non-inferiority margin of
#' HR = 1.25 is `null_value = log(1.25)`.
#'
#' @inheritParams negbin_rr
#' @param effect Prior mean of the true log-hazard ratio, `log(HR)`.
#' @param effect_sd Prior standard deviation of the true log-hazard ratio, i.e., the
#'  prior is `Normal(effect, effect_sd)`.
#' @param events1 Expected number of events in group 1 (**not** observations).
#' @param events2 Expected number of events in group 2 (**not** observations).
#'  - `events2 = events1` (default) reproduces Schoenfeld for 1:1 allocation. For
#'    other ratios, split total events by the allocation ratio (see Details).
#'  - `events2 = Inf` is a one-sample test (group 2 has a known hazard).
#'  - In `surv_hr_n()`, the default `NULL` mirrors `events1`. Pass a constant to fix group 2,
#'    or a function of `events1` to hold a split (e.g. `events2 = \(e1) e1/2`).
#' @param null_value Null value for the log-HR.
#'  - Default 0 (HR = 1) tests superiority.
#'  - Non-inferiority margin (on the log scale): e.g., `null_value = log(1.25)`.
#' @param crit_value Relevance criterion (dual criterion): the observed log-HR must be beyond this value in `direction`. Typically has the same sign as `effect`.
#'  - Default `null_value` means that significance is the only criterion.
#'  - E.g. with `direction = "less"`, `log(0.9)` requires an observed HR < 0.9 in addition to significance.
#'
#' @details
#' The closed-form solution can be inspected in `pos:::.surv_hr`. In math notation
#' for `direction == "less"`:
#' \deqn{
#'   \begin{array}{rcll}
#'     \mathrm{SE} &=& \sqrt{1/d_1 + 1/d_2}
#'       & \quad \text{Wald SE; } d_1, d_2 = \text{expected events in group 1, 2} \\[6pt]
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
#' Splitting the total events \eqn{D = d_1 + d_2} by the allocation ratio \eqn{r}
#' (group 1:group 2), i.e., \eqn{d_1 = D\pi} and \eqn{d_2 = D(1-\pi)} with
#' \eqn{\pi = r/(1+r)}, gives the Schoenfeld (1983) SE \eqn{1/\sqrt{D\pi(1-\pi)}},
#' which is commonly used, e.g. by \pkg{rpact}. It assumes that events follow the allocation ratio, which holds
#' exactly only when HR = 1. Alternatively, split by the expected events under the
#' assumed `effect` (roughly `events1 = D*r*HR/(r*HR + 1)` when events are rare). Neither
#' is uniformly more accurate: Schoenfeld is close at 1:1 allocation, and with
#' unequal allocation the two tend to bracket the simulated classical power (see
#' the \href{https://novonordisk-opensource.github.io/pos/articles/survival.html}{time-to-event article}).
#'
#' @templateVar fn surv_hr
#' @templateVar n_name `events1` (number of events in group 1)
#' @template return
#' @template sim_inputs
#' @template core_references
#' @template surv_references
#' @seealso [joint()]
#' @examples
#' # PoS for a two-arm trial: 150 events/arm, HR = 0.6
#' pos::surv_hr(effect = log(0.6), effect_sd = 0.2, events1 = 150, direction = "less")
#'
#' # With dual criterion: must also observe log-HR < log(0.7)
#' pos::surv_hr(effect = log(0.6), effect_sd = 0.2,
#'              events1 = 150, direction = "less", crit_value = log(0.7))
#'
#' # "Greater" direction (test for an increased hazard / harm):
#' # positive effect with direction = "greater"
#' pos::surv_hr(effect = log(1.3), effect_sd = 0.2, events1 = 150, direction = "greater")
#'
#' # Schoenfeld (as in rpact): 300 events, 2:1 randomization -> split events 200/100
#' pos::surv_hr(effect = log(0.7), effect_sd = 0, events1 = 200, events2 = 100, direction = "less")
#' if (requireNamespace("rpact", quietly = TRUE)) {
#'   rpact::getPowerSurvival(
#'     design = rpact::getDesignGroupSequential(kMax = 1, alpha = 0.025, sided = 1),
#'     hazardRatio = 0.7, directionUpper = FALSE, allocationRatioPlanned = 2,
#'     maxNumberOfEvents = 300, maxNumberOfSubjects = 1e5
#'   )$overallReject
#' }
#'
#' # Expected event split under HR = 0.7: q = 2*0.7 / (2*0.7 + 1) = 0.58
#' pos::surv_hr(effect = log(0.7), effect_sd = 0,
#'              events1 = 0.58 * 300, events2 = 0.42 * 300, direction = "less")
#'
#' # One-sample test (historical control): set events2 = Inf
#' pos::surv_hr(effect = log(0.6), effect_sd = 0.2, events1 = 100, events2 = Inf, direction = "less")
#'
#' # Plot the predictive distribution with success/failure shading
#' pos::surv_hr(effect = log(0.6), effect_sd = 0.2, events1 = 150, direction = "less", plot = TRUE)
#' @template small_samples
#' @export
surv_hr = function(effect, effect_sd, events1, events2 = events1, direction, alpha = 0.025,
                   null_value = 0, crit_value = null_value, plot = FALSE, invert = FALSE) {
  wald = .surv_hr(effect, effect_sd, events1, events2, direction, alpha, null_value, crit_value)
  .pos_closed_engine(wald, plot, invert)
}

# PoS math for surv_hr()
.surv_hr = function(effect, effect_sd = 0, events1, events2 = events1, direction,
                    alpha = 0.025, null_value = 0, crit_value = null_value) {
  .check_args(as.list(environment()))

  # Wald SE of the log-HR (inverse Fisher information; exponential/Cox with rare events)
  se = sqrt(1 / events1 + 1 / events2)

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
       back_transform = exp, estimate_name = "Estimated hazard ratio (HR)",
       alpha = alpha, null_value = null_value, crit_value = crit_value, n2 = events2)
}


#' @describeIn surv_hr Minimum number of events in group 1 to achieve a target PoS.
#' @inheritParams negbin_rr_n
#' @param interval Lower and upper search bounds for the number of events
#'   in group 1 (`events1`). The result is unrounded.
#' @examples
#' # Minimum events in group 1 to achieve 80% PoS (events2 = events1 by default)
#' pos::surv_hr_n(effect = log(0.7), effect_sd = 0.3, pos = 0.8, direction = "less")
#'
#' # Keep the Schoenfeld 2:1 split while searching (total events = 1.5 * events1)
#' pos::surv_hr_n(effect = log(0.7), effect_sd = 0.2,
#'                pos = 0.8, events2 = \(e1) e1/2, direction = "less")
#'
#' # One-sample: set events2 = Inf
#' pos::surv_hr_n(effect = log(0.7), effect_sd = 0.3, pos = 0.8, events2 = Inf, direction = "less")
#' @export
surv_hr_n = function(effect, effect_sd, pos, events2 = NULL, direction, alpha = 0.025,
                     null_value = 0, crit_value = null_value, interval = c(1, 10^6)) {
  pos_n = function(n) {
    surv_hr(effect, effect_sd, events1 = n, events2 = .resolve_n2(events2, n),
            direction = direction, alpha = alpha, null_value = null_value, crit_value = crit_value)
  }
  .solve_n(pos_n, pos, interval)
}


#' @describeIn surv_hr Monte Carlo PoS; inputs may be distributions (see Simulation inputs).
#' @inheritParams negbin_rr_sim
#' @examples
#' library(distributional)
#' set.seed(42)
#'
#' # With distributional priors: matches the closed-form result within Monte Carlo error
#' pos::surv_hr_sim(effect = dist_normal(log(0.6), 0.3),
#'                  events1 = 150, direction = "less", crit_value = log(0.75))
#' pos::surv_hr(effect = log(0.6), effect_sd = 0.3,
#'              events1 = 150, direction = "less", crit_value = log(0.75))
#' @export
surv_hr_sim = function(effect, events1, events2 = events1, direction, alpha = 0.025,
                       null_value = 0, crit_value = null_value,
                       ndraws = 1e5, output = c("pos", "draws"), plot = FALSE, invert = FALSE) {
  # Draw parameters
  draws = data.frame(
    effect = .draw_param(effect, ndraws),
    events1 = .draw_param(events1, ndraws),
    null_value = .draw_param(null_value, ndraws),
    alpha = .draw_param(alpha, ndraws)
  )

  # Draw only if supplied; otherwise reuse the null_value and events1 draws
  draws$crit_value = if (missing(crit_value)) draws$null_value else .draw_param(crit_value, ndraws)
  draws$events2 = if (missing(events2)) draws$events1 else .draw_param(events2, ndraws)

  .pos_sim_engine(draws, surv_hr, direction, output, plot, invert)
}
