#' Joint Probability of Success across multiple correlated tests
#'
#' Computes the joint Probability of Success (PoS), i.e., the probability that
#' **all** success criteria are met across multiple units. Each unit is one test,
#' specified by a per-unit function: a family function such as [normal_diff()],
#' [negbin_rr()], or [binom_or()], and units may use different families.
#'
#' Units are given as a two-level nested list. The levels are named after the
#' typical application: the outer level is studies and the inner level is
#' endpoints within a study. Studies may be **ragged** (different endpoints per
#' study, some shared). Three correlations are supported: between the *estimates*
#' of units in the same study (`cor_estimate`), between the *true effects* of
#' different endpoints (`cor_effect`), and between the true effects in different
#' studies (`cor_study`).
#'
#' @details
#' **Model.** Every unit reduces to a Wald estimator on the Wald scale
#' (e.g. mean difference, log-OR, risk difference, log-HR): for study \eqn{s} and endpoint
#' \eqn{e} the estimate is
#' \deqn{\hat\theta_{s,e} = \theta_{s,e} + \varepsilon_{s,e},}
#' where \eqn{\theta_{s,e}} is the true effect and \eqn{\varepsilon_{s,e}} is the sampling error,
#' and success is a half-line
#' \eqn{\{\hat\theta_{s,e} < c_{s,e}\}} or \eqn{\{\hat\theta_{s,e} > c_{s,e}\}},
#' where the success threshold \eqn{c_{s,e}} is the strictest of the two criteria,
#' `crit_alpha` (significance) and `crit_value` (relevance). Each family function computes it from its Wald standard error (SE).
#'
#' Stacking all present \eqn{(s,e)} units, \eqn{\hat\theta} is multivariate
#' normal with mean \eqn{\delta} (the assumed `effect` per unit) and covariance
#' \deqn{\Sigma = \Sigma_{\text{prior}} + \Sigma_{\text{samp}}.}
#'
#' \itemize{
#'   \item **Sampling** (estimation noise, shared data within a study):
#'     \eqn{\Sigma_{\text{samp}}[(s,e),(s',e')] = \mathrm{SE}_{s,e}\,\mathrm{SE}_{s',e'}\,
#'     R^{\text{est}}_{e,e'}} when \eqn{s=s'} and \eqn{0} across studies
#'     (independent data), where \eqn{R^{\text{est}}} is `cor_estimate`.
#'   \item **Prior** (parameter uncertainty, a separable structure):
#'     \eqn{\Sigma_{\text{prior}}[(s,e),(s',e')] = \sigma_{\mathrm{eff},s,e}\,\sigma_{\mathrm{eff},s',e'}\,
#'     R^{\text{eff}}_{e,e'}\,R^{\text{st}}_{s,s'}}, where \eqn{\sigma_{\mathrm{eff}}} is `effect_sd`,
#'     \eqn{R^{\text{eff}}} is the correlation between the true effects on
#'     different endpoints (`cor_effect`) and \eqn{R^{\text{st}}} is the
#'     cross-study correlation (`cor_study`).
#' }
#'
#' The diagonal is \eqn{\sigma_{\mathrm{eff}}^2 + \mathrm{SE}^2 = \sigma_{\mathrm{pred}}^2}, the squared predictive SD (`sd_pred`) of the
#' family functions, so a single unit reproduces its per-unit function, e.g.
#' [normal_diff()]. The joint PoS is the multivariate-normal orthant probability
#' \eqn{P(\hat\theta \in \text{success region})}.
#'
#' **Correlations are on the Wald scale.** All three correlations apply to the
#' estimates and effects as they are entered (e.g. mean difference, log-RR,
#' log-OR), so `direction` plays no role. A positive
#' correlation means that a higher value on one endpoint goes with a higher value
#' on the other - it does not "know" about a direction of benefit. A scalar like
#' `cor_effect = 0.5` applies the same value to every pair.
#'
#' **`cor_estimate` versus `cor_effect`.** These answer different questions.
#' `cor_estimate` is about *sampling*: given the true effects, how strongly do
#' the two estimates move together because they are computed from the same data
#' (e.g. the same participants)? `cor_effect` is about the *true effects*: if the
#' true effect on one endpoint is larger than assumed, is the true effect on the
#' other also larger than assumed?
#'
#' \itemize{
#'   \item `cor_estimate` can be estimated from earlier data: bootstrap the
#'     observations, compute both estimates in each resample and correlate them.
#'     A quick approximation is the within-group (residual) correlation of the two
#'     measured variables; for mean differences, it equals the sampling correlation. Do not pool groups,
#'     since the group difference itself induces correlation.
#'   \item `cor_effect = cor_estimate` is a good starting point when `effect`
#'     and `effect_sd` are the estimates and standard errors from one earlier
#'     study, because the prior uncertainty is then that study's sampling error.
#'     Otherwise, move it further from `0` (towards `1`, or `-1` for endpoints
#'     with opposite directions) when the endpoints reflect the same mechanism,
#'     so the true effects are larger or smaller than assumed on all of them together. Keep it
#'     near `0` when the effects are unrelated.
#' }
#'
#' **`cor_study` as a variance ratio.** For a shared endpoint across studies,
#' writing the true effect as a shared latent mean plus between-study
#' heterogeneity, `cor_study` equals the intraclass ratio
#' \eqn{V_{\text{shared}} / (V_{\text{shared}} + \tau^2_{\text{het}})}. So
#' `cor_study = 1` is a fully shared effect (no heterogeneity), `cor_study = 0`
#' is independent effects, and an intermediate value is partial heterogeneity.
#' Put the full prior SD of each study's true effect,
#' \eqn{\sqrt{V_{\text{shared}} + \tau^2}}, into `effect_sd` and pass the ratio as
#' `cor_study`. For a \pkg{bayesmeta} fit, this is
#' `fit$summary["sd", "mu"]^2 / fit$summary["sd", "theta"]^2`: two new studies
#' share the overall effect but not their deviations from it, so `cor_study = 1`
#' would overstate the joint PoS.
#'
#' **Evaluation.** The joint PoS is the multivariate-normal orthant probability,
#' evaluated with [mvtnorm::pmvnorm()]. With 3 or more units this uses randomized
#' quasi-Monte Carlo with an error of about 1e-4; call [set.seed()] first for
#' exactly reproducible results. Each unit's SE is evaluated at the assumed
#' `effect` (the plug-in approximation of the family functions).
#' Note that even though effects may be marginally normal, their joint
#' distribution is not necessarily multivariate normal, so this is an additional
#' assumption.
#'
#' For \pkg{distributional} priors and to avoid the plug-in (Jensen) bias, use the
#' Monte Carlo [joint_sim()].
#'
#' @param studies A named list of studies. Each study is itself a named list of
#'   endpoints. Each endpoint (a unit) is a list with a closed-form per-unit function `fn`
#'   (e.g. [normal_diff()], [binom_or()], [negbin_rr()], [surv_hr()]; not `*_sim()`),
#'   `effect`, `effect_sd` (`0` for a known effect), `direction`, and the family's parameters (plus
#'   optional `n2`, `alpha`, `null_value`, `crit_value`). Endpoint names are matched to
#'   `cor_estimate`; study names to `cor_study`. In `joint_sim()` there is no
#'   `effect_sd`. Each numeric model parameter (including `effect`) may be a
#'   `distributional` or `RBesT::mix*()` object encoding uncertainty. A \pkg{bayesmeta} fit may be
#'   supplied as `effect`; its posterior predictive distribution for a new study
#'   is used (`predict = TRUE`).
#'
#'   An endpoint may also set `invert = TRUE` so that the opposite side of its
#'   success threshold (the other half-line) counts as success. This gives the
#'   probability of a specific outcome pattern, e.g. "unit A succeeds but unit B
#'   fails". It requires `crit_value = null_value`.
#' @param cor_estimate Sampling correlation between the estimates of different
#'   endpoints in the same study, arising because they are computed from the same
#'   data. Either a scalar in \[-1, 1\] (applied to all distinct endpoint pairs) or a
#'   correlation matrix with `dimnames` matching the endpoint names. Correlation
#'   applies to the Wald scale, regardless of `direction` (see Details). It has no
#'   default: it must be given when a study has two or more endpoints, and is ignored
#'   otherwise. See Details for how to choose a value.
#' @param cor_effect Prior correlation between the true effects on different
#'   endpoints. Same format and scale as `cor_estimate`. It has no default: it must be
#'   given when two different endpoints both have an uncertain effect
#'   (`effect_sd > 0`, or a prior on `effect` in `joint_sim()`), and is
#'   ignored otherwise. See Details for how to choose a value.
#' @param cor_study Prior correlation between the true effects in different
#'   studies. Either a scalar in \[-1, 1\] or a correlation matrix with `dimnames`
#'   matching the study names. `1` is a fully shared effect (no between-study
#'   heterogeneity). `cor_study` must be given when
#'   two studies both have an uncertain effect, and is ignored otherwise. See
#'   Details for how to choose a value.
#' @param output What to return:
#'   - `"pos"` (default): the joint PoS.
#'   - `"units"`: the PoS of each unit, study and endpoint on its own (see Value).
#'   - `"draws"` (`joint_sim()` only): a wide data frame with one row per draw, one column
#'     per unit (the simulated estimate, named `study_endpoint`) and a logical
#'     `success` column.
#'   - `"draws_long"` (`joint_sim()` only): a tidy long data frame (see Details).
#'
#' @return
#'   - `output = "pos"`: the joint PoS as a scalar numeric in \[0, 1\].
#'   - `output = "units"`: a data frame with one row per unit and the columns
#'     `study`, `endpoint`, and three views of the PoS. Each is computed by `joint()` or `joint_sim()`
#'     on part of `studies`, so it helps identify the bottleneck:
#'     - `pos`: the PoS of the unit alone. For `invert = TRUE` units this is the
#'       probability of *not* succeeding.
#'     - `pos_study`: the joint PoS of all endpoints in the unit's study, using
#'       `cor_estimate` and `cor_effect`. Repeated for each unit in the study.
#'     - `pos_endpoint`: the joint PoS of the unit's endpoint in all studies that
#'       include it (ragged designs are handled), using `cor_study`. Repeated for each
#'       unit with the endpoint.
#'   - `output = "draws"` or `"draws_long"`: a data frame of simulated draws.
#'
#'   `joint_sim()` drops draws with impossible parameters in any unit (e.g. `prob1`
#'   outside (0, 1) for [binom_rd()]) with a warning, which is equivalent to
#'   truncating the prior. In the draws output, they have `success = NA`.
#' @seealso [normal_diff()], [binom_or()], [negbin_rr()], [surv_hr()]
#'
#' @examples
#' # 1) Multiple studies, one shared (normal) primary endpoint, fully shared effect
#' studies1 = list(
#'   study_a = list(primary = list(fn = pos::normal_diff, effect = 0.4, effect_sd = 0.1, resid_sd = 1,
#'                                 n1 = 200, direction = "greater")),
#'   study_b = list(primary = list(fn = pos::normal_diff, effect = 0.4, effect_sd = 0.1, resid_sd = 1,
#'                                 n1 = 150, direction = "greater")),
#'   study_c = list(primary = list(fn = pos::normal_diff, effect = 0.4, effect_sd = 0.1, resid_sd = 1,
#'                                 n1 = 300, direction = "greater"))
#' )
#' pos::joint(studies1, cor_study = 1)
#'
#' # 2) Single study, three correlated endpoints from different families.
#' #    Each endpoint can carry its own success criteria: here `cont` adds a
#' #    relevance criterion (`crit_value`), `count` uses a non-inferiority margin
#' #    (`null_value`), and `bin` uses both.
#' studies2 = list(
#'   study_a = list(
#'     cont  = list(fn = pos::normal_diff, effect = 0.3, effect_sd = 0.10, resid_sd = 1,
#'                  n1 = 300, direction = "greater", crit_value = 0.1),
#'     count = list(fn = pos::negbin_rr,
#'                  effect = log(0.8), effect_sd = 0.15, mean2 = 1.2, dispersion = 0.5,
#'                  n1 = 300, direction = "less", null_value = log(1.25)),
#'     bin   = list(fn = pos::binom_or, effect = log(1.5), effect_sd = 0.20, prob2 = 0.3,
#'                  n1 = 600, direction = "greater", null_value = log(1.1), crit_value = log(1.2))
#'   )
#' )
#' # Correlations are on the Wald scale. `count` improves downwards (log-RR < 0),
#' # so its correlations with the other two endpoints are negative.
#' signs2 = c(cont = 1, count = -1, bin = 1)
#' cor_estimate2 = 0.5 * outer(signs2, signs2); diag(cor_estimate2) = 1
#' cor_effect2 = 0.8 * outer(signs2, signs2); diag(cor_effect2) = 1  # 0.8: largely shared mechanism
#' pos::joint(studies2, cor_estimate = cor_estimate2, cor_effect = cor_effect2)
#'
#' # 3) Ragged: two studies sharing a primary endpoint, each with its own secondary.
#' #    Criteria vary per endpoint - the shared primary uses a different `crit_value`
#' #    in each study, `responder` sets only `null_value`, and `count` sets both.
#' set.seed(42)  # Reproducible results with 3 or more units (endpoints across studies)
#' studies3 = list(
#'   study_a = list(
#'     primary   = list(fn = pos::normal_diff, effect = 0.4, effect_sd = 0.10, resid_sd = 1,
#'                      n1 = 200, direction = "greater", crit_value = 0.2),
#'     responder = list(fn = pos::binom_or, effect = log(2.0), effect_sd = 0.20, prob2 = 0.2,
#'                      n1 = 400, direction = "greater", null_value = log(1.1))
#'   ),
#'   study_b = list(
#'     primary = list(fn = pos::normal_diff, effect = 0.4, effect_sd = 0.10, resid_sd = 1,
#'                    n1 = 150, direction = "greater", crit_value = 0.1),
#'     count   = list(fn = pos::negbin_rr,
#'                    effect = log(0.8), effect_sd = 0.15, mean2 = 1.0, dispersion = 0.4,
#'                    n1 = 150, direction = "less", null_value = log(1.25), crit_value = log(0.95))
#'   )
#' )
#' signs3 = c(primary = 1, responder = 1, count = -1)  # `count` improves downwards
#' cor_estimate3 = 0.3 * outer(signs3, signs3); diag(cor_estimate3) = 1
#' cor_effect3 = 0.8 * outer(signs3, signs3); diag(cor_effect3) = 1
#' pos::joint(studies3, cor_estimate = cor_estimate3, cor_effect = cor_effect3, cor_study = 0.8)
#'
#' # 4) Outcome pattern: probability that study A succeeds but replicate study B fails
#' trial = list(fn = pos::normal_diff, effect = 0.25, effect_sd = 0.1, resid_sd = 1,
#'              n1 = 250, direction = "greater")
#' pos::joint(list(study_a = list(primary = trial),
#'                 study_b = list(primary = c(trial, invert = TRUE))),
#'            cor_study = 1)
#'
#' # 5) PoS of each unit, study and endpoint in 3), to find the bottleneck
#' pos::joint(studies3, cor_estimate = cor_estimate3, cor_effect = cor_effect3, cor_study = 0.8,
#'            output = "units")
#' @export
joint = function(studies, cor_estimate = NULL, cor_effect = NULL, cor_study = NULL, output = c("pos", "units")) {
  output = match.arg(output)
  if (output == "units")
    return(.joint_units(studies, cor_estimate, cor_effect, cor_study, joint_function = joint))

  flat = .flatten_studies(studies)
  .check_units(flat, sim = FALSE)
  n_units = length(flat$units)

  # Each unit restricts one side of the integration region.
  effect = effect_sd = se = numeric(n_units)
  lower = rep(-Inf, n_units)
  upper = rep(Inf, n_units)
  for (i in seq_len(n_units)) {
    unit = flat$units[[i]]
    effect_sd[i] = unit$effect_sd
    args = unit[setdiff(names(unit), c("fn", "invert"))]

    wald = .wald_summary(unit$fn, args, where = flat$label[i])
    if (!is.null(unit$invert)) .check_invert(unit$invert, wald$crit_value, wald$null_value)
    effect[i] = wald$effect
    se[i] = wald$se
    if (!is.finite(se[i]))
      stop("Undefined SE in ", flat$label[i], ". Check the parameters.", call. = FALSE)
    lower_tail = xor(wald$direction == "less", isTRUE(unit$invert))  # `invert` flips the success half-line
    if (lower_tail) upper[i] = wald$threshold else lower[i] = wald$threshold
  }

  # The predictive covariance is the sum of the prior and sampling covariances.
  R = .cor_matrices(flat$study_id, flat$endpoint_id, effect_sd > 0, cor_estimate, cor_effect, cor_study)
  cov_pred = (effect_sd %o% effect_sd) * R$prior + (se %o% se) * R$sampling

  # PoS as the multivariate normal orthant probability
  as.numeric(mvtnorm::pmvnorm(lower = lower, upper = upper, mean = effect, sigma = cov_pred))
}


#' @describeIn joint Monte Carlo joint PoS; endpoint parameters may be \pkg{distributional}
#'   or `RBesT::mix*()` objects, and `effect` a \pkg{bayesmeta} fit (no `effect_sd`). See [normal_diff_sim()] for the simulation approach.
#'
#' @details
#' Each draw simulates all units: true effects are drawn from their
#' priors and correlated across endpoints/studies with a **Gaussian copula** (a
#' latent normal with the prior correlation `cor_effect * cor_study`, mapped
#' through each unit's marginal `effect` prior); other parameters are drawn
#' independently per unit. Each unit's Wald `se` and success threshold
#' are recomputed per draw, a correlated sampling error is added (within-study
#' correlation `cor_estimate`, independent across studies), and the
#' joint success indicator (all criteria met) is averaged.
#'
#' Recomputing `se` and the success threshold per draw removes the plug-in (Jensen) bias of
#' [joint()], matching the family `*_sim()` functions. With Gaussian priors
#' (`dist_normal(effect, effect_sd)`) it reproduces [joint()] up to Monte
#' Carlo error when the SE does not depend on the effect ([normal_diff()],
#' [surv_hr()]). For the other families the two differ by the plug-in bias,
#' which can reach a few percentage points, as in the family functions.
#' The correlations act on the latent Gaussian scale, so for strongly
#' non-Gaussian priors they approximate the marginal correlation.
#'
#' With `output = "draws_long"` the draws are returned in tidy long form: one row
#' per draw \eqn{\times} unit \eqn{\times} quantity, with columns `draw`,
#' `study`, `endpoint`, `variable`, `value`, `met` (did this unit succeed?)
#' and `success` (did all units succeed?). The `variable`
#' column holds each endpoint's drawn `effect`, any other parameter that varies
#' across draws (i.e. given a `distributional` prior), and the per-draw `se`,
#' `crit_alpha`, `threshold` and `estimate`. This supports common diagnostics: finding which
#' inputs drive the joint PoS (relate `value` to `success` for a chosen
#' `variable`), per-endpoint marginal PoS (`mean(met)` by endpoint), spotting the
#' endpoint that fails most often, faceted plots of the simulated estimates, and pivoting back
#' to wide form. Constant inputs (e.g. a fixed `n1`) are omitted to keep the
#' table focused on what varies.
#'
#' @param ndraws Number of Monte Carlo draws. With `output = "units"`, each part is
#'   simulated with `ndraws` draws.
#' @examples
#' library(distributional)
#' set.seed(42)
#'
#' # Two correlated endpoints in one study, with distributional priors
#' studies = list(study_a = list(
#'   cont = list(fn = pos::normal_diff, effect = dist_normal(0.4, 0.1), resid_sd = 1,
#'               n1 = 300, direction = "greater"),
#'   bin  = list(fn = pos::binom_or,    effect = dist_normal(log(1.6), 0.2), prob2 = dist_beta(3, 7),
#'               n1 = 300, direction = "greater")
#' ))
#' cor_e = matrix(c(1, 0.4, 0.4, 1), 2, 2, dimnames = list(c("cont", "bin"), c("cont", "bin")))
#' pos::joint_sim(studies, cor_estimate = cor_e, cor_effect = 0.8, ndraws = 1e5)
#'
#' # With Gaussian priors it agrees with the closed-form joint()
#' studies_g = list(study_a = list(
#'   cont = list(fn = pos::normal_diff, effect = dist_normal(0.4, 0.1), resid_sd = 1,
#'               n1 = 300, direction = "greater"),
#'   bin  = list(fn = pos::binom_or,    effect = dist_normal(log(1.6), 0.2), prob2 = 0.3,
#'               n1 = 300, direction = "greater")
#' ))
#' pos::joint_sim(studies_g, cor_estimate = cor_e, cor_effect = 0.8, ndraws = 1e5)
#' pos::joint(list(study_a = list(
#'   cont = list(fn = pos::normal_diff, effect = 0.4, effect_sd = 0.1, resid_sd = 1,
#'               n1 = 300, direction = "greater"),
#'   bin  = list(fn = pos::binom_or,    effect = log(1.6), effect_sd = 0.2, prob2 = 0.3,
#'               n1 = 300, direction = "greater")
#' )), cor_estimate = cor_e, cor_effect = 0.8)
#'
#' # Long-format draws for diagnostics: which inputs drive the joint PoS?
#' d = pos::joint_sim(studies, cor_estimate = cor_e, cor_effect = 0.8, ndraws = 1e4,
#'                   output = "draws_long")
#' head(d)
#'
#' # Mean drawn effect by joint outcome, per endpoint (a simple driver check):
#' eff = d[d$variable == "effect", ]
#' aggregate(value ~ study + endpoint + success, data = eff, FUN = mean)
#'
#' # Marginal PoS per endpoint (average of `met`, the per-endpoint success):
#' aggregate(met ~ study + endpoint, data = eff, FUN = mean)
#'
#' # PoS per unit, per study and per endpoint
#' pos::joint_sim(studies, cor_estimate = cor_e, cor_effect = 0.8, ndraws = 1e4, output = "units")
#' @export
joint_sim = function(studies, cor_estimate = NULL, cor_effect = NULL, cor_study = NULL,
                     ndraws = 1e5, output = c("pos", "draws", "draws_long", "units")) {
  output = match.arg(output)
  if (output == "units")
    return(.joint_units(studies, cor_estimate, cor_effect, cor_study,
                        joint_function = function(...) joint_sim(..., ndraws = ndraws)))
  flat = .flatten_studies(studies)
  .check_units(flat, sim = TRUE)
  n_units = length(flat$units)

  # Rows are units and columns are draws. Map correlated standard normals
  # through each effect prior using the Gaussian copula.
  uncertain_effect = vapply(flat$units, function(unit) .is_prior(unit$effect), logical(1))
  R = .cor_matrices(flat$study_id, flat$endpoint_id, uncertain_effect, cor_estimate, cor_effect, cor_study)
  z_prior = .draw_mvn(R$prior, ndraws)

  effect = se = threshold = matrix(0, n_units, ndraws)
  lower_tail = logical(n_units)
  impossible = character(n_units)
  if (output == "draws_long") inputs = vector("list", n_units)

  for (i in seq_len(n_units)) {
    unit = flat$units[[i]]
    pars = unit[setdiff(names(unit), c("fn", "invert", "direction", "effect"))]
    args = lapply(pars, .draw_param, ndraws = ndraws)
    args$effect = .quantile_param(unit$effect, pnorm(z_prior[i, ]))
    args$direction = unit$direction  # scalar, not drawn

    wald = .wald_summary(unit$fn, args, where = flat$label[i])
    if (!is.null(unit$invert)) .check_invert(unit$invert, wald$crit_value, wald$null_value)
    effect[i, ] = wald$effect
    se[i, ] = wald$se
    threshold[i, ] = wald$threshold
    lower_tail[i] = xor(wald$direction == "less", isTRUE(unit$invert))  # `invert` flips the success half-line
    impossible[i] = paste0(wald$impossible, " in ", flat$study_id[i], "/", flat$endpoint_id[i])

    if (output == "draws_long") {
      # Keep the effect even if fixed, plus any other inputs that vary across draws.
      varies = vapply(args, function(x) length(unique(x)) > 1L, logical(1))
      inputs[[i]] = args[varies | names(args) == "effect"]
      inputs[[i]]$crit_alpha = wald$crit_alpha
    }
  }

  # Scale each unit's correlated sampling error by its SE in that draw.
  estimate = effect + se * .draw_mvn(R$sampling, ndraws)

  # A non-finite SE makes the unit's estimate, met and joint success undefined.
  invalid = !is.finite(se)
  .warn_dropped(colSums(invalid) > 0, paste(impossible[rowSums(invalid) > 0], collapse = " or "))
  estimate[invalid] = NaN

  # Each column uses the same vector of per-unit success directions.
  met = (lower_tail & estimate < threshold) | (!lower_tail & estimate > threshold)
  success = colSums(met) == n_units

  # Return requested output
  if (output == "draws") {
    draws = as.data.frame(t(estimate))
    names(draws) = paste(flat$study_id, flat$endpoint_id, sep = "_")
    draws$success = success
    return(draws)
  } else if (output == "draws_long") {
    return(.joint_long(flat, inputs, se, threshold, estimate, met, success))
  }
  mean(success, na.rm = TRUE)
}


# --- helpers ----------------------------------------------------------------

# `output = "units"` for joint() and joint_sim(): the PoS per unit, per study and per endpoint.
# `joint_function` is joint() or joint_sim() (with `ndraws` already set).
.joint_units = function(studies, cor_estimate, cor_effect, cor_study, joint_function) {
  flat = .flatten_studies(studies)

  # Per-study joint PoS (across endpoints within each study)
  study_pos = vapply(
    names(studies),
    function(s) joint_function(studies[s], cor_estimate = cor_estimate, cor_effect = cor_effect), numeric(1)
  )

  # Per-endpoint joint PoS (across studies that contain that endpoint). A single
  # endpoint, so cor_effect plays no role.
  endpoint_pos = vapply(unique(flat$endpoint_id), function(e) {
    sub = Filter(Negate(is.null), lapply(studies, `[[`, e))
    joint_function(lapply(sub, function(u) setNames(list(u), e)), cor_study = cor_study)
  }, numeric(1))

  # Marginal PoS per unit: single-unit joint() equals the per-unit function
  # (including invert), so joint_function is used uniformly throughout.
  unit_pos = vapply(seq_along(flat$units), function(i) {
    joint_function(list(.s = setNames(flat$units[i], flat$endpoint_id[i])))
  }, numeric(1))

  data.frame(study = flat$study_id, endpoint = flat$endpoint_id, pos = unit_pos,
             pos_study = unname(study_pos[flat$study_id]), pos_endpoint = unname(endpoint_pos[flat$endpoint_id]))
}

# One row per draw, unit and variable. Repeat the unit and joint outcomes for each variable.
.joint_long = function(flat, inputs, se, threshold, estimate, met, success) {
  ndraws = ncol(estimate)
  block = function(i) {
    vars = c(inputs[[i]], list(se = se[i, ], threshold = threshold[i, ], estimate = estimate[i, ]))
    vars = vars[.draws_order(names(vars), flat$units[[i]]$fn)]
    n_vars = length(vars)
    data.frame(
      draw = rep(seq_len(ndraws), times = n_vars),
      study = flat$study_id[i], endpoint = flat$endpoint_id[i],
      variable = rep(names(vars), each = ndraws), value = unlist(vars, use.names = FALSE),
      met = rep(met[i, ], times = n_vars), success = rep(success, times = n_vars)
    )
  }
  do.call(rbind, lapply(seq_along(inputs), block))
}

# Flatten nested studies into a list of units (one per study x endpoint), labeled
# by the parallel vectors `study_id` and `endpoint_id`.
.flatten_studies = function(studies) {
  if (anyDuplicated(names(studies)))
    stop("Study names must be unique.", call. = FALSE)
  for (study in studies) {
    if (anyDuplicated(names(study)))
      stop("Endpoint names must be unique within each study.", call. = FALSE)
  }
  units = unlist(unname(studies), recursive = FALSE)
  if (!length(units)) stop("`studies` must contain at least one endpoint.", call. = FALSE)
  study_id = rep(names(studies), lengths(studies))
  endpoint_id = names(units)
  ids = c(study_id, endpoint_id)
  if (length(ids) != 2 * length(units) || !all(nzchar(ids)))
    stop("`studies` must be a named list of studies, each a named list of endpoints.", call. = FALSE)

  list(units = unname(units), study_id = study_id, endpoint_id = endpoint_id,
       label = paste(study_id, endpoint_id, sep = "$"))
}

# RBesT mixtures are atomic matrices.
.is_prior = function(x) !is.atomic(x) || inherits(x, "mix")

# Validate the flattened units so nothing is silently truncated, recycled or dropped.
# joint(): every parameter is a single number (or string). joint_sim(): a single
# value or a prior object, and no `effect_sd` (uncertainty lives in the prior).
.check_units = function(flat, sim) {
  for (i in seq_along(flat$units)) {
    unit = flat$units[[i]]
    label = flat$label[i]
    if (!is.function(unit$fn)) stop("`fn` is missing in ", label, ".", call. = FALSE)
    if (is.null(unit$direction))
      stop("`direction` is missing in ", label, '. Use "greater" if higher estimates are better, ',
           '"less" if lower estimates are better.', call. = FALSE)
    if (!sim && is.null(unit$effect_sd))
      stop("`effect_sd` is missing in ", label, ". Use `effect_sd = 0` for a known effect.", call. = FALSE)
    if (sim && !is.null(unit$effect_sd))
      stop("`effect_sd` is not supported in joint_sim() (found in ", label,
           "). Encode uncertainty as e.g. `effect = distributional::dist_normal(effect, effect_sd)`.", call. = FALSE)
    pars = unit[names(unit) != "fn"]
    for (name in names(pars)) {
      x = pars[[name]]
      prior = .is_prior(x)
      if (!prior && length(x) == 1) next
      fixed = name %in% c("direction", "invert")  # never drawn
      if (sim && !fixed && prior) next
      hint = if (fixed) "" else if (sim) " or a prior (e.g. distributional::dist_*())"
             else if (prior) "; use joint_sim() for priors" else ""
      stop("`", name, "` in ", label, " must be a single value", hint, ".", call. = FALSE)
    }
  }
}

# Unit x unit correlation matrices from the three user-facing correlations:
# - prior: correlation of true effects, cor_effect (across endpoints) x cor_study (across studies)
# - sampling: correlation of estimates, cor_estimate within studies and 0 across studies
# `uncertain_effect` flags units whose true effect is uncertain: `effect_sd > 0` in joint(), a prior
# on `effect` in joint_sim().
# None of the correlations has a default. Each is required when it affects the result:
# - cor_estimate: two different endpoints in the same study.
# - cor_effect and cor_study: two uncertain effects on different endpoints (studies) that the other
#   prior correlation (if given) does not make independent.
.cor_matrices = function(study_id, endpoint_id, uncertain_effect, cor_estimate, cor_effect, cor_study) {
  same_study = outer(study_id, study_id, "==")
  different_endpoint = outer(endpoint_id, endpoint_id, "!=")
  both_uncertain = outer(uncertain_effect, uncertain_effect, "&")
  linked = function(R_other) if (is.null(R_other)) TRUE else R_other != 0

  # Like .cor_lookup(), but `cor` may be NULL (not given) if no unit pair is `required` (a logical
  # unit x unit matrix), i.e., if it does not affect the result. `when` describes the requirement.
  cor_required = function(cor, ids, required, name, when) {
    if (is.null(cor)) {
      if (any(required)) stop("`", name, "` must be given when ", when, ". See ?joint.", call. = FALSE)
      cor = 0  # No pair is affected; any value gives the same result.
    }
    .cor_lookup(cor, ids, name)
  }

  R_estimate = cor_required(cor_estimate, endpoint_id, different_endpoint & same_study,
                            "cor_estimate", "a study has two or more endpoints")
  R_study = if (!is.null(cor_study)) .cor_lookup(cor_study, study_id, "cor_study")
  R_effect = cor_required(cor_effect, endpoint_id, different_endpoint & both_uncertain & linked(R_study),
                          "cor_effect", "different endpoints have uncertain effects")
  if (is.null(R_study)) {
  R_study = cor_required(cor_study, study_id, !same_study & both_uncertain & linked(R_effect),
                         "cor_study", "different studies have uncertain effects")
  }
  list(prior = R_effect * R_study, sampling = R_estimate * same_study)
}

# Build a correlation matrix over units from a scalar or a named matrix.
# Same-id pairs (and the diagonal) get correlation 1. `name` is used in error messages.
.cor_lookup = function(cor, ids, name) {
  if (is.matrix(cor)) {
    if (is.null(dimnames(cor))) stop("`", name, "` must have dimnames matching the labels.", call. = FALSE)
    M = cor[ids, ids, drop = FALSE]
    if (!is.numeric(M) || !all(is.finite(M)) || !isSymmetric(M) || any(abs(diag(M) - 1) > 1e-8))
      stop("`", name, "` must be a finite symmetric correlation matrix with ones on the diagonal.", call. = FALSE)
  } else {
    if (!is.numeric(cor) || length(cor) != 1)
      stop("A correlation must be a single number or a correlation matrix with dimnames.", call. = FALSE)
    M = matrix(cor, length(ids), length(ids))
    M[outer(ids, ids, "==")] = 1
  }
  if (min(eigen(M, symmetric = TRUE, only.values = TRUE)$values) < -1e-8)
    stop("`", name, "` is not a valid correlation matrix (not positive semi-definite). ",
         "Check its values and signs.", call. = FALSE)
  M
}

# Draw correlated standard normals, one column per draw. The eigenvalue
# factorization also works for singular correlations, e.g. fully shared effects.
.draw_mvn = function(cor, ndraws) {
  eig = eigen(cor, symmetric = TRUE)
  positive = eig$values > 1e-10
  rank = sum(positive)
  L = eig$vectors[, positive, drop = FALSE] %*% diag(sqrt(eig$values[positive]), rank)
  L %*% matrix(rnorm(rank * ndraws), rank, ndraws)
}
