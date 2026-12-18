.check_param = function(x, name) {
  # RBesT mixtures are atomic matrices, so they are exempt from the length check
  if (!inherits(x, c("mix", "bayesmeta")) && length(x) != 1) {
    stop("`", name, "` must be a single value or a single distribution, not length ", length(x), ".",
         call. = FALSE)
  }

  if (inherits(x, "distribution") && inherits(unclass(x)[[1]], "dist_sample") &&
      NCOL(unclass(x)[[1]]$x) > 1)
    stop("`", name, "` must be a univariate sample.", call. = FALSE)
}

# Draw ndraws values from supported distributions, or repeat a scalar ndraws times.
.draw_param = function(x, ndraws, name = deparse(substitute(x))) {
  .check_param(x, name)

  # This is ~500x faster than distributional's generate()
  if (inherits(x, "distribution") && inherits(unclass(x)[[1]], "dist_truncated")) {
    quantile(x, stats::runif(ndraws))[[1]]
  }
  else if (inherits(x, "distribution")) distributional::generate(x, ndraws)[[1]]
  else if (inherits(x, "mix")) RBesT::rmix(x, ndraws)
  else if (inherits(x, "bayesmeta")) {
    # We could use x[["rposterior"]](ndraws, predict = TRUE)[, "theta"], but it is too slow.
    support = x[["support"]]
    component = sample.int(nrow(support), ndraws, replace = TRUE, prob = support[, "weight"])
    rnorm(ndraws, support[component, "mean"], support[component, "sd.pred"])
  }
  else if (is.atomic(x)) rep(x, ndraws)
  else stop("`", name, "` must be a scalar, distributional::dist_*(), RBesT::mix*(), or bayesmeta fit.",
            call. = FALSE)
}

# Quantile transform for the Gaussian copula: map uniforms `u` through a
# parameter's marginal prior (a distributional object), or recycle a scalar.
.quantile_param = function(x, u) {
  .check_param(x, "effect")
  if (inherits(x, "distribution") && inherits(unclass(x)[[1]], "dist_sample")) {
    quantile(unclass(x)[[1]]$x, u, type = 1, names = FALSE)  # dist_sample() empirical CDF; no interpolation.
  }
  else if (inherits(x, "distribution")) quantile(x, u)[[1]]  # {distributional} dists
  else if (inherits(x, "mix")) RBesT::qmix(x, u)
  else if (inherits(x, "bayesmeta")) {
    # qposterior() is slow, so interpolate it on a grid that is uniform on the normal scale
    # 256 was found to add ~100x less inaccuracy than Monte Carlo error.
    z = seq(-5, 5, length.out = 256)
    approx(z, x[["qposterior"]](theta.p = pnorm(z), predict = TRUE), xout = qnorm(u), rule = 2)$y
  }
  else if (is.atomic(x)) rep(x, length(u))
  else stop("x must be a scalar, distributional::dist_*(), RBesT::mix*(), or bayesmeta fit")
}

# Resolve group-2 size during the *_n() root search. `n` is the current group-1
# candidate. `n2` may be NULL (equal allocation), a function of n1 (e.g.
# \(n1) n1/2 to hold a 2:1 ratio), or a constant (e.g. Inf for a one-sample test).
.resolve_n2 = function(n2, n) {
  if (is.null(n2)) n else if (is.function(n2)) n2(n) else n2
}

# Find the first sample size that reaches the target PoS.
.solve_n = function(pos_n, pos, interval) {
  pos_lower = pos_n(interval[1])
  if (is.na(pos_lower)) stop("PoS is undefined for these inputs (e.g. prob1 outside (0, 1)).", call. = FALSE)
  if (pos_lower >= pos) return(interval[1])

  # PoS can peak and then fall below the target when the relevance criterion binds.
  # In that case, bracket the first solution between the lower bound and the peak.
  if (pos_n(interval[2]) < pos) {
  peak = optimize(function(log_n) pos_n(exp(log_n)), log(interval), maximum = TRUE)
  if (peak$objective < pos)
    stop(sprintf("`pos` exceeds the maximum achievable PoS (%.3f).", peak$objective), call. = FALSE)
    interval[2] = exp(peak$maximum)
  }
  uniroot(function(n) pos_n(n) - pos, interval)$root
}

.check_invert = function(invert, crit_value, null_value) {
  if (!isTRUE(invert) && !isFALSE(invert))
    stop("`invert` must be TRUE or FALSE.", call. = FALSE)
  if (invert && !isTRUE(all(crit_value == null_value)))
    stop("`invert = TRUE` requires `crit_value = null_value`.", call. = FALSE)
}

# Validate the arguments of a .<family>_<measure>() helper, called first thing as
# .check_args(as.list(environment())). Works on scalars, vectors and per-draw columns alike.
# `direction` has no default: whether higher or lower estimates are better depends on the endpoint.
.direction_must = '"greater" (higher estimates are better) or "less" (lower estimates are better)'

# Signals a `pos_invalid_arg` error so that .wald_summary() can say where it happened.
.check_args = function(args) {
  # Valid values: `ok` tests the values (vectorized), `must` describes them.
  # Arguments without a rule (e.g. effect, null_value, crit_value) are not checked.
  rules = list(
    effect_sd  = list(ok = function(x) x >= 0,           must = ">= 0"),
    resid_sd   = list(ok = function(x) x > 0,            must = "> 0"),
    prob2      = list(ok = function(x) x >= 0 & x <= 1,  must = "in [0, 1]"),
    mean2      = list(ok = function(x) x > 0,            must = "> 0"),
    dispersion = list(ok = function(x) x >= 0,           must = ">= 0"),
    n1         = list(ok = function(x) x > 0,            must = "> 0"),
    n2         = list(ok = function(x) x > 0,            must = "> 0"),
    events1    = list(ok = function(x) x > 0,            must = "> 0"),
    events2    = list(ok = function(x) x > 0,            must = "> 0"),
    alpha      = list(ok = function(x) x > 0 & x <= 1,   must = "in (0, 1]"),
    direction  = list(ok = function(x) length(x) == 1 && x %in% c("greater", "less"),
                      must = .direction_must)
  )

  for (arg_name in intersect(names(args), names(rules))) {
    rule = rules[[arg_name]]
    if (!isTRUE(all(rule$ok(args[[arg_name]])))) {
      stop(errorCondition(sprintf("`%s` must be %s.", arg_name, rule$must),
                          arg = arg_name, must = rule$must, class = "pos_invalid_arg", call = NULL))
    }
  }
}

# Joint and simulation calls supply a family function and a named list of inputs.
# Include the unit or draw context in validation errors.
.wald_summary = function(fn, args, where) {
  helper = if (identical(fn, normal_diff)) .normal_diff
    else if (identical(fn, binom_or))   .binom_or
    else if (identical(fn, binom_rr))   .binom_rr
    else if (identical(fn, binom_rd))   .binom_rd
    else if (identical(fn, negbin_rr))  .negbin_rr
    else if (identical(fn, negbin_rd))  .negbin_rd
    else if (identical(fn, surv_hr))    .surv_hr
    else if (identical(fn, poisson_rr)) function(...) .negbin_rr(..., dispersion = 0)
    else if (identical(fn, poisson_rd)) function(...) .negbin_rd(..., dispersion = 0)
    else stop("Unsupported `fn`.", call. = FALSE)

  wald = tryCatch(do.call(helper, args), pos_invalid_arg = function(e) {
    stop(sprintf("`%s` must be %s (in %s).", e$arg, e$must, where), call. = FALSE)
  })
  if (is.null(wald$impossible)) wald$impossible = "impossible parameter values"
  wald
}

# Shared finish for the exported closed-form functions. `wald` is the list returned by
# their .<family>_<measure>() math helper. Applies `invert`, optionally plots, and returns PoS.
.pos_closed_engine = function(wald, plot = FALSE, invert = FALSE) {
  .check_invert(invert, wald$crit_value, wald$null_value)
  if (invert) wald$pos = 1 - wald$pos
  if (!identical(plot, FALSE)) .plot_pos_closed(wald, invert, plot)
  wald$pos
}

# Shared Monte Carlo engine for the exported *_sim() functions. `draws` holds the
# already-drawn parameter columns, named to match the closed-form `fn` arguments.
# The engine adds per-draw se/crit_alpha/threshold/power/estimate/success, optionally plots, and
# returns either the mean PoS or the full draws data frame. The PoS math is the
# closed-form .<family>_<measure>() helper (via .wald_summary()) with effect_sd = 0,
# so this engine carries no model-specific code.
.pos_sim_engine = function(draws, fn, direction, output = c("pos", "draws"), plot = FALSE, invert = FALSE) {
  output = match.arg(output)
  .check_invert(invert, draws$crit_value, draws$null_value)
  .check_args(list(direction = direction))  # A fixed argument, so omit the "some draws" error context.

  wald = .wald_summary(fn, c(as.list(draws), list(direction = direction)), where = "some draws")
  draws$power = if (invert) 1 - wald$pos else wald$pos
  draws$se = wald$se
  draws$crit_alpha = wald$crit_alpha
  draws$threshold = wald$threshold

  # One simulated observed effect estimate per draw, from the normal sampling distribution,
  # and whether it is on the success side of the success threshold (`invert` flips the side)
  draws$estimate = draws$effect + draws$se * rnorm(nrow(draws))
  draws$power[!is.finite(draws$se)] = NaN
  valid = !is.na(draws$power)
  draws$estimate[!valid] = NaN
  lower_tail = xor(direction == "less", invert)
  draws$success = if (lower_tail) draws$estimate < draws$threshold else draws$estimate > draws$threshold

  # Drop draws with impossible parameters (power = NaN), i.e., truncate the prior
  .warn_dropped(!valid, wald$impossible)
  pos = mean(draws$power[valid])

  if (!identical(plot, FALSE)) .plot_pos_draws(draws[valid, ], wald, pos, invert, plot)
  if (output == "pos") pos else draws[.draws_order(names(draws), fn)]
}

# Keep inputs in argument order, followed by the derived columns present in this output.
.draws_order = function(cols, fn) {
  derived = c("se", "crit_alpha", "crit_value", "threshold", "power", "estimate", "success")
  inputs = intersect(names(formals(fn)), cols)
  c(setdiff(union(inputs, cols), derived), intersect(derived, cols))
}

# Warn about Monte Carlo draws dropped because they imply impossible parameters
# (e.g. prob1 outside (0, 1)). `impossible` describes the violated constraint(s).
.warn_dropped = function(dropped, impossible) {
  if (!any(dropped)) return(invisible())
  if (all(dropped)) stop("All draws had ", impossible, ". Adjust the priors.", call. = FALSE)
  warning(sprintf("%s%% of draws had %s and were dropped (equivalent to truncating the prior).",
                  signif(100 * mean(dropped), 2), impossible), call. = FALSE)
}
