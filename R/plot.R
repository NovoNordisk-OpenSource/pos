# Plot the closed-form Gaussian predictive density for a closed-form family function.
# `wald` is the list returned by a .<family>_<measure>() internal helper.
.plot_pos_closed = function(wald, invert, plot) {
  if (length(wald$pos) > 1) stop("`plot` requires scalar inputs.", call. = FALSE)
  dens = .predictive_density(wald$effect, wald$sd_pred, wald$back_transform)
  draws = as.data.frame(wald[c("threshold", "null_value", "crit_alpha", "crit_value")])
  .plot_pos(draws, dens, wald$pos, wald, invert, plot)
}

# Plot the Rao-Blackwellized predictive density for a *_sim() function. `draws` are the
# valid draws from .pos_sim_engine(), and `wald` is the per-draw .<family>_<measure>() list.
.plot_pos_draws = function(draws, wald, pos, invert, plot) {
  dens = .predictive_density_mix(draws$effect, draws$se, wald$back_transform)
  .plot_pos(draws, dens, pos, wald, invert, plot)
}

# `plot` options passed on to graphics::plot(); the rest are pos annotations
.plot_graphics_args = c("main", "xlab", "ylab", "xlim", "ylim", "yaxt")

# Validate the `plot` argument and merge it with defaults; `lines`/`regions` become named key -> label vectors.
.plot_options = function(plot, xlab, xlim) {
  if (isTRUE(plot)) plot = list()
  if (!is.list(plot) || (length(plot) && is.null(names(plot))))
    stop("`plot` must be TRUE, FALSE, or a named list.", call. = FALSE)
  unknown = setdiff(names(plot), c(.plot_graphics_args, "lines", "regions"))
  if (length(unknown))
    stop("Unknown `plot` option: ", paste(unknown, collapse = ", "), ".", call. = FALSE)

  # modifyList() drops NULL entries, so `lines = NULL` / `regions = NULL` end up NULL (= show none)
  default_options = list(
    main = "Prior predictive distribution", xlab = xlab, ylab = "", xlim = xlim,
    ylim = NULL, yaxt = "n", lines = c("null_value", "crit_alpha", "crit_value"),
    regions = c("success", "failure")
  )
  plot_options = utils::modifyList(default_options, plot)

  # Unnamed entries use the same string for the key and its label.
  for (opt in c("lines", "regions")) {
    labels = plot_options[[opt]]
    keys = names(labels)
    if (is.null(keys)) keys = labels
    keys[keys == ""] = labels[keys == ""]
    plot_options[[opt]] = setNames(labels, keys)
  }
  plot_options
}

# Plot the predictive distribution with Probability of Success (PoS) shading.
# Plotting backend shared by the closed-form functions (via .plot_pos_closed()) and the
# *_sim() functions (via .plot_pos_draws()). The display-scale density comes from either
# a single Wald distribution or a mixture over draws. Only the mixture can have a varying
# success threshold.
.plot_pos = function(draws, dens, pos, wald, invert, plot) {
  # Success is below the success threshold for direction = "less", unless inverted
  lower_tail = xor(wald$direction == "less", invert)
  back_transform = wald$back_transform
  xlab = .plot_xlab(wald$estimate_name, wald$n2, draws$null_value, back_transform)

  # A fixed success threshold splits success from failure at one x. When it varies across draws (simulation),
  # each draw has its own split, so the success density `ys` overlaps the failure density.
  vary = !is.null(dens$split) && length(unique(draws$threshold)) > 1
  ys = if (vary) dens$split(draws$threshold, lower_tail)
  # `x_threshold` is the success threshold when fixed; when varying, it only places the region labels (success area = `pos`)
  x_threshold = if (!vary) back_transform(draws$threshold[1])
                else .dens_quantile(dens, if (lower_tail) pos else 1 - pos)
  xlim = .dens_quantile(dens, c(0.001, 0.999))
  plot = .plot_options(plot, xlab, xlim)
  xlim = plot$xlim
  x_split = min(max(x_threshold, xlim[1]), xlim[2])

  graphics_args = plot[intersect(.plot_graphics_args, names(plot))]
  do.call(graphics::plot, c(list(x = dens$x, y = dens$y, type = "l", lwd = 2, xaxt = "n"), graphics_args))
  graphics::axis(1, at = pretty(xlim, n = 7))

  col_success = grDevices::adjustcolor("green3", alpha.f = 0.35)
  col_failure = grDevices::adjustcolor("tomato", alpha.f = 0.35)
  if (vary) {
    # Stack the success density below the failure density.
    y_success = dens$split(draws$threshold, lower_tail)
    x = c(dens$x, rev(dens$x))
    graphics::polygon(x, c(y_success, numeric(length(y_success))), col = col_success, border = NA)
    graphics::polygon(x, c(dens$y, rev(y_success)), col = col_failure, border = NA)
  } else {
    # Split the density at the fixed success threshold, clamped to the plot.
    y_split = approx(dens$x, dens$y, xout = x_split)$y
    left = dens$x <= x_split
    right = dens$x >= x_split
    shade = function(x, y, col) {
      graphics::polygon(c(x[1], x, x[length(x)]), c(0, y, 0), col = col, border = NA)
    }
    shade(c(dens$x[left], x_split), c(dens$y[left], y_split), if (lower_tail) col_success else col_failure)
    shade(c(x_split, dens$x[right]), c(y_split, dens$y[right]), if (lower_tail) col_failure else col_success)
  }

  # Per-draw reference lines: null_value and the two criteria
  refs = draws[c("null_value", "crit_alpha", "crit_value")]
  x_null = back_transform(median(refs$null_value))
  show_relevant = !all(draws$crit_value == draws$null_value)
  x_relevant = if (show_relevant) back_transform(median(refs$crit_value)) else NA
  x_alpha = back_transform(median(refs$crit_alpha))

  col_threshold = "black"
  tol = 0.01 * diff(xlim)

  # Reference lines requested in plot$lines; crit_alpha is skipped when it coincides with null_value
  shown = c(null_value = x_null, crit_alpha = if (abs(x_alpha - x_null) >= tol) x_alpha else NA, crit_value = x_relevant)
  shown = shown[names(shown) %in% names(plot$lines) & !is.na(shown)]
  colors = c(null_value = "grey40", crit_alpha = "steelblue", crit_value = "grey60")
  # null_value is only a reference (dotted); the criteria and the success threshold are fine-dashed
  lty_dash = "44"
  ltys = c(null_value = "13", crit_alpha = lty_dash, crit_value = lty_dash)

  # Keep a curve inside the shaded area: not along the x-axis (0) or the outline (density).
  # One extra point each side keeps vertical jumps (e.g. at a fixed crit_value).
  y_tol = 1e-3 * max(dens$y)
  inside = function(y) {
    m = y > y_tol & y < dens$y - y_tol
    ifelse(m | c(m[-1], FALSE) | c(FALSE, m[-length(m)]), y, NA)
  }

  # A reference line that varies across draws is drawn as its own split curve (the success boundary
  # it alone would give), labeled where it splits the density in half. Fixed reference lines are
  # vertical lines below.
  curved = character(0)
  if (!is.null(dens$split)) {
    for (key in names(shown)) {
      if (length(unique(refs[[key]])) == 1) next
      y_t = dens$split(refs[[key]], lower_tail)
      graphics::lines(dens$x, inside(y_t), lty = ltys[[key]], lwd = 1.5, col = colors[[key]])
      frac = y_t / pmax(dens$y, 1e-300)
      half = dens$y > y_tol & (if (lower_tail) frac >= 0.5 else frac <= 0.5)
      if (any(half)) shown[[key]] = max(dens$x[half])
      curved = c(curved, key)
    }
  }

  # A fixed success threshold is drawn black. When it varies, the edge of the
  # success shading is the success boundary. The outline goes on top of the curves.
  if (!vary) graphics::abline(v = x_threshold, lty = lty_dash, col = col_threshold)
  graphics::lines(dens$x, dens$y, lwd = 2)

  # Add vertical lines and text labels near top; the reference lines are drawn lighter, skipping
  # any that sits on a fixed success threshold.
  y_top = max(dens$y)
  dir = if (lower_tail) " < " else " > "
  label_gap = graphics::grconvertX(2, "device", "user") - graphics::grconvertX(0, "device", "user")

  for (key in names(shown)) {
    x = shown[[key]]
    on_threshold = !vary && abs(x - x_threshold) < tol
    if (!on_threshold && !key %in% curved) graphics::abline(v = x, lty = ltys[[key]], col = colors[[key]])
    label = paste0(plot$lines[[key]], dir, sprintf("%.2f", x))
    x_gap = min(Inf, abs(shown[names(shown) != key] - x)) *  # min(Inf, ...) avoids warning on just one line
      graphics::par("pin")[1] / diff(graphics::par("usr")[1:2])
    cex = min(0.9, 0.72 * graphics::par("pin")[2] / graphics::strwidth(label, "inches", cex = 0.9),
              0.72 * x_gap / graphics::strheight(label, "inches", cex = 0.9))
    graphics::text(x - label_gap, 0.97 * y_top, label,
                   col = if (on_threshold) col_threshold else colors[[key]], cex = cex, srt = 90, adj = c(1, 0))
  }

  # Success / failure labels with the PoS percentage, centered in their visible regions.
  y_lab = 0.04 * y_top
  x_left = mean(c(xlim[1], x_split))
  x_right = mean(c(x_split, xlim[2]))
  if ("success" %in% names(plot$regions))
    graphics::text(if (lower_tail) x_left else x_right, y_lab,
                   paste0(round(100 * pos), "% ", plot$regions[["success"]]),
                   col = "darkgreen", cex = 1.0, font = 2, xpd = NA)
  if ("failure" %in% names(plot$regions))
    graphics::text(if (lower_tail) x_right else x_left, y_lab,
                   paste0(round(100 * (1 - pos)), "% ", plot$regions[["failure"]]),
                   col = "tomato4", cex = 1.0, font = 2, xpd = NA)

  invisible(NULL)
}


# x-axis label; one-sample designs (n2 = Inf) append the null value since group 2 is a known value.
.plot_xlab = function(xlab, n2, null_value, back_transform) {
  if (all(is.infinite(n2)) && length(unique(null_value)) == 1)
    paste0(xlab, " (null: ", round(back_transform(null_value[1]), 2), ")")
  else xlab
}


# --- predictive density helpers ---------------------------------------------

# Closed-form Gaussian predictive density: estimate ~ Normal(effect, sd_pred) on the
# Wald scale, mapped to the display scale.
.predictive_density = function(effect, sd_pred, back_transform, n = 512) {
  grid = seq(effect - 4 * sd_pred, effect + 4 * sd_pred, length.out = n)
  .to_display(grid, dnorm(grid, effect, sd_pred), back_transform)
}

# Rao-Blackwellized predictive density (`*_sim()` functions): a Gaussian mixture
# over the per-draw (effect, se). Integrating the sampling error in closed form
# removes the rnorm + kernel-density Monte Carlo error of the raw draws, and a thinned
# subset of draws gives nearly the same curve far faster.
# `split(t, lower_tail)` returns the part of the density from estimates beyond each
# draw's own value `t` (Wald scale, one per draw), e.g. the success density for `t = threshold`.
.predictive_density_mix = function(effect, se, back_transform, n = 512, cap = 4000) {
  idx = if (length(effect) > cap) round(seq(1, length(effect), length.out = cap)) else seq_along(effect)
  effect = effect[idx]
  # Kernel = sampling error + smoothing. bw.SJ() keeps separate modes; x1.25 removes wiggles when se is small.
  bw = tryCatch(1.25 * suppressWarnings(bw.SJ(effect)), error = function(e) 0)
  kernel_sd = sqrt(se[idx]^2 + bw^2)
  grid = seq(min(effect - 4 * kernel_sd), max(effect + 4 * kernel_sd), length.out = n)
  kernels = outer(grid, seq_along(idx), function(g, j) dnorm(g, effect[j], kernel_sd[j]))  # n x draws
  dens = .to_display(grid, rowMeans(kernels), back_transform)
  dens$split = function(t, lower_tail) {
    beyond = outer(grid, t[idx], if (lower_tail) "<" else ">")
    .to_display(grid, rowMeans(kernels * beyond), back_transform)$y
  }
  dens
}

# Map a Wald-scale density to the display scale, applying the change-of-variables
# Jacobian for back_transform (identity leaves the density unchanged).
.to_display = function(grid, dens_wald, back_transform) {
  x = back_transform(grid)
  list(x = x, y = dens_wald / abs(.gradient(x, grid)))
}

# Finite-difference derivative dy/dx on a grid (central differences interior).
.gradient = function(y, x) {
  n = length(x)
  c((y[2] - y[1]) / (x[2] - x[1]),
    (y[3:n] - y[1:(n - 2)]) / (x[3:n] - x[1:(n - 2)]),
    (y[n] - y[n - 1]) / (x[n] - x[n - 1]))
}

# Quantiles of a gridded display-scale density (for plot limits). Weights by the
# (possibly non-uniform) grid spacing so it is a proper CDF inversion.
.dens_quantile = function(dens, probs) {
  dx = diff(dens$x)
  weights = dens$y * c(dx, dx[length(dx)])
  cdf = cumsum(weights) / sum(weights)
  approx(cdf, dens$x, xout = probs, rule = 2, ties = "ordered")$y
}
