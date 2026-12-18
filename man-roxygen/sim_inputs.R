#' @section Simulation inputs:
#' Any `<%= fn %>_sim()` parameter may be a scalar or a distribution:
#'
#' * A [`distributional`][distributional::distributional] object, e.g. `distributional::dist_normal(effect, effect_sd)`.
#' * An `RBesT::mix*()` object, e.g. `RBesT::mixnorm()`, `RBesT::mixbeta()`, or a
#'   meta-analytic-predictive (MAP) prior from `RBesT::gMAP()`.
#' * A \pkg{bayesmeta} fit as `effect`. The true effect is then sampled from the
#'   posterior predictive distribution for a new study. The fit must be on the
#'   scale of `effect` (e.g. log rate ratio for `negbin_rr_sim()`).
#'
#' There is no `effect_sd`: encode uncertainty in the distribution instead. See the
#' \href{https://novonordisk-opensource.github.io/pos/articles/simulation.html}{simulation article}.
