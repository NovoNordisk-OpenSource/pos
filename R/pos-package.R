#' pos: Probability of Success
#'
#' Probability of Success (PoS; also called assurance) for one- and two-sample
#' tests across families and effect measures. Includes closed-form PoS, sample
#' size for a target PoS, Monte Carlo simulation with arbitrary priors, and joint
#' PoS across correlated endpoints and studies.
#'
#' @details
#' Each family function, e.g. [normal_diff()], comes in three variants:
#'
#' * `<family>_<measure>()`: closed-form PoS with a normal prior on the true effect
#'   (O'Hagan, Stevens & Campbell 2005). Set `effect_sd = 0` for power.
#' * `<family>_<measure>_n()`: the sample size for a target PoS (Chuang-Stein 2006).
#' * `<family>_<measure>_sim()`: Monte Carlo PoS with arbitrary priors on any
#'   parameter (Ren & Oakley 2014).
#'
#' [joint()] and [joint_sim()] compute the joint PoS across correlated endpoints
#' and studies.
#'
#' Success is decided by a one-sided Wald z-test, optionally combined with a
#' relevance criterion (Roychoudhury et al. 2018). The prior is a design prior:
#' there is no analysis prior. For `direction = "greater"`, the closed-form PoS is
#' \deqn{
#'   \mathrm{PoS} = \Phi\!\left(\frac{\delta - c}{\sqrt{\sigma_{\mathrm{eff}}^2 + \mathrm{SE}^2}}\right),
#'   \qquad c = \max\!\bigl(c_\alpha,\;c_{\mathrm{value}}\bigr),
#'   \qquad c_\alpha = \delta_0 + z_{1-\alpha}\,\mathrm{SE}
#' }
#' where \eqn{\delta} is `effect`, \eqn{\sigma_{\mathrm{eff}}} is `effect_sd`,
#' SE is the standard error of the estimate on the Wald scale, and the success
#' threshold \eqn{c} is the strictest of the significance criterion
#' \eqn{c_\alpha} (with \eqn{\delta_0} = `null_value`) and the relevance criterion
#' \eqn{c_{\mathrm{value}}} (`crit_value`).
#'
#' See the \href{https://novonordisk-opensource.github.io/pos/}{package website}
#' for articles on each outcome type, and the
#' \href{https://novonordisk-opensource.github.io/pos/articles/mathematics.html}{mathematics article}
#' for derivations.
#'
#' @template core_references
#' @keywords internal
#' @importFrom stats approx bw.SJ dnorm median optimize plogis pnorm qlogis qnorm quantile rnorm
#'   setNames uniroot
"_PACKAGE"
