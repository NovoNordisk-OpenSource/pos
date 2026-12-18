#' @return
#'  - `<%= fn %>()` returns the PoS as a numeric in 0-1, vectorized over numeric
#'    arguments (standard R recycling rules apply).
#'  - `<%= fn %>_n()` returns <%= if (exists("n_name")) n_name else "n1 (sample size in group 1)" %>.
#'  - `<%= fn %>_sim()` returns a scalar PoS by default. With `output = "draws"`
#'    it returns a data frame with `ndraws` rows. The drawn inputs appear in
#'    argument order.
#'    - `se` is the standard error (SE) of the estimate given the drawn values.
#'    - `crit_alpha` is the significance criterion.
#'    - `crit_value` is the relevance criterion.
#'    - `threshold` is the success threshold, the stricter of the two criteria.
#'    - `power` is power given the drawn values. `pos = mean(power)`.
#'    - `estimate` is a simulated estimate, `effect + se * rnorm(1)`.
#'    - `success` indicates whether the estimate is on the success side of `threshold`. 
#'      `pos = mean(success)` with more Monte Carlo error than `mean(power)`.
#'
#'    Draws excluded from the PoS calculation have `power = NaN` and `success = NA`.
