# Package index

## Continuous outcomes

Mean difference (z-test; approximates t-test and ANCOVA).

- [`normal_diff()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md)
  [`normal_diff_n()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md)
  [`normal_diff_sim()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md)
  : Probability of Success for a normal (Gaussian) mean-difference test

## Binary outcomes

Odds ratio, risk ratio, and risk difference.

- [`binom_or()`](https://novonordisk-opensource.github.io/pos/reference/binom_or.md)
  [`binom_or_n()`](https://novonordisk-opensource.github.io/pos/reference/binom_or.md)
  [`binom_or_sim()`](https://novonordisk-opensource.github.io/pos/reference/binom_or.md)
  : Probability of Success for a binomial odds-ratio test (logistic)
- [`binom_rr()`](https://novonordisk-opensource.github.io/pos/reference/binom_rr.md)
  [`binom_rr_n()`](https://novonordisk-opensource.github.io/pos/reference/binom_rr.md)
  [`binom_rr_sim()`](https://novonordisk-opensource.github.io/pos/reference/binom_rr.md)
  : Probability of Success for a binomial risk-ratio test
- [`binom_rd()`](https://novonordisk-opensource.github.io/pos/reference/binom_rd.md)
  [`binom_rd_n()`](https://novonordisk-opensource.github.io/pos/reference/binom_rd.md)
  [`binom_rd_sim()`](https://novonordisk-opensource.github.io/pos/reference/binom_rd.md)
  : Probability of Success for a binomial risk-difference test

## Count outcomes

Rate ratio and rate difference for negative binomial and Poisson
outcomes.

- [`negbin_rr()`](https://novonordisk-opensource.github.io/pos/reference/negbin_rr.md)
  [`negbin_rr_n()`](https://novonordisk-opensource.github.io/pos/reference/negbin_rr.md)
  [`negbin_rr_sim()`](https://novonordisk-opensource.github.io/pos/reference/negbin_rr.md)
  : Probability of Success for a negative binomial rate-ratio test
- [`negbin_rd()`](https://novonordisk-opensource.github.io/pos/reference/negbin_rd.md)
  [`negbin_rd_n()`](https://novonordisk-opensource.github.io/pos/reference/negbin_rd.md)
  [`negbin_rd_sim()`](https://novonordisk-opensource.github.io/pos/reference/negbin_rd.md)
  : Probability of Success for a negative binomial rate-difference test
- [`poisson_rr()`](https://novonordisk-opensource.github.io/pos/reference/poisson_rr.md)
  [`poisson_rr_n()`](https://novonordisk-opensource.github.io/pos/reference/poisson_rr.md)
  [`poisson_rr_sim()`](https://novonordisk-opensource.github.io/pos/reference/poisson_rr.md)
  : Probability of Success for a Poisson rate-ratio test
- [`poisson_rd()`](https://novonordisk-opensource.github.io/pos/reference/poisson_rd.md)
  [`poisson_rd_n()`](https://novonordisk-opensource.github.io/pos/reference/poisson_rd.md)
  [`poisson_rd_sim()`](https://novonordisk-opensource.github.io/pos/reference/poisson_rd.md)
  : Probability of Success for a Poisson rate-difference test

## Time-to-event outcomes

Hazard ratio (log-rank, Cox PH). Sample size is in events, not
participants.

- [`surv_hr()`](https://novonordisk-opensource.github.io/pos/reference/surv_hr.md)
  [`surv_hr_n()`](https://novonordisk-opensource.github.io/pos/reference/surv_hr.md)
  [`surv_hr_sim()`](https://novonordisk-opensource.github.io/pos/reference/surv_hr.md)
  : Probability of Success for a survival hazard-ratio test

## Joint PoS across studies and endpoints

- [`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)
  [`joint_sim()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)
  : Joint Probability of Success across multiple correlated tests
