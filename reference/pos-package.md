# pos: Probability of Success

Closed-form and Monte Carlo Probability of Success (PoS; also called
assurance) for one- and two-sample tests across the normal, binomial,
negative binomial, Poisson, and survival families.

## Details

All closed-form functions use one-sided Wald z-tests on the Wald scale
(mean difference, log-OR, log-RR, risk difference, log-rate ratio, rate
difference, log-HR), with the standard error (SE) evaluated at the point
`effect`. PoS follows the O'Hagan, Stevens & Campbell (2005) framework:
\$\$ \mathrm{PoS} = \Phi\\\left(\frac{\delta -
c}{\sqrt{\sigma\_{\mathrm{eff}}^2 + \mathrm{SE}^2}}\right) \$\$ where
\\\sigma\_{\mathrm{eff}} =\\ `effect_sd` is the prior SD of the true
effect. When SE depends on the effect (binomial, negative binomial and
Poisson families), evaluating it at the point `effect` is a plug-in
approximation that `*_sim()` avoids. When `crit_value != null_value`,
the success threshold \\c\\ implements the dual-criterion design of
Roychoudhury et al. (2018).

`*_sim()` functions replace the closed-form prior integration with Monte
Carlo over arbitrary distributional inputs (Ren & Oakley 2014),
evaluating SE at each drawn effect. They also accept `RBesT::mix*()`
objects and bayesmeta fits.

`*_n()` functions invert the PoS formula to find the sample size that
achieves a target PoS (Chuang-Stein 2006).

[`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)
and
[`joint_sim()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)
compute the joint PoS across multiple units (tests), organized as
endpoints within studies, with optional correlations between estimates,
between the true effects of different endpoints, and between the true
effects of different studies, using a multivariate normal
([`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.md))
or a Gaussian copula
([`joint_sim()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)).

## Simulation inputs

- distributional objects for any `*_sim()` parameter.

- `RBesT::mix*()` objects for any `*_sim()` parameter.

- A bayesmeta fit as `effect`. Family `*_sim()` functions sample the
  true effect from the posterior predictive distribution (the
  distribution of `fit$rposterior(predict = TRUE)`, sampled from the
  normal mixture in `fit$support` for speed), so PoS is for a new study
  and includes uncertainty in both the overall effect and heterogeneity.
  [`joint_sim()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)
  uses `fit$qposterior(predict = TRUE)` to map its Gaussian copula to
  the same posterior-predictive distribution. The fitted effect must be
  on the scale and within the domain required by the family.

## References

O'Hagan A, Stevens JW, Campbell MJ (2005). "Assurance in clinical trial
design." *Pharmaceutical Statistics*, **4**(3), 187–201.
[doi:10.1002/pst.175](https://doi.org/10.1002/pst.175)

Chuang-Stein C (2006). "Sample size and the probability of a successful
trial." *Pharmaceutical Statistics*, **5**(4), 305–309.
[doi:10.1002/pst.232](https://doi.org/10.1002/pst.232)

Roychoudhury S, Scheuer N, Neuenschwander B (2018). "Beyond p-values: a
phase II dual-criterion design with statistical significance and
clinical relevance." *Clinical Trials*, **15**(5), 452–461.
[doi:10.1177/1740774518770661](https://doi.org/10.1177/1740774518770661)

Ren S, Oakley JE (2014). "Assurance calculations for planning clinical
trials with time-to-event outcomes." *Statistics in Medicine*,
**33**(1), 31–45.
[doi:10.1002/sim.5916](https://doi.org/10.1002/sim.5916)

## See also

Useful links:

- <https://novonordisk-opensource.github.io/pos/>

- <https://github.com/NovoNordisk-OpenSource/pos>

- Report bugs at <https://github.com/NovoNordisk-OpenSource/pos/issues>

## Author

**Maintainer**: Jonas Lindeløv <jkvd@novonordisk.com>

Authors:

- Jonas Lindeløv <jkvd@novonordisk.com>

- Benjamin Hilligsøe Harvey

Other contributors:

- Novo Nordisk A/S \[copyright holder\]
