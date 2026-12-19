# pos: Probability of Success

Probability of Success (PoS; also called assurance) for one- and
two-sample tests across families and effect measures. Includes
closed-form PoS, sample size for a target PoS, Monte Carlo simulation
with arbitrary priors, and joint PoS across correlated endpoints and
studies.

## Details

Each family function, e.g.
[`normal_diff()`](https://novonordisk-opensource.github.io/pos/reference/normal_diff.md),
comes in three variants:

- `<family>_<measure>()`: closed-form PoS with a normal prior on the
  true effect (O'Hagan, Stevens & Campbell 2005). Set `effect_sd = 0`
  for power.

- `<family>_<measure>_n()`: the sample size for a target PoS
  (Chuang-Stein 2006).

- `<family>_<measure>_sim()`: Monte Carlo PoS with arbitrary priors on
  any parameter (Ren & Oakley 2014).

[`joint()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)
and
[`joint_sim()`](https://novonordisk-opensource.github.io/pos/reference/joint.md)
compute the joint PoS across correlated endpoints and studies.

Success is decided by a one-sided Wald z-test, optionally combined with
a relevance criterion (Roychoudhury et al. 2018). The prior is a design
prior: there is no analysis prior. For `direction = "greater"`, the
closed-form PoS is \$\$ \mathrm{PoS} = \Phi\\\left(\frac{\delta -
c}{\sqrt{\sigma\_{\mathrm{eff}}^2 + \mathrm{SE}^2}}\right), \qquad c =
\max\\\bigl(c\_\alpha,\\c\_{\mathrm{value}}\bigr), \qquad c\_\alpha =
\delta_0 + z\_{1-\alpha}\\\mathrm{SE} \$\$ where \\\delta\\ is `effect`,
\\\sigma\_{\mathrm{eff}}\\ is `effect_sd`, SE is the standard error of
the estimate on the Wald scale, and the success threshold \\c\\ is the
strictest of the significance criterion \\c\_\alpha\\ (with \\\delta_0\\
= `null_value`) and the relevance criterion \\c\_{\mathrm{value}}\\
(`crit_value`).

See the [package website](https://novonordisk-opensource.github.io/pos/)
for articles on each outcome type, and the [mathematics
article](https://novonordisk-opensource.github.io/pos/articles/mathematics.html)
for derivations.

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
