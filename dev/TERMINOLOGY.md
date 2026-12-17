# Terminology

Use these terms in code, comments, roxygen docs, vignettes, and README. Argument names, variable names, and output columns use the same word as the prose, where possible.

Use American spelling.

## Technical vs. applied context
This TERMINOLOGY.md mostly refers to technical contexts. 

**Technical contexts** are roxygen documentation, package code comments, and mathematical presentations. Here, keep language void of applied references, i.e., avoid mentioning "endpoint", "arm", etc. if applied to pharmaceutical trials. It is OK to use this in examples or after leading with the technical presentation.

**Applied contexts** are examples, the non-math focused pkgdown articles, and the README. Here, it is OK to exemplify using endpoint-like language.


## On success and criteria
- **criterion / criteria**: the significance criterion `crit_alpha` (`null_value + z * se`) and the relevance criterion `crit_value`. "Dual criterion" means both are active.
- **success threshold** (`threshold`): the strictest criterion, i.e., the one that binds. *c* in math. In prose, always write "success threshold". Do not use "boundary", "cutoff", "binding threshold", or "criterion" for it.
- **success** (`success`): logical. TRUE when the estimate (or true effect) is on the success side of the success threshold, i.e., meets all criteria. In `joint()`, success means all endpoints succeed. `met` in `joint_sim()` is the per-endpoint success.
- **success boundary**: plot only. The edge of the green area when the success threshold varies across draws.
- **reference lines**: plot only. The lines for `null_value`, `crit_alpha`, and `crit_value`. `null_value` is dotted (a reference only); the criteria and the success threshold are fine-dashed.
- **PoS**: Write "Probability of Success (PoS)" at first use on each page, then "PoS". Except if writing out fully is clearly better in context. Use "assurance" only as a synonym note. Treat PoS as the general method with power, expected power, etc. being special cases.
- **power**: the probability of success given known parameters (`effect_sd = 0`), under whatever criteria are active, including `crit_value`. Avoid "conditional PoS".
- **classical power**: power with significance as the only criterion. Avoid "conditional power".
- **`crit_value`**: "criterion value", i.e., the relevance criterion. The estimate meets it when it is beyond `crit_value` in `direction`. In prose, write "relevance criterion"; avoid "minimum effect" (wrong for `direction = "less"`) and "relevant observed effect". Avoid conflating with the true effect. $c_\text{value}$ in math.
- **`crit_alpha`**: the significance criterion, `null_value + z * se`, on the estimate scale. $c_\alpha$ in math. Not an argument, but a variable in the family functions' code; shown as a reference line in plots (`plot = list(lines = ...)`).
- **`null_value`**: "null value" and "non-inferiority margin" as appropriate. Avoid "null hypothesis" and only use "H0" when math setting requires it.

## On priors and effects
- **effect/estimate**: The `effect` is the "true effect" on the link scale. The `estimate` is the "observed effect estimate", i.e., a summary statistic. Correlations follow the same split: `cor_estimate` is the sampling correlation between estimates; `cor_effect` and `cor_study` are prior correlations between true effects.
- **prior**: Always the design prior. There are no analysis priors. `effect_sd` is the "prior standard deviation of the true <quantity>", i.e., the prior is `Normal(effect, effect_sd)`. In prose, it is okay to talk about "effect prior uncertainty" and that the prior represents the true effect.
- **wald scale and display scale**: Use "wald scale" (where Wald estimate lives) and "display scale" (back-transformed for display). Avoid "link scale". For display scale, prefer writing the specific scale where possible (e.g., "on the rate ratio scale" or "on the RR scale"), using only "display" for cross-cutting texts. For the display scale, avoid "natural scale" and "response scale".
- **SE and SDs**: name each by its role.
  - `se`: "SE", written out as "standard error (SE)" at first use. Always the sampling SE of the estimate given the true effect. Qualify any other SE, e.g., "Monte Carlo SE" or "the earlier study's SE".
  - `sd_pred`: "predictive SD", `sqrt(effect_sd^2 + se^2)`, i.e., `estimate ~ Normal(effect, sd_pred)`. Not `sigma_total` or "total SD". Not `sigma_pred` and not "marginal SD".
  - `effect_sd`: "prior SD".
  - `resid_sd` (Normal family): "residual SD". $\sigma$ in math.
- **Greek letters**: arguments, variables, and output columns use descriptive names, not Greek letters. Greek letters are for math only.

## Other
- **closed-form**: avoid terms like "exact" and "analytical". Exactness can be discussed concerning Monte Carlo errors.
- **simulation**: a simulation is a set of draws. Use "draws" to mention individual simulation iterations. When discussing simulations as a variant of closed-form, say "`*_sim()` functions" where appropriate.
- **endpoint and outcome**: "endpoint" is a measured variable in a study. "Outcome" is used for data types ("binary outcomes") and results ("outcome pattern").
- **Family and measure**: family = `normal`, `binom`, `poisson`, `negbin`, `surv`, etc. Effect measure = `diff`, `or`, `rr`, `rd`, `hr`, etc. Use "measure" where it needs to be short; otherwise "effect measure".
- **family function**: in the context of joint(), a vocabulary is needed for the per-unit functions. Talk about "family functions" or `<family>_<measure>()` functions, including their `_n()` and `_sim()` variants. Use "closed-form" vs. "`*_sim()`" when that distinction matters.
- **unit**: one endpoint in one study. You can talk about "per-unit function" which is the family function for a unit.
- **group**: use this when referring to `prob2`, `mean2`, etc. 
- **naming this package**: always call functions like `pos::func()`, don't use `library(pos)`. In Markdown documentation (vignettes, README), write {pos} as plain text, without backticks. In roxygen, write `\pkg{pos}` to get correct rendering. In DESCRIPTION, write `'pos'` (CRAN policy).
