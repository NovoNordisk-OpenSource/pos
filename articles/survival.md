# Time-to-event outcomes

[`pos::surv_hr()`](https://novonordisk-opensource.github.io/pos/reference/surv_hr.md)
computes the Probability of Success (PoS) for a test on the log hazard
ratio. This covers the log-rank test, the Cox proportional hazards score
and Wald tests, and the exponential likelihood ratio test, which are
asymptotically equivalent under proportional hazards. The log-rank test
applies only to superiority (`null_value = 0`); for non-inferiority, use
the Wald test (see [Non-inferiority](#non-inferiority)). The examples
use `direction = "less"`, i.e., `HR < 1` is a benefit.

**Sample size is in events, not participants.** The standard error (SE)
depends only on the number of events, so
[`surv_hr()`](https://novonordisk-opensource.github.io/pos/reference/surv_hr.md)
takes `events1` and `events2` instead of `n1` and `n2`.

Event-driven trials run until a total number of events is reached,
without knowing which arm they are in. Split that total by the
randomization ratio to get `events1` and `events2` (see [Unequal
randomization](#unequal-randomization)).

## A first example

Say that earlier data suggests a hazard ratio of 0.7, with an SE of 0.12
on the log scale, e.g. the treatment coefficient and its SE from a Cox
model. What is the PoS if the trial runs until 300 events in total? With
1:1 randomization, split them evenly, so `events1 = 150` (this
reproduces the Schoenfeld formula):

``` r

pos::surv_hr(effect = log(0.7), effect_sd = 0.12, events1 = 150, direction = "less", plot = TRUE)
#> [1] 0.7831199
```

![](survival_files/figure-html/unnamed-chunk-2-1.png)

## Unequal randomization

Split the total number of events by the randomization ratio. With 2:1
randomization and 300 events in total, that is 200 vs. 100. This
reproduces the Schoenfeld formula used by e.g. `rpact` (see [Validation
against other
packages](https://novonordisk-opensource.github.io/pos/articles/validation.md)):

``` r

pos::surv_hr(effect = log(0.7), effect_sd = 0.12, events1 = 200, events2 = 100, direction = "less")
#> [1] 0.7518099
```

This assumes that events fall in the arms in proportion to the
randomization ratio. That is exactly true when HR = 1, but when the
treatment works, the treatment arm has fewer events than its share of
participants. With HR = 0.7 and rare events, the treatment arm’s share
of events is about 2 \cdot 0.7 / (2 \cdot 0.7 + 1) = 0.58 instead of
2/3. Splitting by these expected events is an alternative:

``` r

q = 2 * 0.7 / (2 * 0.7 + 1)
pos::surv_hr(effect = log(0.7), effect_sd = 0.12, events1 = q * 300, events2 = (1 - q) * 300, direction = "less")
#> [1] 0.7758659
```

Neither split is consistently more accurate. In simulations of a blinded
log-rank test stopping at a fixed total number of events, the two were
equally accurate on average, and the Schoenfeld split was better when
its assumptions nearly held. If you need more precision for unequal
randomization and a large effect, simulate the trial, e.g. with
[`rpact::getSimulationSurvival()`](https://docs.rpact.org//reference/getSimulationSurvival.html).

## From events to participants

[`pos::surv_hr_n()`](https://novonordisk-opensource.github.io/pos/reference/surv_hr.md)
returns the number of events in group 1 needed for a target PoS:

``` r

events1 = pos::surv_hr_n(effect = log(0.7), effect_sd = 0.12, pos = 0.8, direction = "less")
events1
#> [1] 160.5571
```

To get the number of participants, divide the total events by the
probability that a participant has an event during the trial. For
example, with exponential survival, a control median of 24 months, and
18 months of follow-up for everyone:

``` r

prob_event = function(median, months) 1 - exp(-log(2) / median * months)
p_avg = mean(c(prob_event(24 / 0.7, 18), prob_event(24, 18)))  # Average of the two arms
2 * events1 / p_avg  # Total participants
#> [1] 903.9901
```

For staggered entry and dropout, use dedicated tools such as
[`rpact`](https://www.rpact.org/) for this step.

## Uncertain number of events

In a fixed-duration trial, the number of events is uncertain because the
event rate is.
[`pos::surv_hr_sim()`](https://novonordisk-opensource.github.io/pos/reference/surv_hr.md)
takes a prior on `events1` (and `events2` follows it by default):

``` r

library(distributional)
pos::surv_hr_sim(
  effect = dist_normal(log(0.7), 0.12),
  events1 = dist_uniform(100, 200),
  direction = "less"
)
#> [1] 0.7749097
```

See [Simulation and
priors](https://novonordisk-opensource.github.io/pos/articles/simulation.md)
for more on priors.

## Non-inferiority

To rule out a hazard ratio of 1.3 or worse (e.g. in safety trials), set
`null_value = log(1.3)`. This corresponds to a Wald test on the Cox (or
exponential) log-HR estimate. The log-rank test only tests `HR = 1`, so
it does not apply here.

``` r

pos::surv_hr(effect = log(1), effect_sd = 0.05, events1 = 300, direction = "less", null_value = log(1.3))
#> [1] 0.8574297
```

## One-sample tests

Set `events2 = Inf` to compare against a known hazard, e.g. a historical
control or a reliability target for a component. An infinite group 2 has
no sampling error, so it acts as a known point value and `effect` is
group 1’s log hazard ratio relative to it:

``` r

pos::surv_hr(effect = log(0.7), effect_sd = 0.12, events1 = 80, events2 = Inf, direction = "less")
#> [1] 0.7991594
```

The derivation of the standard error is in
[Mathematics](https://novonordisk-opensource.github.io/pos/articles/mathematics.html#survival_hazard_ratio).
