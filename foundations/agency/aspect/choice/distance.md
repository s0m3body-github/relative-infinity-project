# Does a bigger discrepancy persuade more or provoke a correction?

**The clearest response was a correction.** When two false marks were eight points farther from the middle in total, people made an estimated **0.26–0.27 extra corrections per pair**. A week later we could find no clear tendency for the more extreme of the two marks to produce the larger change in attitude. The first result concerns the pair. The second compares the two items with each other.

This is an exploratory reanalysis of [Strandberg et al.](https://doi.org/10.1037/xge0000489) using their [two public datasets](https://osf.io/x5cmq/). The authors supplied people with altered records of their own earlier judgments. Our [earlier comparison](README.md) asked what happened when the experimenter requested reasons. Here we use a second perturbation. The software varied **how far** it put a false answer across the midpoint. This variation lets us test whether an apparent memory of a number actually preserves its precision.

## A difference that averages missed

The controller has an original mark, a display and a correction button. If the person corrects the display, the model assigns it no direct influence. Otherwise it moves a fraction of the way toward the false number. We fitted one fraction for each instruction in experiment 1. In experiment 2 we supplied the displayed numbers and actual correction actions. The model predicted the two group means minutes later with a mean absolute error of **0.55 points** on a 100-point scale.

It did nearly as well when we discarded the numerical detail *after* the correction decision. Replace each false value with the middle of its nominal side band, 25 or 75, then recalibrate on experiment 1. The error becomes **0.52 points**. Both predictions include ordinary drift by measuring the excess change over untouched items. Neither predicts who corrects.

Now compare the two altered answers **within each person**. If one display goes farther across the middle than the other, does that answer move farther in the suggested direction? We matched on study, instruction, statement IDs and the original sides. Each entry below gives the slope per eight points of difference in displayed depth. Negative means less movement toward the suggestion.

| Delay | First experiment | Second experiment | Pooled, 95% interval |
|---|---:|---:|---:|
| Minutes | −1.21 | −9.63 | −7.06 [−12.98, −0.99] |
| Week, primary | +2.64 | −1.09 | +0.04 [−6.38, +6.42] |

The early negative result comes mainly from experiment 2. A chance imbalance in the initial marks contributes to it. Scoring the final level alone gives a weaker pooled −3.75 [−10.95, +3.52] at minutes. We also tested the **change between delays** on the same people. Subtraction cancels the starting marks exactly. The relative slope increased by 7.16 [0.97, 13.47] in the pool and by 8.63 [1.28, 16.22] in experiment 2. These are conditional intervals for a common additive response. The week result allows substantial effects in either direction.

## Could tuning the controller save it?

The challenge is stricter than matching two means. After subtracting the controller's predicted shift, the remaining response for each person must be invariant to reassignment of the displayed depths. We let both correction actions depend on both displays, and allowed arbitrary background differences between people and items.

| Minutes in experiment 2 | Largest two-sided permutation p allowed by the search |
|---|---:|
| Copy the false number, any two gains from 0 to 1 | ≤ .01076 |
| Retain only the side, fixed depth 25, any two gains | ≤ .18080 |
| Interpolate between full and reduced precision, retaining experiment 1 calibration | ≤ .03008 |

The side-only model can reach .18072 at full gain, where it misses the group means by **10.35 points** on average. Its calibrated version matches the means closely and misses the within-person pattern. We checked every mixing weight in each arm for three ways to discard precision. At a week the same contrast has little ability to discriminate. These bounds cover the specified Monte Carlo tests over parameter ranges. They are **post hoc model checks**, with no correction for the full sequence of analyses. They give no probability that a mechanism is true.

## Does one wrong answer make the other suspect?

More extreme pairs prompted more corrections in each study. Across all completions of missing labels, the one-sided exact tail for total corrections was at most .00133 in the pooled comparison. We then held one displayed mark fixed while varying its partner. One direction looked promising, but the two-direction adjusted value was .05052 and the result weakened under alternative matching. We have no reliable evidence yet that one error changed another correction. Statement number does not tell us which answer appeared first.

There is a simple reason to keep the correction mechanism in the simulator. Write $b$ for the original distance from the middle, $z$ for the displayed distance on the opposite side and $c(z)$ for the chance of correcting. Even a positive copying gain $g$ can give a negative average slope. In a single-item model with fixed background and differentiable correction probability,

$$
\frac{d}{dz}\big[g(1-c(z))(b+z)\big]
=g\big[1-c(z)-(b+z)c'(z)\big].
$$

An obvious error can exert less influence if it is more often corrected. This explains a possibility. It does not repair the individual predictions above, which already used the observed corrections.

## A sharper experiment

[Five experiments with actual presentation order](../sequence/README.md) now test the relationship between successive reports. A large raw difference survives even when the reports are rearranged subject to each person's total and each position's total. The following intervention remains open.

Randomize the first display's depth. Hold the second display fixed and record presentation order. An item-local correction rule predicts no change in correction of the second display. A persistent increase in suspicion predicts more second corrections after a larger first discrepancy. Include an unchanged second display to measure false alarms. Then independently randomize whether the first delayed question asks for the original mark or the current judgment. Record the first response before asking the other question.

[Salti et al.](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0108579) examined memory of choices after a second rating and discuss the difficulty of identifying which process changed first. Their task differs from the false-display experiment. Here the archive contains current judgments at two delays, with no separate recall of the original mark. Nor does it isolate the effect of having been asked again minutes later. Updating a retained mark and reconstructing a judgment can still agree under every ordinary read of this controller.

[Derivations, assignment failure and reproduction](distance-checks.md) · [Limits on inferring openness](../../uncertainty/sealed.md)
