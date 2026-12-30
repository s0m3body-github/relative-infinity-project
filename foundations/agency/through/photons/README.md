# How much does a fresh input change a decision?

[Agency](../../README.md) · [Earlier loop](../README.md) · [Assumptions](inventory.json) · [Evidence and reproduction](runs.md)

**A high score on a task can tell us very little about how much uncertainty entered the computation.** Imagine choosing which of two intervals contains the brighter flash. An intense flash against darkness can make the correct answer nearly inevitable, even though the number of photons fluctuates. Distinguishing two similar flashes may expose a dependence on fluctuations that the easier test misses.

We ask how much of the binary response could change if only the event counts were drawn again, with the detector state and unrelated influences fixed. We also ask how many bits of answer uncertainty remain under those conditions. [The derivation](bound.md) gives sharp minimum costs from one response contrast, conditional on independent Poisson inputs and no other access to the assignment. A pulse comparison that simply picks the larger count need not attain these minima.

## What we learned from existing measurements

* [Human choices](observations.md). We reanalyzed 22,105 valid keys from five people. In all five, the strongest conditional entropy floor was larger for discrimination between nonzero flashes than for detection against darkness. At individual settings the limits went to zero when a complete recording file was treated as the sampling unit. A separate pooled analysis recovered conditional positive limits for discrimination.
* [The past can leak the answer](observations.md#giving-the-observer-the-past). Give an ideal observer every earlier correct label and the number of each label in each pair of presentations. Assume uniform order within those pairs. In a selected 3,984-trial subset, 1,088 assignments retained uncertainty. For those decisions the conditional lower limits were approximately 0.03067 bits and a 1.36% chance of changing an answer on a redraw. Revealing the whole schedule removes the limit. Neither the hypothesized shuffle nor the redraw was observed.
* [Retinal and electronic detectors](detectors.md). A separate retinal test found 175 directional contrasts after light onset and none before onset under a simultaneous independent-epoch test. Two published unit conventions lead to different conclusions about physical feasibility. The electronic sweep supplies real trigger rates but lacks a common trial record from light to subsequent decision.

## When the answer never changes

In a [finite circuit](depth.md), a returned bit changes the order of visiting two memory cells while leaving the final answer fixed. Two four-pixel circuits agree on all ordinary response curves, every one-pixel clamp and every passive pair of readings under permutation-invariant illumination. Even their probabilities of changing route on a fresh draw agree. Their conditional entropies differ. Three readings on the same stored state can separate them.

For **any fixed number of readings** there is a larger pair of gates with the same problem. Addressing a particular input and repeating a reading are different physical resources. At $2r$ pixels the worst case requires addressing $r$ at once to determine entropy by single-reading clamp experiments under the stated controls.

## Consequence for Hajduch's thesis

This gives an operational way to ask how much input variation an internal route retains, including when that route contributes no extra task success. Treating the variation as open given the whole preceding world is a further physical assumption. A preloaded source reproduces all these observation laws. An identical list of outputs can arise in a model with zero new uncertainty at every step.

There is no established link here between a number of bits and having an experience. These measurements do not show a complete human feedback loop, a human advantage over deterministic hardware or an explanation of the [earlier failed sleep forecast](../pulses/observations.md). The new calculations have no experimental parity credit.

**Most informative next measurement.** Log randomly assigned optical commands independently of the detector. On the same trial record calibrated input, an intermediate selector, a delayed return and the eventual action. Use an addressed clamp and a severed return with matched local statistics. Test a permanently stored replica on the identical input interface. This would test the route and the observation limits, while the origin of the input randomness would still need separate evidence.

[Home bench proposal and audit](bench.md) specifies that comparison on a controller, with a €1,200 spending limit, four wiring conditions and a deliberate bypass. Existing video of spontaneous animal play could test a separate prediction about motion. Neither requires assuming that an observed decision reveals experience.
