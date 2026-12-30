# Can the order of identical opportunities reveal a feedback loop?

**A reader identified the device 99.63% of the time. Reversing the same delivery schedule capped even a much stronger reader at 51.23%.** Both runs accepted 216 of 864 messages. Reversal kept the burst lengths, gaps and autocorrelation at every lag. What changed was when each run of messages arrived relative to the device's accumulating history.

This is a mathematical result for two simulated devices, with equal prior odds. The reader sends ordinary messages through a return channel. It has no access to the device's memory.

![A forward and reversed delivery schedule and identification accuracy at six budgets](timing.svg)

[Proofs](proof.md) · [Reproduction](checks.md) · [Assumptions](inventory.json) · [Earlier counter exchange](../exchange.md) · [Human reports](../README.md)

**What if the device forgets?** [Capping the balance at twelve](../finite/README.md) raises the reversed score to 99.63% on this schedule. The ceiling above relies on the growing balance.

## Two causes of the same behaviour

One device has a **fixed disposition**. At preparation it picks a probability of saying yes, either 1/8 or 7/8 with equal chances. It keeps that probability for life.

The **updating device** begins at 1/2. Every report returns to a counter. A yes multiplies the internal odds of the high rate by seven. A no divides them by seven. Its next probability of yes is the weighted mean of the two rates. Both devices have the counters, but only the second uses them.

Under ordinary return, every possible sequence of reports has exactly the same probability for both devices. A long record of consistent behaviour cannot tell us which mechanism produced it. The [previous experiment](../exchange.md) opened the device and exchanged its counters. Here the only way in is the message normally returned after a report.

## The experiment

1. Read nine reports with ordinary return. Remember the majority in one bit.
2. For 864 further reports, propose the opposite answer as the return message. If the channel accepts, the proposed message is written. Otherwise the device writes its own report. The simple reader ignores all these intermediate reports.
3. Read nine ordinary reports. If the two majorities agree, choose fixed. If they differ, choose updating.

A uniform hidden phase selects one of four rows in the diagram. Each slot accepts in exactly one row. Every row receives exactly 216 messages. The simple reader never learns the phase.

In forward order, the first four bursts give phases 0, 1, 2 and 3 respectively 18, 36, 72 and 144 consecutive writes. Each burst is long enough to cancel even the most adverse history up to that point and leave the count at least nine votes on the other side. The remaining slots equalize the loads. Ordinary reports after the burst preserve the new expectation. This explains why a record can survive hundreds of intervening writes.

In reverse order the dispersed slots come first. By the time the long bursts arrive, the device has typically accumulated a large count in its original direction. An observer can run out of influence while still having many messages left.

| Total probes | Accepted | Forward reader | Reverse reader | Reverse upper bound |
|---:|---:|---:|---:|---:|
| 98 | 24 | 80.38% | 61.88% | 77.82% |
| 294 | 72 | 93.70% | 57.38% | 62.87% |
| 490 | 120 | 97.62% | 53.77% | 55.91% |
| 882 | 216 | 99.63% | 50.85% | 51.23% |
| 1,470 | 360 | 99.97% | 50.08% | 50.12% |
| 2,450 | 600 | 99.9997% | 50.0016% | 50.0021% |

The ceilings round upward. The stronger reverse reader can know the schedule, inspect every report and actual return, choose messages adaptively after each emission, and continue reading ordinary reports indefinitely. It must keep the initial ordinary block and the same intervention window. As this **family of experiments** grows, the forward success tends to one and the reverse ceiling tends to one half. Each row has a different schedule. Merely keeping extra readings from a fixed experiment cannot hurt an optimal reader.

## When does trying longer help?

If each message is accepted **independently**, with probability $r$, the boundary for eventual identification in a single uninterrupted life is

$$
r_* = 1-\frac{1}{2b}=\frac37,\qquad b=7/8.
$$

At or above this value the reader can reach any desired accuracy below one given enough slots. Below it even adaptive interventions leave some probability of indistinguishable histories. Exactly at the boundary progress can be slow. The [first-passage calculation](proof.md) guarantees at least 90.26% at 8,214 probes for the stated design.

At one acceptance in four, regular spacing gives an all-duration upper bound of **90.02%**. The forward bursts overcome it with the same per-slot probability and the same number of deliveries per run. This does not violate the independent threshold. Knowing the outcome of an earlier delivery would change the probability of later ones. The simple reader does not need to see those outcomes.

A restart is also a resource. At independent delivery 1/4, using three probes on each of 1,024 independent preparations of the same mechanism reaches **99.52%**. Each preparation clears the accumulated history and renews the disposition draw in the fixed case.

## Where did the memory reside?

After the first majority $M$, choose an independent fair instruction $C$, either confirm or oppose. Send $MC$ using signs. A separated receiver knows only $M$ and the final block. Under the updating law it recovers the instruction with **99.75%** accuracy in the 882-probe forward experiment. The final block alone gives exactly 50%. Any fixed number of intervening ordinary reports leaves this joint prediction unchanged.

A rival display can reproduce the *entire* permitted record with a fixed emitter behind it. The display sees the latch and intended message at commitment, prepares one calibrated sign, then uses it to generate the later reports. The instruction survived somewhere. The permitted record alone cannot locate the write. A trusted tap before this particular replacement display catches a disagreement on the first late report about half the time. [Construction and controls](checks.md)

This example quantifies how the timing of an intervention can make a remembered choice consequential. It requires a growing counter, supplied response probabilities, a clock, and a prepared delivery schedule. It establishes no biological effect or law of consciousness. Replacing fresh draws by compatible [sealed inputs](../../../uncertainty/sealed.md) preserves these results.
