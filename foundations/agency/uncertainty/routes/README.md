# Can a detector discover a hidden route to its own future?

[Origin of uncertainty](../README.md) · [Physical assumptions](inventory.json) · [Evidence and reproduction](runs.md) · [Observer architecture](../../../../simulator/observation.md)

Martin Hajduch asks what an embedded observer can do if an apparently fresh event may already be determined somewhere in its world. Give the observer one contact per round, no route label and no repeat of the initial state. It has to act before the next outcome arrives.

**The detector's own uncertainty is a physical resource.** Against an early source that can remember the questions and adapt to the public past, extra time and private preparations have separate limits. Under the [classical timing contract](switch.md) with $m$ ports, $T$ completed comparisons and $B$ independent private bits, the best worst-case chance of retaining a false possibility is

$$
P[\mathrm{Binomial}(\min(B,\max(0,T-m)),1/2)<m].
$$

For 64 ports and 1% risk the boundary is 220 comparisons **and** 156 undisclosed bits. Fewer private bits cannot be repaired by waiting. A prewritten private tape reaches the same bound as supplying fresh fair choices. This test is sensitive to independence from a particular part of the world. It cannot certify native indeterminacy.

## Three different tasks on the same classical wiring

| Request at 64 possible addresses | First budget | Assumptions |
|---|---:|---|
| Predict the next display with 99% success | 193 probes | Scanner, uniform hidden address and polarity, independent wrong ports |
| Name both the route and sign with 99% success | 198 probes | Same ensemble, optimal adaptive policy. Best preassigned probes require 773 |
| Eliminate every route under fair replies with 99% probability | 220 probes | Never discard a possible fixed route. Best preassigned probes require 878 |

The [proofs](search.md) separate conditional guarantees, costs averaged over preparations, and performance given a particular hidden route. One successful forecast can precede reliable identification. The simulator tests were exact finite enumerations and model calculations.

**What a probe can manufacture.** A copy made before the intervention can give a perfect passive association. Place a switch after the fork and compare with its value carried back independently. A forecast is registered at tick two, the output appears at tick four, and feedback arrives at tick eight. An early copy then fails the association test on most trials. A copy made after the switch or one given advance access to the settings remains indistinguishable. [Contact and controls](switch.md)

**What a purely classical record cannot preserve under ordinary quantum mechanics.** A trusted reference can test whether the route preserves a quantum correlation under unknown common rotation. Three ordered spins suffice for the first nontrivial perfect-completeness test. A readable environmental copy of a logical label has a quantitative cost in joint return probability. This bounds physically available information in the specified theory. It does not answer whether the label had an unobservable cause. [Block bound and a counterexample from crossed wires](coherent.md)

**Why calibration needs a history.** A device choosing a mode once and one choosing anew can agree on the entire single-use channel. In a worked example one needs 274 trials for both error probabilities below 1% with a strict count threshold under renewal. With persistent faults the same test can miss more than 71% even after arbitrarily long observation. [Published nuclear spin comparison and finite-error analysis](stability.md)

## Next question

Can one local mechanism generate its own independent probes and separate a persistent fault from the physics of the source? In the [parallel collision experiment](../../../../quantum/energy_exchange/assembly/memory/sequence-plan.md), incoming packets carry a supplied correlation. A useful next test would swap the apparatus between statistically matched sources while keeping both prior records. Compare two-time joint records before and after the exchange, with a reference that is itself exposed to storage and transport errors. Keep the sources fixed across control and intervention. A violation of independence would be a physical result. A high success rate under assumed independence is conditional.
