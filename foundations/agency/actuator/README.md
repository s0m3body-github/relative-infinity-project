# Did I reverse the command, or did the world?

A receiver sends a pulse. A distant station reports the opposite sign. **No sequence of remote tests can tell which end reversed it** if the pulse always passes once through the receiver's actuator and once through the external path. Both reversals have exactly the same consequences for every future remote command.

Move a single pickup from one side of the actuator to the other. Compare the readings against the issued commands. **Even a pickup of unknown polarity works** if it keeps that polarity between readings. Its own reversal cancels in the product. Give it a new independent orientation on each use and identification drops back to chance.

[Original protocol](protocol.md) · [Chain and power predictions](chain-plan.md) · [Proofs](math.md) · [Evidence and replay](runs.md) · [Assumptions](inventory.json) · [Previous observer](../probes/README.md)

## A receiver can prepare for a decision it has yet to learn

Suppose the reading passes through a chain of unknown reference signs. The receiver can compare one adjacent pair per slot. Each comparison can fail or return a wrong sign. It needs the relation between the two ends.

**Read the interface where the counts of positive and negative replies are closest.** Repeat until the deadline. Under equal independent contact laws this rule is optimal for every finite number of slots. A stronger result emerged after the planned tests. The same acquisition policy is optimal for every finite terminal choice whose payoffs depend on the final sign. The observer can learn the stakes after collecting the evidence. It must keep enough information to use the evidence when the question arrives.

For two interfaces and five reliable returns, let the contact copy faithfully with probability 3/4 and otherwise supply a fair sign. Read each side twice. If one pair disagrees and the other agrees, spend the fifth reading on the disagreement. Correct decisions rise from **863/1024 to 463/512**, a gain of 6.15 percentage points over the best fixed schedule.

At 90% target accuracy, feedback saved readings in **31 of 32** comparisons with perfect availability. The other comparison tied. These are exact probability calculations. The larger examples give sufficient feedback budgets.

| Interfaces | Faithful fraction | Minimum fixed slots | Feedback slots | Status of feedback count |
|---:|---:|---:|---:|---|
| 2 | 7/8 | 4 | 4 | Minimum |
| 2 | 1/4 | 82 | 61 | Minimum |
| 16 | 1/2 | 330 | 157 | Minimum |
| 256 | 3/4 | 3,306 | 1,442 | Sufficient |
| 256 | 1/4 | 43,836 | 17,092 | Sufficient |

In the last example the best fixed schedule at 17,092 slots achieves only **50.003%**. The adaptive construction stops measuring each interface once the count difference reaches 16. The [large-chain calculation](math.md#how-many-comparisons) gives the leading costs for fixed schedules, schedules reacting only to missing replies and schedules reacting to the signs.

The result breaks if the contacts differ in quality. It also has a specific target. Learning about an individual link can require a different experiment.

## When the observer pays

Give the receiver a finite energy reserve and a maintenance reserve. It must produce a requested sign through its actuator and survive the final supply round. Every death counts. A comparator may schedule practice using time, reserves and missing replies, and use all signs for the final command.

* Charging the receiver one unit per reading made practice worthwhile in 596 of 1,920 single-pass comparisons. Charging three removed every strict gain. Across both prices and both terminal options, letting signs also control practice never increased success in 7,680 comparisons. Many starts still permitted five readings and delivery.
* Power the same pickup separately and keep the receiver's other costs. With one required pass, the first strict advantage from using signs during practice arrived at five slots. Give the observer the option of a second, more expensive traversal that cancels any reversal. Now feedback helped as early as **four**. The first calculation stopped on this counterexample. An independent calculation traced the gain to which side the observer read last.
* At three slots, starting from full reserves with one compulsory pass, a charged observer benefited from knowing **its own** actuator. Replacing the returned evidence with a statistically matched donor's left survival unchanged and pushed correct delivery below simply waiting. The [signed replay](runs.md#what-changed-at-the-fourth-reading) gives the costs and exact probabilities.

These are results about causal access, physical costs and supplied decision rules in a finite classical model. The receiver starts with a purpose, a clock, memory, a selector and a calibrated model of its observations. Preassigned private tickets suffice. The comparisons cannot establish consciousness, fundamental randomness or the origin of the purpose.

**Next test.** A stable reference makes the two-sided measurement possible. If the reference itself can drift, which additional contact lets a finite receiver distinguish a change in itself from a change in its measuring apparatus?
