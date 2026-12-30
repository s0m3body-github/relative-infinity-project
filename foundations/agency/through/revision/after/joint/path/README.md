# Did the quantum signal cross the tested path?

**A spare spin defeats the earlier reversal test.** A device can keep its original spin on another route, send a spare through the switch, and use the spare's response to correct its later answer. At the previous two-type boundary this reproduces every ordinary, reversed and reset probability. A locally entangled probe can also handle either single-axis sign change.

[Follow-up on optical returns](echo/README.md) shows that the exchange bit alone can enable a bypass. It also gives sufficient limits on the field reaching the reader.

[Earlier experiment](../README.md) · [What the new bound rules out](bound.md) · [Procedure and cost](protocol.md) · [Photon evidence](photons.md) · [Replay](reproduce.md)

![Comparison of spare probes under six interventions, and launch budgets under three noise models](comparison.svg)

## A stronger intervention

After the first action is committed, secretly choose whether to exchange the two measurement axes and independently whether to invert each sign. Give the receiver its usual delayed question. Translate its answer back into the original frame only after commitment. The eight choices force both logical questions to use the same contribution from any hidden memory.

The [proof](bound.md) allows an arbitrary extra quantum connection. It bounds a mixture of preparations in which at least one of the following explanations applies.

* The first comparison stays at or below the Bell limit.
* The second comparison stays at or below the Bell limit.
* For at least one first question, the travelling qubit and the distant station can be prepared independently in each term of a mixture, even though the receiver can hold their joint purification.

A score above the bound requires some common preparation weight outside all three explanations. The operation must really be private and act just once on one qubit. [Leaking its setting](protocol.md#an-intervention-to-reserve-before-measurement) allows the bypass to recover the full score.

**Use three terms if the source of noise is unclear.** At 99% uniform visibility and five delivery links, its forecast is 33.40 million launches for each of the three tested noise models. If an independent calibration supports noise confined to the distant sign, including the product of the two local answers reduces the forecast to 4.49 million. With two noisy local reports the four-term test loses its margin. Both fail the 1% axis-reversal stress at these settings. These are [conditional budgets](protocol.md#scoring-and-cost), with no observation of this switch yet.

## What can persist?

A private bit can conceal the quantum connection from someone who sees only the travelling and distant systems. Give the later reader that bit and the full score returns. Give another reader the same physical interfaces and it can perform the same operations. A score can therefore constrain what information crossed the boundary while leaving the number of experiencing subjects undecided.

This is a test of a physical prerequisite suggested by Hajduch's question about uncertainty in an individual's activity. It assumes quantum mechanics within each prior. It does not establish experience, personal identity or fundamental indeterminism. Related research on [quantum memory verification](https://arxiv.org/abs/1710.04710) and an [atomic memory experiment](https://arxiv.org/abs/2104.14723) motivates examining precisely what the test must trust. Neither is a measurement of this protocol.

## What to measure next

Calibrate the switch in random order, verify a single admitted carrier and check unused modes, return fields and timing for leakage. Before selecting a score, measure how often the two delivered signs are wrong together. The [25 published photon observations](photons.md) have a separate lesson. Unequal collection can change the observed correlations, and the reported source visibilities alone cannot determine that bias.
