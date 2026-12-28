# Can a learner act on its own thinking while its task performance stays fixed?

[Agency](../README.md) · [First prediction](protocol.md) · [Resampling](renewal-plan.md) · [Control discovery](control-plan.md) · [Derivation](math.md) · [Evidence and reproduction](runs.md) · [Assumptions](inventory.json)

**Changing one stored judgement altered what three learners did together, even though no single learner's final action statistics changed.** The effect was invisible in every pair of final actions too. A second design displayed the same judgements and produced exactly the same ordinary behaviour. Changing the display in that design had no effect. The difference was which signal actually controlled the next decision.

This is a finite model of self-monitoring. Martin Hajduch proposes that genuine quantum uncertainty participating in ongoing computation gives rise to a subject capable of experiencing that computation. In his conjecture free will requires both an open alternative and a conscious subject who makes the decision. There is **no proposed increase in intelligence**. The model tests access to a computation and control over its continuation. We have no test here for the experience of being the learner.

## What the learner actually does

Imagine making a judgement from two pieces of evidence, one favourable and the other unfavourable. The learner acts on the first piece provisionally. It then considers both, commits its final classification and learns from a teacher. It stores one bit answering **did I change my mind?** That bit regulates whether a new proposal can change which piece of evidence it considers first next time.

| Step | Information that reaches the next step |
|---|---|
| First arrival | One signed contribution fixes the provisional answer |
| Second arrival | The sum fixes the completed answer |
| Internal comparison | Only the two answers reach the comparator |
| Decision | A stored preference, the returned comparison bit and the new proposal set the next order |
| Learning | Both cues, the completed calculation and the subsequent teacher signal update four weights |

The comparator never sees the settings of the quantum apparatus, the teaching label or a route identifier. A separate control taps the order wire to reconstruct the same judgement independently. It can ignore the displayed report. A third control dispenses with the learner altogether on specially chosen inputs.

In the [online learning study](selfread.json), reversing the order changed **65,577 of 131,072** provisional answers. All eight arrangements produced exactly the same completed logits, labels and weight updates at every step. Correct answers on the reserved examples rose from 27,995 to 31,222 out of 32,768 equally across arrangements. Two contributions added in either order give the same sum. This deliberate symmetry lets us change the history of the computation while holding the task fixed. An early deadline removes that protection.

Inverting the stored report on each trial separately changed **101,626** next orders. It changed whether a proposal could matter on every trial. Replaying the same raw inputs preserved the path. Supplying the reports of a different learner changed 8,779 orders. The bypass reproduced the ordinary path exactly. These simulations used generated classical inputs. The following comparison calculates quantum probabilities explicitly.

## Can the learner itself find the effective line?

[Give it a probe](control.md) that can invert the displayed judgement once, and let it observe its next action. One of two identical lines secretly governs that action. Then give the learner a reason to redirect its next computation and permission to change just one line. The selector has to commit before the next evidence arrives. Which line should it choose?

| Information available at commitment | Best chance of finding the effective line |
|---|---:|
| Ordinary behaviour without intervention | 50% |
| Invert every report, then forget it | 50% |
| Choose when to intervene, then forget the report | 71.875% |
| Intervene and keep one report bit | 93.75% |

These are exact model probabilities at a fixed fair wiring, reliable return and proposal probability 7/8. Selective probing leaves evidence in the resulting action. With one retained bit the controller actually changes the next order on 82.03125% of trials. An independent fair rewiring before use brings identification back to chance. [All 100 conditions](actuator.json) use a supplied objective. An ordinary prewritten source with the same local input law gives the same benefit.

## One report, three separated sites

Three sites receive shares of an entangled triple. Each uses its own local measurement outcome to choose its first order. They cannot communicate until commitment. Both orders complete the task. On a calibrated conflict cue one order causes the learner to revise its judgement. Only a revision opens the next choice under the initial preference. At each site three additional independent fair bits supply a positive proposal if any of them is one.

Consider the **final order bits alone**, at matched measurement settings. The normalized Mermin statistic is bounded by 0.5 in magnitude for local classical instructions independent of the settings. It is a test of the joint distribution. It never enters the learner or its training objective.

| Arrangement | Ordinary statistic | After inverting one report | Change in joint distribution¹ |
|---|---:|---:|---:|
| Report controls the next order | 0.668945 | −0.670898 | 0.669922 |
| Display with an independent control path | 0.668945 | 0.668945 | 0 |
| Wire carrying the order directly, no learner | 0.668945 | 0.668945 | 0 |
| Independent fair donor reports | −0.000977 | −0.000977 | 0 |
| Return misses the deadline | −0.500000 | −0.500000 | 0 |

¹ Total variation distance for any of the four settings. In the wire and missing-return controls the perturbation reaches no active input. Recording the earlier order as well would allow a local observer to see more. No outcome was discarded. [Full results](veto.json) · [Exact classical boundary](math.md#does-the-ordinary-statistic-miss-a-stronger-test)

This separates two questions. Even a bare wire can transmit correlations that challenge local classical instructions. Only intervention on the actual feedback path reveals which internal record the learner used. An unrestricted central simulator can reproduce these observations, and a laboratory with an extra timely setting can imitate the joint score.

## When does a new choice override an earlier one?

Hold the first measurement results fixed and replace all later inputs with an independent draw from the same law. How often does a site's final action change? Now try the reverse intervention. Fix the later inputs and change the first bit. Can the two initial alternatives still lead to different actions?

| Later inputs used to invert or preserve the returned bits | Probability a site's action changes on resampling | Joint statistic | Does each initial bit still matter at fixed later inputs? |
|---|---:|---:|---|
| No inversions | 0 | 1 | Yes |
| Three independent fair inversions | 1/2 | 0 | Yes |
| Fair inversions constrained to even total parity | 1/2 | 1 | Yes |

The last row works with two ordinary shared random bits prepared in advance. Any two participants' inversion histories can look independent. The third inversion cancels their joint effect. The results persist through the [256-return test](renew.json). The [proof](math.md#how-much-influence-can-later-choices-have) bounds how often a decision can actually become independent of the earlier bit under the specified access restrictions.

**Unpredictability depends on whose information counts.** In the first live three-bit experiment an observer knowing only the setting guesses a site's next action correctly with probability 9/16. One knowing the report can attain 15/16. One also knowing the proposal is certain. An apparently open decision can be fixed in a larger description. This is the distinction between an unknown fact and an undetermined event in [Hajduch's thesis](../../../research.md#hajduchs-thesis).

## Where this leaves brains and artificial agents

The [next experiment](../reasons/README.md) learns a probe and a response from trial receipts and tests a first decision after both need and wiring change. It keeps the criterion of success external. Learning when a revision deserves a veto in an ongoing classification task remains open.

[Digital logic](https://computationstructures.org/notes/digitalabstraction/notes.html) restores degraded levels. [Primate retinal circuits](https://www.nature.com/articles/s41467-024-48750-y) can suppress individual photon responses too. The useful comparison is which fluctuations enter a computation, how far they travel and which subsequent decisions depend on the returning record. Report the physical origin of each input separately. Measured neural variability alone does not establish a quantum origin.

In [human propofol recordings](https://pubmed.ncbi.nlm.nih.gov/32398367/), activity in primary auditory cortex could persist as higher-order responses weakened. [Repeated awakenings](https://pubmed.ncbi.nlm.nih.gov/40993159/) challenge a simple ranking by complexity. Of 52 attempts, 23 gave no usable report. The [earlier audit](../reports.md) keeps these apart from the five reports of no experience. Neither study identifies individual quantum alternatives in a human feedback loop.

The next test should let the learner discover **when** a revision deserves a veto, with no supplied instruction to change the next order. Hold task accuracy and the distribution of observable actions fixed wherever possible. Compare a learned policy with an independent duplicate, a replay of the raw alternatives, and a monitor that faithfully describes decisions it cannot change. Require a later cost for bypassing control under a reserved intervention. Before comparing biological and artificial systems, specify matched inputs, timing, resource budgets and which causal interventions are actually feasible. No ranking of consciousness follows from the present experiment.
