# Can a receiver know when to trust its own control?

[Equations and proofs](math.md) · [Evidence and reproduction](runs.md) · [Assumptions](inventory.json) · [Earlier memory experiment](../retention/README.md)

A receiver has to deliver a locked answer. It can wait for a resource pulse or steer that pulse toward the reserve it needs. Steering on a bad guess can end its operation. Does the receiver need a more accurate guess, or a way to tell when to act?

**Three receivers guess the correct actuator setting equally often. Their survival rates differ because the same guesses come with different evidence of reliability.** The strongest receiver can distinguish a closed gate from a meaningful zero. The gate flag alone tells it nothing about which setting is correct.

| Local access | Correct actuator guess | Survival after a completed trip |
|---|---:|---:|
| One inversion before the gate and one after | 15/16 | 113/128 |
| Both inversions before the gate | 15/16 | 231/256 |
| Both before, plus gate status | 15/16 | 119/128 |
| Passive receipt without using the reading | — | 7/8 |

These values assume perfect trace retention, a stable hidden orientation, reliable transit and three energy remaining. The extra flag doubles the binary receiver's **gain over passive receipt** from 7/256 to 14/256. The first and last active values attain [sharp lower and upper bounds](math.md#sharp-bounds-on-the-value-of-confidence) at that guess accuracy and physical limit on confidence. The table concerns purchased trips. It is important to count how often a trip is purchased.

## Following the whole decision

The original switch is at site zero. The receiver travels L sites and receives the donor's answer at time t. A probe must get to the switch and back by the deadline. The receiver pays one body energy to launch, keeps its own challenge bit and can lose the entire delivery in transit. We compared the genuine switch, a fair replacement, and an extra sealed copy carried by the receiver.

* In [55 route comparisons](tracepath.json) an optional visit helped in 41. At 255/256 survival per crossing it helped in 30. A free copy with equal decay was at least as good in all 55. The visit beat a faster-decaying copy in 36.
* The switch can be read destructively or left intact. Both gave the same first decision. A later local inspection can tell them apart. A second body energy for dispatch eliminated the incentive to return.
* In the [hidden reversal experiment](envtrace.json), a random disturbance changes both the outgoing challenge and the actuator. The new reading adds zero information about the **original** wiring. It can still help control the **current** wiring. With a one-edge return at the first opportunity, a reliable trip helped at every wiring calibration. At 255/256 survival per crossing no purchase helped in this disturbed arm. [Full interval check](tracebound.json)
* Passing through the same local device twice cancels an unknown fixed orientation without learning it. This costs a second interaction. With one extra waiting slot, the original trace decays too quickly for this to help on the one-edge route. A slower-decaying trace restores the effect. [Two placements and controls](foldpath.json)

For perfectly matched wiring, a perfectly retained switch and one reliable edge, [row r6](replyflag.json) gives the following **optimized** two-pass results. The gate flag takes a second return line. The one-bit baseline here uses both inversions before the gate.

| Available return | Fraction launching | Conditional correct delivery | Correct delivery per birth |
|---|---:|---:|---:|
| No useful reply | 0 | 3704425/4718592 | 3704425/536870912 |
| Binary | 23/288 | 926465/1179648 | 926465/134217728 |
| Binary plus status | 13/96 | 464153/589824 | 464153/67108864 |

The qualifying event has probability 9/1024. Every other birth scores zero. The whole-population effects are small. A second lossy line can make a compulsory trip worse. Under equal per-edge reliability and sufficient fuel, an observer allowed to skip can always match or improve the binary score. [Why the optional comparison changes](math.md#what-changes-when-the-extra-wire-can-fail)

## Scope and next test

These are exact results for one classical control problem. The model supplies the objective, an optimized controller, a persistent relationship between two couplings, calibrated gate behaviour and timing. A pre-existing random tape reproduces the observations. They establish no need for quantum indeterminacy, subjective experience or a preference for survival.

The next test is to give the receiver a finite fuel stock shared across tasks and an orientation that may change between passes. Let it learn from its own local consequences whether the flag justifies the extra line. Keep a controller that sees only the probe records as a control. Count failed attempts from birth and test a change of orientation before providing feedback.
