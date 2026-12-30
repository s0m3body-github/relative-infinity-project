# Can the same decision use a learned correction and an unpredictable signal?

**In this model a learner with noisy observations beats every list of eight connections chosen in advance, even when the list gets perfect readings.** This is a calculation with ideal pairs of spins and classical controllers. It suggests a way to challenge an explanation in which all the usable quantum uncertainty is confined to the occasions when the controller ignores its memory.

[Agency](../../README.md) · [Plan](plan.md) · [Proof and assumptions](proof.md) · [Cost of choosing in advance](inspection.md) · [Reproduction](reproduce.md) · [Human comparison](../../aspect/control/README.md) · [Many readers](sharing.md) · [What survives a decision?](delay.md)

## A receiver that can change its mind

A link carries a bit. The link may reverse its sign. A receiver can send a known pilot through the link, read the answer and store a correction for later use. The receiver needs just one stored sign per link.

Give it 32 links. Each starts with its own independent fair sign. For each link, nine initial probes set a majority. Every probe has an independent one-in-eight chance of an erroneous reading. After training, four randomly chosen signs reverse. The receiver sees no change indicator. It gets one more probe per link, followed by five extra probes on each of eight distinct links. It chooses disagreements first and breaks ties uniformly. On each rechecked link the new majority replaces the original. It keeps the rest. The extra observations cost the same wherever they go.

Only then does a uniform choice specify which link carries a spin outcome. Its corrected value decides which of two cells to toggle first. Both cells finish on. A latch remembers which cell was on at the intermediate step and directs a later operation after the immediate input has cleared. **The final task result never changes.** We score the later operation against another station's reading.

![Scores at every budget from zero to 32 rechecks with four hidden reversals](comparison.svg)

| Strategy at eight rechecks | Expected score |
|---|---:|
| Retain all initial marks | 2.111 |
| Replace them all with the single screening reading | 2.121 |
| Borrow another independent receiver's list | 2.267 |
| Best possible list chosen before the screen, with extra information and perfect rechecks | **2.405** |
| Choose disagreements first, with noisy rechecks | **2.698** |
| Best adaptive inspection with extra information and perfect rechecks | 2.731 |
| Told which four signs reversed, using the original noisy update rule | 2.795 |

All ordinary strategies have 360 probe slots. A strategy may ignore a reading. The last row has access to the actual changed set, a stronger gift than perfect readings of a chosen subset. The noisy learner rechecks 3.393 of the four changed links on average and finishes with a correct sign on 97.69% of links. The [complete grid](learn.json) ranges from zero to 32 reversals, with different noise and probe budgets. For four reversals the learner first clears 2.5 at five purchases. From two through 24 it beats even the perfect advance list. The [inspection calculation](inspection.md) also finds a case in which it pays to investigate a link that looks healthy.

## How to challenge a split explanation

Independently and secretly reverse the pilot readings together, flip the chosen memory, and flip each of the two travelling spin outcomes. Preserve separate copies of the four flips for a comparison after both operations commit. Use two independent settings at each station. Score the parity of the two operations, undoing the four flips and the specified sign for the setting pair. The score is four times mean signed agreement. The [timing and isolation assumptions](proof.md) determine what this can establish.

For a fixed controller and other causes, ask whether reversing **any one** of the three left inputs always reverses the chosen operation, at both measurement settings. Require the right station to respond to its wire at both settings as well. If every preparation lacks at least one of these responses, or its source admits ordinary local answers, the conditional quantum model gives at most **2.5**. This includes mixtures in which different preparations supply the two failures. The ideal quantum maximum is about 2.828.

At 2.698 the [bound](proof.md) requires at least **0.602** of a fair bit's variance on average from the left source on fully responsive, Bell-nonlocal preparations, counting zero elsewhere. The guarantee depends on the specified prior. It does not identify individual unpredictable trials. The 2.405 result needs additional calibration of the physical links. A simple noiseless pilot and a parity gate could clear 2.5 without ever learning where to look.

**When did the useful evidence enter?** Invert only the final five-probe bursts instead of the full pilot history. The same receiver scores **0.684**. A uniform deployment has only a one-in-four chance to use a rechecked link. The high first result cannot be credited entirely to the latest revision. This control keeps every launch.

## Implications for Hajduch's proposal

The calculation concerns the participation of an uncertain event in an internal choice. It does not establish that the outcome was unsettled given the entire universe. A simulator allowed a message about the remote setting reproduces the maximum using prewritten signs. A backup path can also reproduce it after the intended latch has been erased. [The counterexamples](proof.md#how-the-test-can-be-fooled) specify the extra access.

We have no spin experiment with this receiver and no evidence that the controller experiences anything. A [human judgment of control](../../aspect/control/README.md) is a separate observation. Whether the responding parts form one experiencing individual is still open. Keep the distinction between copying a record and [assuming a copy of a person](../../aspect/individual.md).

## Can several readers share the same success?

[One classical result can serve any number of readers](sharing.md) when they all receive the same question. With two independent requests the best mean falls to 2.414. [Sealing the first answer before drawing the second question](delay.md) separates a device retaining any classical data from one that can still measure a quantum system. With one hidden reversal the noisy receiver reaches 2.253 against the perfect classical-record ceiling of 2.236. Four reversals erase that advantage.

[Did the same preparation support both decisions?](after/README.md) A mixture of devices that each exceed two at only one stage can reproduce seven reported pairs of photon scores with fitted output errors. A weighted comparison, a private change to the stored mark and a physical replacement of the remaining spin challenge this explanation.
