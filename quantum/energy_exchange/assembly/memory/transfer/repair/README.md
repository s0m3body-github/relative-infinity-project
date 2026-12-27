# Can a moving memory repair itself?

**Yes, for a finite time under a specified kind of damage.** In the [four-body experiment](../README.md) a quantum state travels through a changing set of particles. Now each body can check its own internal spins after an encounter, correct a disturbance and keep the evidence locally. All four use the same operation. No one tells them which spin was damaged or which body currently carries the memory.

The mechanism needs a prepared code, spare physical states and reliable local interactions. It can fail because of the timing of an otherwise perfect repair.

[Collision and minimum size](block.md) · [When an extra check hurts](schedule.md) · [Where the record goes](store.md) · [Evidence and reproduction](runs.md) · [Assumptions](inventory.json)

[Can a disturbance come back and undo itself?](bath/README.md) With a conserved passing spin the original four-spin system can return without check bits at a particular time. Two such carriers can leave entangled even when the four spins start completely mixed. Independent fresh disturbances remain a separate problem.

## The comparison

Give each moving body seven spins. When two bodies meet, corresponding spins undergo the [old collision](../gate.md) in parallel. The spins within one body encode one quantum state using the [Steane code](https://errorcorrectionzoo.org/c/steane). Three local checks yield a number from 0 to 7, called the syndrome. If exactly one spin has suffered a phase flip, the number identifies it. A fixed gate reverses that flip. It never needs to know the stored state.

At each crossing, each participating physical spin independently suffers a phase flip with probability $r$ after the gate. The table gives **Bell fidelity** after twelve periods. Half of a maximally entangled pair enters the motion. The other half stays isolated. A score of 1 means perfect recovery of their joint state. A completely lost input gives 0.25.

| When the device checks | Initially blank check bits | $r=0.01$% | $r=0.1$% | $r=1$% |
|---|---:|---:|---:|---:|
| Original one-spin bodies, no checks | 0 | 0.984189 | 0.857483 | 0.359190 |
| Seven spins, receiver only | 6 | 0.995104 | 0.770984 | 0.254317 |
| End of every period | 270 | 0.999444 | 0.949999 | 0.265997 |
| Every encounter, separate blanks | 936 | 0.999966 | 0.996664 | 0.744086 |
| Every encounter, compact storage | 88 / 176 / 464 | ≥0.999846 | ≥0.996507 | ≥0.743842 |

The three compact budgets correspond to the columns in order. Each uses the smallest common capacity in the tested family with overflow probability at most 0.001. The lower bounds debit every overflow. [All rates and both readings](flight.json) · [All period choices](schedule.json) · [Finite storage bounds](store.json)

These are equal probabilities of a fault **per physical spin per encounter**. Encoding increases both exposure and apparatus. There are 28 transport spins instead of four, including 24 extra initialized spins for encoding, and 1,092 pair gates instead of 156. Check bits in the table are additional. Counters for the period schedule, readout hardware and implementation of the storage permutation are separate costs. All correction operations are ideal.

## Two surprises

**More checking can be worse.** At 0.1%, checking after period 11 and at the receiver gives 0.790418. Add a check after period 9 and the score falls to 0.709035. Two errors which would have ended up on an irrelevant body can become a logical error on the body carrying the state. The [two-fault reconstruction](schedule.md) exhibits both directions of the effect.

**A fresh blank at every encounter is expensive.** At 0.1% even a long run has few nonzero check results. Each body can cycle the same three working bits through a [finite reversible store](store.md). The apparatus has no global clock, remote controller, eraser or external stream of fresh memories. Once the store fills or the oldest result returns, a dirty bit can affect the next repair. At 5% the common compact design already costs 968 bits at the stated overflow target.

## What survives

The separate eleven-period experiment asks only for the sign of a three-body parity at a single detector. At 0.1% the original sign is right 87.63% of the time. Checking after every encounter raises that to 99.70% with separate blanks. A correct sign alone would leave open the fate of superpositions, which is why the reference test matters.

If all seven spins of one body flip together, its checks stay silent and the entire advantage disappears. Replacing a whole body when it alone holds the logical state also defeats this design. No repair changes the [selected trajectory or its launch tolerance](../ring.md).

For the [atom question](../../../README.md), this separates stability from active maintenance. A fixed rule can keep an earlier state usable without training or deciding which future to prefer. Here we supplied the encoding, route, recovery and initial cleanliness. The particles have not learned them. This is a mathematical example of local feedback, with no evidence about atomic binding, the origin of randomness or subjective experience.
