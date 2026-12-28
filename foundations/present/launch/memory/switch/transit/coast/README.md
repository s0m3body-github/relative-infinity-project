# Can travel replace a shaped clock contact?

**28 December 2026** · [Mechanical timing](timing.md) · [Minimum gain](synthesis.md) · [Runs](runs.md) · [Assumptions](inventory.json)

A clock has made either zero or seven extra units of isolated evolution. Its central phase has been aligned in both cases. The outgoing disturbance writes a physical record into eight springs. The receiver has to report which history it encountered, or leave its answer blank. The [earlier instrument](../veto/README.md) sent two moving bodies through differently shaped contacts. Here we gave both bodies the same contact and varied how they got there.

**A return spring kept the same 113 of 128 histories correct across all nine speed and mesh settings. Straight approaches kept only 26.** The original shaped pair also kept 113. A single direct receiver did better on these new histories, keeping 125. The value of the pair appears when a reliable refusal is important, as in the older error cases.

## Let motion set the time

Launch each carrier backwards into a harmonic well. It returns to the mouth in half a period. A faster launch sends the carrier farther into the track and leaves the time of return unchanged. The two returns are set slightly apart. Only the two rounded exit marks reach the gate, which waits for both and reports a shared nonzero sign.

| Receiver | Correct at nominal speed, coarse / middle / fine | Same histories correct throughout the nine settings |
|---|---:|---:|
| Single direct contact | 127 / 125 / 125 | 125 |
| Simultaneous copies | 125 / 125 / 125 | 125 |
| Original shaped contacts | 115 / 114 / 114 | 113 |
| Straight approaches | 113 / 114 / 114 | 26 |
| Two return frequencies | 113 / 114 / 114 | 113 |
| One frequency and a short straight tail | 113 / 114 / 114 | 113 |
| Short returns with reversed odd attachments | 113 / 114 / 114 | 113 |
| Short returns with unchanged attachments | 57 / 57 / 57 | 57 |

The first seven rows had no errors at nominal speed. All their remaining nominal responses were blanks. For the straight paths, a 1% speed decrease gave 29 wrong on each mesh and a 1% increase gave 37. The matched return tracks avoided those wrong answers. Changing the return **frequency** by −1% or +1% at fixed nominal speed gave 30 or 37 wrong on the coarse grid. We exchanged a velocity calibration for a clock calibration. In the shared-frequency design, replacing the second well calibration by a short straight tail changed one decision in one of the nine groups.

At nominal speed the shaped and delayed pairs differed on just two coarse decisions and agreed on both finer meshes. The labels of the two ports matter. The earlier arrival sees the negative phase shift while the first shaped contact targets the positive derivative. A comparison in physical wire order can show very different individual words even when the agreement gate gives the same answer.

The [independent replay](portable.json) matched positive shift to positive shift. The delayed and shaped pairs were right on **exactly the same 113 histories** across all nine settings. Yet at nominal speed their two marks differed on 31, 27 and 28 of 128 histories, respectively, in order of increasing resolution. Even on the finest mesh, where all final decisions agreed, a later read of the stored marks could distinguish the instruments.

On the previous error at 53.40625 and +0.072 the delayed pair abstained at both pitches. At 53.1875 and +0.075 it abstained on all seven pitches, losing the one correct result along with the six errors. Giving the shaped pair the compensating phases restored the six mistakes. On the new histories simply reversing the two arrival phases of the shaped contacts increased blanks from 2 to 37 at pitch 1/64 and from 3 to 37 at both finer pitches.

## A shorter wait leaves a trace

Removing half the common waiting period flips the odd spring coordinates. Reversing their mechanical attachments restores the full interaction, including reaction. Across all nine settings **every individual meter word survived**. At nominal speed, the last arrival moved from about 50.33 to 37.76 time units after release. The common wait was halved. The full experiment still includes the contact.

A later reference triggered by each exit can see opposite spring displacements. At the same later simulation time those displacements agree after free evolution. The [derivation](timing.md) explains why both statements hold and when a quadratic return track is uniquely required.

## Matching the words as well as the decisions

The second experiment used the earlier two-contact cohort on its two original meshes. The first experiment above used new histories. The counts address different questions.

We derived a [minimum-gain construction](synthesis.md) for reproducing the entire linear timing response by combining ordinary delayed measurements. Each output requires 32 distinct phases at that minimum. Both use a common contact about 3.08% stronger than the original. The 64 carriers share the original signal energy and kinetic budget.

| On the old histories | Largest impulse discrepancy, coarse / fine | Differing pairs of marks, coarse / fine | Correct decisions, coarse / fine |
|---|---:|---:|---:|
| Ordinary shifts matched by phase | 0.640 / 0.637 | 29 / 31 | 111 / 112 |
| 32 delays per channel at minimum gain | 0.002695 / 0.002679 | 0 / 0 | 112 / 112 |
| Same delays, original gain | 1.036 / 1.051 | 57 / 62 | 112 / 112 |
| Minimum gain with +1% frequency error | 41.58 / 41.21 | 123 / 123 | 74 / 75 |

The shaped target gave 112 correct, 16 blanks and no errors per mesh. At minimum gain, adding the impulses before rounding reproduced every target word in both samples. Rounding each contribution first changed 41 and 40 pairs of marks while preserving the same aggregate decision counts. The unboosted design also preserved the target decisions even as its individual marks changed.

The exact result covers the leading quadratic reading. The finite-response agreement is a numerical finding on the stated inputs. It costs extra banks, return tracks, calibrated signs and analog storage. A match at this gate cannot remove those physical differences from the world. The experiments establish no preferred present, laboratory result or empirical gain in the universal simulator.
