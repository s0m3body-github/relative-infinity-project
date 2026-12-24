# Why a nearly stationary sphere still needs angular impulse

24 December 2026 · [Four spatial instruments](spatial.md) · [Returned comparison](torque_results.json) · [Onset calculation](onset.md) · [Runs](runs.md)

**The rotation from rest and the impulse after a kick give different answers.** The 574-link operator suppresses the rest signal in a well resolved sphere. With a kick it leaves a larger discrepancy than the original 62 links at both tested radii. Its sign reverses with the kick. This result is for the prescribed source at a fixed centre in the lattice rest frame. The total includes the specified static subtraction. A physical way to supply that impulse remains open.

## Fixed controls

The 349 jobs reproduced all 1,392 mechanical controls, 240 earlier release comparisons and 208 direct four-instrument controls. The largest normalized differences were 4.11 × 10⁻¹⁵, 4.56 × 10⁻¹⁵ and 1.73 × 10⁻¹⁶ respectively. The three spatial tests passed. Across the complete histories the largest change of angular reading from replacing the calibration was 1.02432 × 10⁻⁶. Removing the travelling copies then changed readings by at most 3.28 × 10⁻¹⁶ and removing the held copies by at most 9.55 × 10⁻¹². These are differences between numerical histories.

Keep n = 512, the original clock, the smaller inertia, eight-site stress, spherical density, [001] and the isolated calibration and field. Each entry is the signed excursion of largest magnitude. The mechanical column measures q ∧ v divided by Ω. The three impulse columns are cumulative spatial discrepancies for the adjusted orbital moment and four-site component interpolation, divided by MΩ in tensor coordinates.

| Links | Radius | Mechanical from rest | Impulse from rest | Forward | Reverse |
|---|---|---:|---:|---:|---:|
| 62 | 1/16 | +1.267 × 10⁻¹⁰ | +1.276 × 10⁻¹⁰ | +3.6554 × 10⁻⁸ | −3.6554 × 10⁻⁸ |
| 574 full | 1/16 | +2.736 × 10⁻¹³ | +2.956 × 10⁻¹³ | +2.9901 × 10⁻⁷ | −2.9901 × 10⁻⁷ |
| 62 | 1/32 | +3.904 × 10⁻⁹ | +4.519 × 10⁻⁹ | −1.5518 × 10⁻⁷ | +1.5935 × 10⁻⁷ |
| 574 full | 1/32 | −1.165 × 10⁻¹⁰ | −1.260 × 10⁻¹⁰ | +7.8021 × 10⁻⁷ | −7.8021 × 10⁻⁷ |

At 1/16 the full operator's final source impulses are +2.99009946 × 10⁻⁷ and −2.99009847 × 10⁻⁷. The respective static terms both round to −4.858 × 10⁻¹⁴. At 1/32 they both round to −2.174 × 10⁻¹¹. The source accounts for the change of sign. The wider forward case also shows strong instrument dependence. With the raw orbital generator the two-site and four-site readings are +3.2984 × 10⁻⁵ and +4.7265 × 10⁻⁵. Adjusting only the orbital part of the two-site instrument gives −1.3982 × 10⁻⁵.

## A limit on explanations by a spatial instrument alone

The [350-job study](onset_results.json) checks two tick lengths on each of 348 inputs and two inertias. All three tests passed. Combining the two signs with the tilted rest removes the terms odd in the kick. At tick one the coefficient linear in the tick length depends only on the velocity subtraction C₁ and the two inertias. A shared linear spatial instrument can change the cubic coefficient. [Eliminating that coefficient](onset.md) bounds the maximum of the six readings for any instrument in this class. This argument assumes instantaneous, time-independent action within each field channel, held fixed across the two numerical clocks.

In 541 of 696 cases the computed lower bound exceeds 10⁻¹⁰. The same 541 exceed it after the specified sensitivity allowance on B and C₁. The count includes all 120 two-site placements and none of the 96 [111] symmetry controls. The largest bound is 1.11343 × 10⁻⁴ on the 64-cell full operator at 1/32 with two-site stress and the smaller inertia. Residuals of the eliminated coefficient times the original tick are below 3.79 × 10⁻¹⁸ even with altered stress rotation. The sensitivity allowance is a numerical check. It is not a rigorous enclosure of the calibration.

For the two full-operator examples above the bounds are only 6.792 × 10⁻¹⁵ and 4.843 × 10⁻¹². At tick one the odd impulses are already −1.844 × 10⁻¹⁰ and −7.341 × 10⁻⁸ with the original clock. They have the opposite sign to the eventual forward peaks. The bound leaves these examples unresolved.

The [regression](torque_regression.json) passed all 980 simulator tests. The ideal and stage-survival measurement and parity summaries agree with the [preceding run](fixed_regression.json), including the gaps. A change to this angular instrument does not alter any of those scores.

## What contributes at the first return?

Let p be the tilted initial tensor, z the velocity from the forward impulse alone, wᵢ = −MΩ²pᵢ/(M−Bᵢ), and gᵢ = (MΩ²+Dᵢ)/(M−Bᵢ). At tick one the incoming velocities are δw ± z. The acceleration is w − δ²gw ∓ δgz, where g acts diagonally. Denote the held scalar contraction by H and the unpropagated stress contraction by W with the source rotation and detector combined as in the [field calculation](../rotation/flux/derivation.md). For the odd impulse (J₊−J₋)/2, the three field terms in units of δ²/(MΩ) are

    density       pᵀ H z
    momentum      0
    stress        zᵀ W (w − δ²gw) − δ² wᵀ W (gz).

For each static term subtract y ∧ (C z) + z ∧ (C y), with (y,C) equal to (p+δ²w,C₀) and (w,C₁). The momentum channel has no earlier velocity to return yet. Later it can contribute with either sign. The [comparison](higher.md) checks this formula against the retarded solution and records all five terms at the first return, odd peak and end. The force, preparation and mechanical calibration are unchanged. Keep the failed prompt and storage predictions in the [binary comparison](../../../status.md) throughout.

## Twelve instruments on the same motion

The [349-job comparison](moment_results.json) has no flags. All eight predicted reductions passed. Each of the 1,392 absolute odd peaks fell with the extended orbital moment alone and with both changes together. Longer component interpolation alone improved only 30. Only eight of the combined odd peaks reached 10⁻¹⁰ or less. All original readings reproduced to 2.11 × 10⁻¹⁵. The first-return formula agreed within 3.07 × 10⁻¹⁸.

For the full operator at 512, original clock and smaller inertia the signed forward peaks are

| Radius | Adjusted four-site | Longer component alone | Extended moment alone | Both |
|---|---:|---:|---:|---:|
| 1/16 | +2.9901 × 10⁻⁷ | +3.1471 × 10⁻⁷ | −1.3388 × 10⁻⁸ | +2.3145 × 10⁻⁹ |
| 1/32 | +7.8021 × 10⁻⁷ | +8.2893 × 10⁻⁷ | −8.6266 × 10⁻⁸ | −5.7968 × 10⁻⁸ |

With both changes the wider odd signal begins at −9.039 × 10⁻¹² and peaks at the last tick, 283. Momentum contributes +3.136 × 10⁻⁹ against density −8.212 × 10⁻¹⁰. The narrow signal instead peaks at tick 6, with density −7.698 × 10⁻⁸ and momentum +1.903 × 10⁻⁸. Its end value is only −6.777 × 10⁻⁹. A sign reversal on a fixed motion shows sensitivity to the readout. The [homogeneous expansion control](../../../expansion/protocol.md) supplies no direct torque, and the lattice experiment has no assigned SI duration.
