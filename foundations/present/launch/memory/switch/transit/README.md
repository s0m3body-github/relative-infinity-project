# Can a clock reveal its history to a moving receiver?

**28 December 2026 · [Two launch tests](protocol.md) · [Internal motion](internal-plan.md) · [Refinement](mesh-plan.md) · [Evidence](runs.md) · [Assumptions](inventory.json)**

Give one clock about one extra turn before attaching a receiver. Align the central phase so that simply looking at the dial gives the same answer in both cases. The outgoing disturbance writes different motions into eight springs in the receiver. Can a passing mass read this history if its launch speed is uncertain?

**The same 126 of 128 histories were identified correctly at three tested speeds** on the new guided trials at pitch 1/64. Each setting left two undecided, with no wrong answers. The detector used the direction in which two parts of one body moved relative to each other. A common sideways push drops out of their difference. An error in their initial relative motion still matters.

The [next experiment](veto/README.md) asks when two physical marks can warn of a misleading reading. Three moving parts also reject a launch gradient exactly for one collective meter. A change in the order of rounding makes a perfect coarse score disappear under refinement.

## Three steps from the earlier clock

The [earlier design](../balance.md) compared outgoing energies on two tracks. A common 1% speed increase cut its score from 120 to 91. We made new releases and tested the following alternatives on identical inputs. The table shows correct counts out of 128 on this first new set. The guided test below uses a second set.

| Detector on the first new set | 1% slower | Nominal | 1% faster |
|---|---:|---:|---:|
| Original two tracks | 115 | 121 | 90 |
| Smooth endpoints without timing compensation | 118 | 121 | 90 |
| Compensated tracks, equal incoming energies | 121 | 121 | 120 |
| Compensated tracks, equal speeds at fixed mass | 121 | 121 | 120 |
| Only the second mass changes speed at fixed mass | 64 | 121 | 64 |
| One mass, lateral momentum at fixed mass | 122 | 121 | 121 |

**Change where the springs act.** The [first derivation](derivation.md) makes the leading work insensitive to a small speed error by cancelling its first derivative at the design speed. The new shape gives the old target at nominal speed. Cancelling the second derivative too reduced the linear timing error but made the chosen coupling physically unacceptable. Both designs using that stronger constraint have a negative stiffness direction. Matching derivatives to any finite order is mathematically possible. Exact nonzero constant work over an open speed interval is impossible at first order for this class of returning contacts.

**Change what the mass carries.** An unmatched 1% speed increase at fixed mass introduces an incoming energy difference of 1,005 detector units. The sign of this bias decided every answer. A single body's lateral momentum avoids that subtraction. This removes a second track, a matched bank and an ideal splitter. It also requires an axis. A tilt of just $+10^{-4}$ rad gave 83 correct and the opposite tilt gave 89. At nominal incidence, 119 histories were right at all three tested forward speeds.

**Change whose motion the detector reads.** Two guided parts share one memory and the original total mass. Their relative lateral motion carries the answer. A track can exert a transverse force with a nonzero spatial average even though both endpoints are off. That restores access to the energy of each spring irrespective of its phase. The [second derivation](internal.md) shows that the available first-order forms increase from 128 to all 136 independent entries of a symmetric quadratic form.

## Do those eight extra terms help?

The second set used different distances and launch amplitudes. Both source histories and all instrument comparisons used the same field releases within each setting. The gain was one quarter unless indicated. The sign is rounded once using the nominal calibration. Each detector sees only its local mechanical output.

| Guided comparison on the second set | Correct | Undecided | Wrong |
|---|---:|---:|---:|
| Full frozen target | **126** | 2 | 0 |
| Delete its eight mode traces after fitting | 107 | 3 | 18 |
| Earlier fit trained without traces | 122 | 3 | 3 |
| Fit using only the eight energies | 78 | 1 | 49 |
| Same full target, gain one | 126 | 2 | 0 |
| Permanent mixed ramp, a different apparatus | 127 | 0 | 1 |

Removing the energy information damaged this particular calibration. Retraining without that information recovered much of the loss. Energy alone performed poorly. A statement that every history detector needs all eight energies would go beyond these results.

The common transverse velocity check shifted both parts by $10^{-4}$ nominal speed in either direction. The largest change in signed reading across the new and previous sets was below $2.6\times10^{-13}$ meter units. Preparing the same offset in their relative mode cut the count to 85 or 88. At forward speeds 5% below and above nominal the scores were 94 and 93. The coarse speed test covers three settings, with no guarantee between them. The older difficult preparation at $53.1875,+0.075$ still gave the wrong sign on six of seven meshes.

## What survives a finer calculation?

The [full refinement](sweep.json) repeated the 128 histories at all three speeds on pitches 1/64, 1/96 and 1/128. **No rounded decision changed anywhere.** The same two older histories were unresolved at every setting. Their unrounded signals both changed sign. For the older history a negative reading is correct. The meter returns no answer below half a unit in magnitude.

| Older history at nominal speed | Pitch 1/64 | Pitch 1/96 | Pitch 1/128 |
|---|---:|---:|---:|
| Distance 64.78125, amplitude −0.046 | −0.07085 | +0.28566 | +0.44204 |
| Distance 66.78125, amplitude +0.046 | −0.05516 | +0.16144 | +0.26131 |

Simply giving a more precise meter the finest nominal outputs would eventually turn both abstentions into errors. All three speeds have this reversal between coarsest and finest grid. The half-unit threshold has practical value. The sign of a very small impulse is sensitive to the field preparation, even with good agreement between mechanical integrators. No continuum sign is established.

These are simulations of two specified histories of a classical field with a local mechanical receiver. The new readout exchanges launch matching for an ideal guide, symmetry of a common displacement, a calibrated spatial profile and a prepared internal mode. Signal release and reuse still cost physical resources. No observation of an objective present, absolute motion, learning or consciousness follows.
