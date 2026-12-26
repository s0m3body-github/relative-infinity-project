# Two observers and a conditional information cost

**Later returns.** The [full score](blind.json) is now available. The [compact-packet handoff](compact/handoff.md) records the seven eligible recoveries, three eligible misses, two unresolved cases, the conditional linear continuum audit and the remaining dependent jobs. The interim record below preserves what was available at first inspection.

22 December 2026 · [Interim reply](../../../../repo/publication/drafts/hidden-phase/Reply-on-temporary-indistinguishability.md) · [Earlier information study](information.md) · [Frozen protocol](frozen.md) · [Assessments recorded before inspection](before-reading.md)

Internal mathematical experiments. Hold publication. No change to measured parity. The colleague’s forecast was recorded at `791b114` after submission of the blind experiment and before reading its returns. The [first field records](first-blind.json) include all twelve nonlinear cases at 1/16 and 1/32 plus the available 1/64 results at the time of the reply. Host names come from the scheduler assignments. These examples do not replace the complete 72-parent score. Keep the two unresolved initial spectra ineligible and retain every linear control, count miss, rejection reason and signed difference in the original order.

## Reproductions

| Check | Scheduler run or study | Revision | Record |
|---|---|---|---|
| Colleague’s unedited [NumPy script](phase_check.py), D1 | cc289b647fc74dc3bb9fe3b1a1fa3ff8 | 3d4efd072daaeececce08aa7bd625a1de59e5172 | [Transcript](phase-replay.json) |
| [Four controls](test_visibility.py), D2 | 9230d896c56a4b59a3845ad7d84740c5 | cff8566107f4bdda55b5e0aab31718bb78b81a2f | Passed |
| [Four resolutions](visibility-jobs.json) | 9569bb7b84d94fbb90dede71d747c902 | cff8566107f4bdda55b5e0aab31718bb78b81a2f | [Score](visibility.json) bfccf2d094144693b48e158c30eaa0c2 |
| [Four scaling and temporal controls](test_independent.py), Brain | e6abbbf2a549410e8adfd99e8c2ca4cd | 4b4194eb587ad13c6dcfb87a913622e79604d9dc | Passed |

The [second calculation](visibility.py) uses the project split update for the nonlinear fields and the colleague’s Fourier propagator for the linear detectors. The two nonlinear updates split the local mixing and nonlinear phase differently. At 1/64 their absolute central gaps are 0.008173 and 0.006821 pp respectively. Keep both. At 1/128 the largest discrepancy between the Fourier and archived linear harmonic responses across all phases and the four original times is 0.001931 pp. This is a grid comparison. There is no certified continuum error.

Each nonlinear trace is ordered by phase 0 then π, time 63 through 68 in eighths, percentage then net inward current in percentage points per time, central then displaced. The signed difference is same minus opposite. The forecast at 65 uses the current then, or the slope between 64 and 65, to extrapolate over the next unit. The crossing estimate interpolates direct readings one solver tick apart. The balance residual integrates the actual boundary flux difference by the trapezoid rule over all ticks from 63. Its maximum magnitude at 1/128 is 0.000140 pp centrally and 0.000024 pp off centre. This is a consistency check. Both currents and readings come from the simulated field.

In the rest-profile formula in [motion.py](motion.py), take the boost parameter to be γv. The summed density at zero deformation is the derivative of four times the local phase arctan(tan(a/2) tanh(γx sin a)). Integrating between −R and R gives the colleague’s aperture formula. The profile test checks this independently by quadrature in both directions. The predictions in the earlier register use rounded inputs. The score uses each archived root at full precision. Actual tracks can have field overlap and radiation.

The earlier [temporal score](receivers.json), [stationary spectrum comparison](gaussian-review.json) and [equal-energy review](identity-review.json) were collected. Preserve the latter’s ten flags. See [earlier run IDs](receivers.md) and [spectrum handoff](packets.md).

## Follow-up with the frozen score as a prerequisite

The scheduler accepted [two sets of individual runs and their reductions](after-frozen-jobs.json) at `4b4194eb587ad13c6dcfb87a913622e79604d9dc`. Each field job waits for both the original score and the four control tests. The attached graph records the exact dependencies. The generic study manifests describe the two grids for reproduction. Do not start them again while these attempts are live.

* **Temporal check** `05449c1684ab4af5b9d1b342d8c8ac84` depends on nine jobs. [Beat analysis](beat.py) needs complex arrays absent from the spatial returns. Use both field channels at the centre and at the nine integer positions from −4 to 4. Fit complex amplitudes at each predicted rate alone and at both jointly over 800–1199. Predict 1200–1600 with those coefficients unchanged. Compare relative residual norms on the 15/11 field, its linear twin and 15/0 with a decoy rate offset by the same gap. The interval was already used for spatial counting. It is withheld from these amplitude fits only. A second tone can describe modulation or radiation. It cannot change the spatial verdict.
* **Independent phases** `a3336c0e49dc45208c606434da533252` depends on 51 jobs. [Packet calculation](independent.py) keeps central charge 1.6 and each of eight outer charges 0.1. In order +12, −12, +24, −24, +36, −36, +48, −48 free successive outer phases to take 0 or π. Bit j of the row index sets the phase at site j, least significant first. Higher sites stay at phase zero. At level d take the first 2^d rows. Use the same geometry for both the linear and massive Thirring equations. Shared linear propagation exploits translation invariance. The nonlinear calculation evolves all 256 preparations independently per grid.

The observational distance is a pseudometric on preparations since the sampled readings may coincide. On this finite set use the maximum absolute difference in the specified coordinates. Compare the central final reading, central history and three-window histories through 32 and 100. Times are 0, 2, 4, 8, 16, 32, 64 and 100. Each window has radius 12 and the centres are 0, −24 and +24. Tolerances are 0.5, 1 and 2 pp. Cumulative true minima cannot decrease with nested observations or preparation sets. Greedy witnesses need not be tight or monotone.

To check the one-point bounds, use the stored integer millionths of a percentage point. Every pair in a packing must differ in some coordinate by more than twice the tolerance plus twice the allowance. Each partition must cover all rows exactly once, with coordinate ranges at most twice the tolerance minus twice the allowance. Midpoints decode. Reserve one integer unit for rounding. The sensitivity column additionally reserves the maximum middle-to-fine change for that view. It is a conditional calculation. Missing upper bounds mean the allowance exceeds the requested tolerance. Check conservation, early equality, reflection and both coarser grids before interpretation. This experiment cannot resolve scaling for continuous phases or for arbitrary observation times.

## Collection

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies bc276b48fb1846c29812b76065086a40 --json
for id in 119b0c8eb71b4c208d9066e271f46d9f 05449c1684ab4af5b9d1b342d8c8ac84 a3336c0e49dc45208c606434da533252 f26c6b9181544d6483001accf327c486 c282b6fa610c42edbdd1c35fc784ab0f e120ab83b9724e51a99bd0ba6dc0e663 4295837c3b074e49993c121480ca811a b5335f7e716b453ab902834e7a73a934
do
    python3 -S -m rip_queue.client status "$id"
    # Fetch completed runs with python3 -S -m rip_queue.client fetch "$id"
done
```

Refresh the host snapshots when collecting. The blind experiment is pinned to `d948c8b32e6f4be1c8033da1f361e8cbd3ce0dfe`. Keep the [earlier pending runs](information.md) separate from the new comparison.
