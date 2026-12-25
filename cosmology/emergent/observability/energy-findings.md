# What survives the energy check?

**25 December 2026 UTC.** The original 29.88561 reproduces for six specified trajectories and a particular grid. The uncertainty persists when the total energy and momentum agree at the intervention. Its size depends on the mesh. The source of the apparent kinetic gain is still unresolved.

[Earlier observations](../runs.md#what-the-checkpoint-determines) · [Audit protocol](energy.md) · [Energy records](energy_results.json) · [Conditional prediction analysis](arrival.md) · [Five meshes](arrival_results.json) · [Scheduled work](runs.md)

## Two experiments with different energy accounts

In the **feedback-on** experiment two material wave packets, a binding field and an environmental field evolve on a ring. The observer knows the matter and currents at the maximum separation. Interventions leave the matter identical and change selected field velocities. The target is the first inward gap-20 crossing measured from launch. Full reversal changes the currents and stays outside both sets. The stop at 19.95 and the speed at 33.97147 are separate events.

In the **feedback-off** controls the environment follows a specified rolling solution, with the binding field active. The energy of the remaining system changes by external work. A failure of that ledger matters for a force or energy interpretation. These are different trajectories from the six interventions. No residual from one calculation can simply be subtracted from the arrival times of the other.

## What the observer can predict

For a fixed list of possible arrivals the midpoint of the extreme values achieves the minimum possible worst error. One prediction must cover both extremes. The original set is A, C, D, CD, mean and fluctuation. Its extremes have different total momenta. The stronger set is A, mean, balanced and both. In the last two we reflect the part of the environmental velocity orthogonal to the constant and to its field gradient, optionally also reversing the mean. This fixes its norm and its inner product with the gradient. We checked changes in integrated energy and momentum at intervention to absolute $10^{-10}$. Those checks do not certify conservation throughout the evolution.

| Cells per length unit | Original six, quarter cadence | Original six, eighth cadence | Four with matched energy and momentum, eighth cadence |
|---:|---:|---:|---:|
| 8 | 20.97427 | 20.97426 | 20.85992 |
| 16 | 28.40249 | 28.40250 | 28.29711 |
| 32 | 29.88561 | 29.88564 | 29.78114 |
| 48 | 30.15293 | 30.15294 | 30.04866 |
| 64 | 30.24598 | 30.24599 | 30.14182 |

The [two new launches](arrival_results.json) use a new sampled maximum on each mesh. The coarse rows start from the three saved checkpoints. In every case the release conditions are common within a row. At 64 the original extremes arrive at 1363.225804 and 1423.717778. The balanced early branch arrives at 1363.434135. Both late-time spreads remain distinct even at an allowed error of 30, which would have sufficed at 32 cells per unit. Two successive mesh pairs give 30.36678 and 30.36562 for the original six **if** the leading error is quadratic in the spacing. This is a sensitivity estimate. A rigorous continuum bound is open.

### The value of two additional measurements

Consider independently bounded absolute errors of $10^{-6}$ on each supplied global reading at the intervention. The encoder and receiver know the noisy observation. In the worst case over feasible observations the following costs apply at **64 cells per unit**, with eighth-unit sampling. Bits are additional fixed-length bits for one model time unit of allowed prediction error.

| Extra observation | Six trajectories, minimum worst error | Bits | Four with matched totals, minimum worst error | Bits |
|---|---:|---:|---:|---:|
| None | 30.24599 | 2 | 30.14182 | 2 |
| Total momentum | 25.92384 | 1 | 30.14182 | 2 |
| Spatial mean of environmental velocity | 16.17225 | 1 | 15.49185 | 1 |
| Both | 0 | 0 | 15.49185 | 1 |

In the original list the two readings together identify every intervention. Zero in this table means the exact stored arrival is selected. It excludes measurement and modelling errors on the arrival itself. On the stronger list the two readings still confuse A with balanced, and mean with both. This supplies a counterexample to the sufficiency of those two global readings. The uncertainty concerns a physical state left out of the input, with the equations held fixed. These sensors and intervention lists are hypothetical. Neither the old nor the new list exhausts the allowed field states.

## The six failed energy controls

The [replay](energy_results.json) retains all six failures with the old quadrature, the moving boundaries at 5, 7 and 9, charge checks, passive probe and original stopping rules. Entries below pair launch speeds 0.03 and 0.05. Peak residuals are fractions of initial energy after subtracting the integrated work, **not percentages**.

| Cells per unit | First crossing above 1% at the two speeds | Peak absolute fractions | End |
|---:|---:|---:|---|
| 8 | 748.25 / 748.25 | 24.62513 / 24.83854 | Both disperse |
| 16 | 926.75 / 927.00 | 37.65399 / 37.57837 | 1536 |
| 32 | 1104.75 / 1104.75 | 0.238528 / 0.239049 | 1536 |
| 64 | 1282.50 / 1282.50 | 0.071253 / 0.071193 | 1536 |
| 128 | 1460.25 / 1460.25 | 0.018091 / 0.018085 | 1536 |
| 192 | none / none | 0.00803312 / 0.00803225 | 1536 |

The [resolution study](resolution_results.json) retains all the 64 and 128 breaches. Both 192-cell runs clear the original threshold through 1536, also under Simpson integration (0.00804290 and 0.00803635). This is a finite-duration numerical result. The progression of failure times makes extrapolation beyond the stop particularly risky. At 32 and 0.03 the first breach has a signed residual of +0.04932117 in energy units. The change to Simpson integration is about +0.00000104. The independent analytic rolling rate gives +0.04932221 and spectral differentiation of the same fields gives +0.04945629. Omitting potential work makes this residual +2.97208. Refining the work quadrature or changing the derivative used in the diagnostic does not close the ledger. The original mesh decreases the spatial and temporal steps together. The [independent refinement](dispersion.md) tests their contributions separately.

The original 0.02 control ends close to 199, before the other two speeds fail. It passes to its original endpoint. Extending it through an encounter produces later failures, including a nonmonotone first failure time at finer resolution. This longer run has a different stopping rule. Keep both.

The [original fixed-gap energy comparison](../runs.md#first-issue-to-resolve) still has estimated kinetic gain 0.00047249 below global residual 0.0085764 and local residuals around 0.005. Keep the 1792-unit no-wrap case, both smoothing widths and the physical-gap comparison separate. Resolving a one-percent test alone cannot establish the source of a much smaller gain.

## Varying the time step alone

Keep 64 cells per unit length, feedback off and the stop at 1536. At launch speed 0.03 the [independent time steps](dispersion_results.json) give the following peak absolute energy residuals divided by initial energy. Each dispersion uses its own Hamiltonian and Simpson integration of the work.

| Steps per cell | Continuum wave numbers | Three-point lattice | First breach of the original 1% criterion, continuum / lattice |
|---:|---:|---:|---|
| 1 | 0.06965326 | 0.06966164 | 1287.25 / 1283.50 |
| 2 | 0.01748413 | 0.01749096 | 1468.50 / 1453.50 |
| 4 | 0.00436819 | 0.00436891 | neither |

The final column uses the original energy diagnostic and trapezoidal work. At speed 0.05 the same crossings occur, and the four-step peak fractions are 0.00436366 and 0.00436445. Here refining time alone changes the decision with either dispersion. The [complete batch](dispersion_jobs.csv) keeps 80 flags, including the coarse cases. All 23 code tests passed. This isolates a numerical contribution in the prescribed environment. It leaves the feedback-on question below open.

## Direct comparison with the apparent gain

The 192-unit ring permits returning signals. These individual checksummed packets from the [feedback-on study](closure.md) use launch speed 0.05 and the fixed coordinate gap 33.97147. The longer ring below excludes a complete return.

| Cells per unit | Samples per unit | Signed estimated gain | Signed global energy residual | Packet |
|---:|---:|---:|---:|---|
| 96 | 4 | +0.000481557 | +0.000950927 | `986facf2c9f8423fb6fd1400d175d922` |
| 128 | 4 | +0.000482008 | +0.000534815 | `22f97c74f0db43d4b7576fe2c37c8d7d` |
| 128 | 8 | +0.000482025 | +0.000534828 | `0d40f9e2e4f34b189d7e718a81c625c5` |
| 160 | 4 | +0.000482209 | +0.000342257 | `bfd8219a2da548d4b6028010232e55dd` |
| 192 | 4 | +0.000482316 | +0.000237670 | `9fd0e5107600448083db6bb028f43e90` |
| 192 | 8 | +0.000482314 | +0.000237678 | `2e625950a48449d9b575ca39bb25bb9a` |

At 128 and eight samples per unit the largest single local residual among the three cuts is about 0.00031402. The global residual still exceeds the estimated gain. The half-gap residual of 0.00053478 also exceeds its own gain of 0.00048132. Changing the sampling frequency alone did not resolve this.

At 160 cells the fixed-gap global residual drops below the apparent gain. At 192 cells and eight samples per unit the largest single local energy residual is +0.00013994, and the half-gap residual +0.00023765 is below its gain +0.00048163. The fixed-gap signed momentum residual is +2.96 × 10⁻¹¹. The energy discrepancy is still roughly half the gain.

## Long ring with feedback

The [complete comparison](closure_results.json) contains 84 new trajectories, 23 passing software checks and 131 adverse comparisons of residual against gain across two gap choices. Each flag is a comparison on a trajectory. The [receipts](closure_jobs.csv) preserve the scientific gaps. No trajectory was lost. The 1792-unit case excludes a wrap around the ring. At 192 cells and four samples per unit the findings are

| Launch speed | Gap | Estimated kinetic change | Global energy residual | Largest absolute local residual | Signed momentum residual | Global residual / gain |
|---|---|---:|---:|---:|---:|---:|
| 0.050 | Fixed | +0.000307006 | +0.000234717 | 0.000137204 | +3.25 × 10⁻¹¹ | 0.765 |
| 0.050 | Half | +0.000474427 | +0.000291470 | 0.000170591 | +3.78 × 10⁻¹¹ | 0.614 |
| 0.043 | Fixed | +0.000012586 | +0.000037223 | 0.000021769 | +1.69 × 10⁻¹¹ | 2.957 |
| 0.043 | Half | +0.000074350 | +0.000128438 | 0.000075103 | +1.02 × 10⁻¹¹ | 1.727 |

At 0.050 the fixed-gap global residual fell from +0.000528165 on the 128 mesh to +0.000234717 on the 192 mesh while the gain moved by +0.000000152. The residual still amounts to about three quarters of the gain. At 0.043 the global and largest individual local residuals still exceed both corresponding gains. Removing the possibility of a wrap leaves a substantial numerical objection. We cannot identify an energy source. Keep the two individual residuals at each moving cut, the physical-gap analysis, the six earlier failures and the mesh-specific 29.88561 prediction error separate.
