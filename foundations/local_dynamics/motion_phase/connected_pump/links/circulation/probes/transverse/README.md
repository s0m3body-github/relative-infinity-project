# Can motion across an optical tube change transport along it?

[Completed trapped-cloud and camera comparison, including the two supplementary trajectories](cloud/README.md#completed-comparison)

19 December 2026 · [Earlier wait scan](../waits.json) · [First signed predictions](first.json) · [Individual jobs](node-status.csv) · [Scheduler](https://scheduler.invalid/#studies)

## Completed comparison

All 2,598 scheduled entries finished across Brain (1,792), D1 (394) and D2 (412), including all 14 study reductions and the three automatic comparisons. The preceding 1,254 jobs also finished. One additional [audit on Brain](audit.json) at revision `5fa4a4c` independently reconstructed each full series from the cumulative positions and verified that all the [5 ms results](five.json) from 462 blocks agree with the [final comparison](complete.json). The job counts include pilots and repeated numerical checks of the same observations.

**Both refined two-dimensional dynamics pass 10 of 11 readings.** The 5 ms discrepancy has a plausible physical explanation under the assumed calibration. Both predictions remain high at 15 ms. The two 50 ms transfers retain their original passes. We used the existing two-width criterion and the previously seen measurements throughout. There was no fit of the contact strength or a separate parameter at each speed.

![Signed residuals for all eleven optical readings in the axial and diagonal calculations](residuals.svg)

| Complete series | Passes | Mean absolute error in reported widths | Same mean excluding 5 ms |
|---|---:|---:|---:|
| Axial wave, ideal thin tube | 9/11 | 1.265 | 0.989 |
| Axial wave, fixed transverse ground state | 9/11 | 1.095 | 0.910 |
| Diagonal wave, spectral | 10/11 | 0.627 | 0.632 |
| Diagonal wave, same finite links as the local update | 10/11 | 0.627 | 0.633 |
| Diagonal local return, twelfth-order spatial derivative | 10/11 | 0.635 | 0.643 |

These are descriptive errors. The figure readings are digitized and a joint covariance is unavailable. The [earlier 8/11 comparison](../../tube/README.md#completed-comparison) simulated a trapped cloud and camera. Here the direct geometry control is a 9/11 axial calculation under the same bulk approximation.

### What survived the checks

* **Geometry.** At 5 ms the refined local result spans 0.4945–0.4992 cells per cycle across the step, energy reference and spatial checks. The spectral wave results span 0.4968–0.4986. Both are inside 0.560 ± 0.110. Across all eleven readings the largest difference between the local update and the wave using the same spatial operator is 0.00793 cells per cycle at 10 ms. At 5 ms halving the steps reduces that difference from 0.00217 to 0.00065. The apparent coarse-grid advantage of one solver does not persist.
* **Return mechanism.** At 5 ms the local solution's fraction outside the uncoupled transverse ground mode rises from 0.0166 to 0.709 at three quarters of the first cycle, then falls to 0.236 after two cycles. Its final mean transverse drift per cycle is −0.000145 cells. The spectral result is +0.000078. The tiny net sign changes with resolution. These are predictions. The ten-point [S8a](https://arxiv.org/pdf/1507.02223#page=12) check is conditional on the separate slow protocol and permits zero lateral drift. It cannot verify the fast transverse population.
* **Calibration.** Treating the quoted long-lattice depth as already averaged over x gives 0.790 at 5 ms and 9/11 overall. Doubling or halving transverse confinement gives 8/11 and 5/11. Neither stress case has the status of an independently measured calibration. Establish the depth convention before assigning the entire gain to dynamics.
* **Remaining discrepancy.** At 15 ms the digitized value is 0.77360 ± 0.09502 and the upper limit is 0.96364. The spectral wave gives 0.96861 (+2.052 widths), the local model 0.97302 (+2.099). They exceed the upper limit by 0.00497 and 0.00938 cells. Every refined variant of these two solutions stays outside. The gap is small enough to warrant checking the measured preparation, timing, plotted uncertainty and detector. Retain the original point.

The next comparison should carry both dynamics through the same finite trapped cloud and imaging model, preserving the full speed curve and both transfers. Check whether the longitudinal reduction appears at the same time as a change in transverse population. An independently calibrated measurement of that population would be more selective than the final mean position. Agreement of the two propagation laws here gives no way to choose between them.

## Initial calculations

Nakajima et al. [Fig. 4a](https://arxiv.org/pdf/1507.02223#page=4) gives an estimated **0.560 ± 0.110 cells per cycle** at 5 ms, using the displacement after two cycles. The following calculations use a uniformly occupied lowest band with no large-scale trap. They estimate bulk current. The earlier finite-cloud work separately tested image formation.

| Calculation | Forward cells per cycle | Signed error in plotted widths | Transverse cells per cycle |
|---|---:|---:|---:|
| Axial wave, ideal thin tube | 1.00452 | +4.03 | 0 |
| Axial wave, fixed transverse ground state | 0.88422 | +2.94 | 0 |
| Diagonal wave, spectral kinetic energy | 0.49688 | −0.57 | +0.000078 |
| Diagonal wave, coarse nearest neighbours | 0.79820 | +2.16 | −0.01473 |
| Local return, same coarse neighbours | 0.70314 | +1.30 | −0.00798 |

The early finite-resolution differences between the two laws were substantial. Even the direct wave solution moves between sides of the acceptance threshold when the spatial operator changes. The first table above this paragraph preserves these coarse results for comparison with the refined series.

At the first spectral resolution the mean transverse displacement is +0.00615 cells after one cycle and +0.000156 after two. The fraction outside the uncoupled transverse ground mode starts at 0.0166, reaches 0.7067 at the third quarter, and ends at 0.2257. Coherent displacement of the confined mode itself can contribute to this projection. It is neither the probability of hopping to another tube nor a measured excited population. The calculation puts the minimum sampled gap at the first quarter at 0.643 recoil energies compared with 1.641 in the thin tube. The paper's 1.6 value comes from its band calculation. Keep this distinction when judging the mechanism.

## Why revisit the environment?

The [completed interrupted-store comparison](../waits.json) has the same signs at 2.5 and 10 ms in both propagators. At 48 sites, a π tag minus no tag produces the following camera changes in cells. Entries are local / wave.

| Wait | 2.5 ms | 10 ms |
|---|---:|---:|
| 0.10 ms | −0.02285 / −0.02275 | −0.01276 / −0.01289 |
| 0.25 ms | +0.02524 / +0.02520 | +0.02903 / +0.02829 |
| 0.50 ms | +0.04099 / +0.04084 | +0.02351 / +0.02265 |
| 1.00 ms | −0.04909 / −0.04896 | −0.05575 / −0.05503 |

The untagged inverse contact stores additional population at all eight settings. In the [completed predictions](../reserved.json), both nominal fixed-angle store models pass 7/11. They miss 5 ms, 60 ms and [both 50 ms transfers](https://arxiv.org/pdf/1507.02223#page=3). Forward slopes are 0.747 / 0.748 against 0.94 ± 0.07. Sliding slopes are 0.764 / 0.772 against 0.94 ± 0.04. All four grids lose both transfers. Both bare and phase-perturbed models pass the same 8/11 in the nominal trapped-cloud comparison. The wait signal remains a useful control, while the fixed-angle mechanism fails the complete test.

## Physical inputs and predictions

The apparatus in [Supplement S4 and Figs. S7–S8](https://arxiv.org/pdf/1507.02223#page=12) drives a diagonal fringe in the z−x direction. A transverse standing wave confines x. Use the published [35 recoil energy depth](https://arxiv.org/pdf/1507.02223#page=13), with the previous mass-number approximation for ytterbium-171 and d = 532 nm. The unobserved y lattice is treated as separable. In units of d, with f increasing by one per cycle, we assume sinusoidal potentials

    V = −S cos²(2πz) − X cos²(πx) − L cos²(π(z−x−f)).

The new environmental degree of freedom is the atom's transverse state. Both propagators retain it between crossings. There is no fitted contact angle, loss, free resonance, imposed tag or reset. Both have the same periodically repeated preparation and drive, and both measure signed transport by integrating the derivative of their kinetic energy with respect to the Bloch twist. The initial optical phase, calibrated depth interpretation, absence of interactions and band loading are assumptions. The two-dimensional sample averages over both crystal momenta. The projected control uses the zero transverse twist. Its effective long-lattice depth is multiplied by the ground-state expectation of cos(2πx). The compensated branch tests the possibility that the supplied depth was already projected, using the corresponding overlap at each sampled twist as a sensitivity check. The half and double confinement cases are stress tests. Only the 35 recoil energy branch uses the stated transverse depth.

[Propagation](model.py) uses a unitary Fourier transform of the finite-range displacement and return update. At each step the signed transport uses the current of the same operator, including the longer links in the resolution checks. The independent wave propagation alternates potential kicks in position space and kinetic phases in momentum space. Work is accumulated at changes in potential and compared with the state energy at complete cycles. Signed transverse transport can cancel even if virtual or real excitation changes longitudinal transport. Neither observable alone identifies a unique physical law.

[Scoring](study.py) keeps the nine 30/30 speed readings and the original six-cycle slopes at 20/30 and 0/40. All have been seen before. No measured displacement sets a parameter. The ten-cycle 20/30 calculation also retains the x trajectory. Fig. S8a gives positions at integer cycles but its caption does not establish a period. Treat 50 ms for this panel as conditional. The 5 ms transverse prediction has no corresponding measured transverse point here.

To inspect the ten transverse markers, render the source PDF using the command below. The [pixel inputs](study.py) use 425.7 and 70.6 pixels for zero and twelve cells. Blue diamonds in panel a are read by eye, with approximately two-pixel reading precision. The upper half of the vertical bar estimates its width because the lower edge is clipped in several cases. Report signed residuals only as a diagnostic. The rotated experiment in panel b is a separate geometry.

```sh
pdftocairo -f 12 -l 12 -singlefile -png -scale-to 2600 -x 304 -y 872 -W 1420 -H 589 \
    build/brain-compute/dec19-families/1507.02223.pdf build/brain-compute/dec19-matter/s8-detail
```

## Decision and collection

[14 pinned studies](jobs.json) · [Five pilots](pilots.json) · [Interim comparisons](interim.json) · [Three joins](joins.json) · [Review logic](review.py)

The spectral checks change basis, time step and momentum sampling. The local checks compare mirrored drives, uniform potential offsets, shorter time steps, smaller cell subdivisions and orders 2, 4, 8 and 12 of the spatial derivative. The extended links are numerical convergence checks. The original nearest-neighbour candidate remains separate. The [additional audit](audit.py) checks the three comparisons, all individual study reductions and the full intermediate 5 ms report. Its revision and parent IDs are in the [receipt](audit.json).

From the project root, update the node ledger and collect the completed comparisons. The earlier ledger and reports remain in the parent directory.

```sh
d=foundations/local_dynamics/motion_phase/connected_pump/links/circulation/probes/transverse
python3 -S -m foundations.local_dynamics.motion_phase.connected_pump.links.circulation.probes.transverse.workers
for id in $(jq -r '.[].id' "$d/interim.json" "$d/joins.json" "$d/../joins.json") $(jq -r '.run.id' "$d/audit.json")
do
    python3 -S -m rip_queue.client status "$id" > "build/brain-compute/$id-status.json"
    if jq -e '.run.status=="completed"' "build/brain-compute/$id-status.json" >/dev/null
    then
        python3 -S -m rip_queue.client fetch "$id"
    fi
done
```

The scheduler stores the signed evidence under `build/brain-compute/results/ID.json` after collection. The CSV includes UTC observation time, revision, run, assigned host, status and inputs. A queued job with no host has not started. The first proposed confinement grid exceeded the scheduler's 512-attempt limit. The accepted depth and strength studies partition it without duplicating any trials.
