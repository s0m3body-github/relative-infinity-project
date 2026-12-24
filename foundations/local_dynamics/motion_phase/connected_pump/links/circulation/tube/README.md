# Can the image of a trapped cloud explain the fast drift?

19 December 2026 · [Original speed curve](../README.md#measured-speed-curve) · [Study IDs and pinned revisions](jobs.json) · [Joint comparison](review.json) · [Scheduler](https://scheduler.invalid/#studies)

## Completed comparison

All **343 jobs** completed in the replacement batch. The [nine-period study](curve.json) used 297 trials and a reduction. The [six-cycle transfer](slopes.json) used 24 trials and a reduction. The [simulator replay](regression.json) used 19 jobs. The [automated comparison](comparison.json) joined the two optical reductions. The failed launch described below is outside this count.

**Both models pass the same eight of eleven readings in every matched setting.** The 18 settings combine three population assumptions with six choices of grid, time step, box or trap. They reuse the same measurements. No measured point in the matched comparison passes for one model alone. Both models predict too much motion at three periods.

| Period | Measured cells per cycle | Local return | Wave reference | Signed residual range in plotted errors |
|---|---:|---:|---:|---:|
| 2.5 ms | 0.513 ± 0.119 | 0.792 | 0.797 | +2.33 to +2.52 |
| 5 ms | 0.560 ± 0.110 | 0.964 | 0.962 | +3.34 to +3.91 |
| 15 ms | 0.774 ± 0.095 | 1.010 | 1.010 | +2.24 to +2.49 |

The two prediction columns use the 20-atom, 32-site preparation to match the early table below. Ranges include both models across all 18 settings. The observations are approximate readings of [Fig. 4a](https://arxiv.org/pdf/1507.02223#page=4). The diagnostic uses twice the plotted uncertainty at each point. At 10 ms the excess is +1.49 to +1.74 errors. All five periods from 20 to 60 ms are within one error. The two separate [Fig. 2](https://arxiv.org/pdf/1507.02223#page=3) slopes are within +0.84 to +0.86 and +1.48 to +1.50 errors respectively.

### What the controls establish

* The earlier [224-site unconfined comparison](../fig4-spacing.json) gives 0.74778 versus 0.74771 at 2.5 ms. Both sit just inside two plotted errors. Both move outside under the trapped-cloud assumptions. At 5 ms the unconfined predictions are 1.00306 and 1.00361. The shared excess persists in either preparation.
* The [initial width](https://arxiv.org/pdf/1507.02223#page=14) provides a separate check. Against a typical 3.7 ± 0.5 pixels, the 10-atom, equal-tube and 20-atom images span 2.87, 3.66 and 4.13 pixels respectively at the nominal setting. Retain the narrow case as an adverse control. The width is not given for each individual exposure.
* No additional fixed setting passes all nine speeds. The strongest trap with 20 atoms brings 2.5 and 15 ms inside the window. At 5 ms it still overshoots by +2.35 and +2.36 errors, and it introduces misses at 30 and 60 ms. Three individual stress checks straddle the threshold in favour of the local model. Two are at 2.5 ms for a joint depth mixture and one is at 50 ms for the strong trap. These are exploratory checks without a measured calibration for that speed series. None is a reference-only pass.
* The simulated camera and tested preparation changes leave the 5 ms discrepancy unexplained. Excessive coherence remains a hypothesis. The next useful input is an independent constraint on the drive phase versus time or on the band populations during fast passage. Keep the 5 ms reading and the slower controls reserved when choosing physical parameters.

### Verification

An additional [audit on Brain](audit.json) checked the receipt chain of all 343 jobs against the original input hashes. [The audit code](audit.py) refitted 891 saved sets of pixel counts using the same camera model and reconstructed 72 slopes from the six stored displacements. The largest changes were below 0.000000021 and 0.000000000000001 cells per cycle respectively. Every matched decision was preserved. The audit also scored the extra settings separately. For reproduction submit `drift-image-audit` at the revision in the audit result with every trial and reduction ID from [the three studies](jobs.json) and the [joined job](review.json) as parents.

All 968 simulator tests passed with no skips. Both preparations retain 260 registered cases, of which 33 have a passing standard and a failing candidate. The separate priority register, which also tracks components, calibrations and replays, retains 55 open targets per preparation. The simulator's scientific gate remains open. The optical comparisons are separate from that register.

## Early results retained for comparison

The earlier infinite-chain comparison found a shared excess at 5 and 15 ms. The two measured observables here are a two-cycle endpoint divided by two in [Fig. 4a](https://arxiv.org/pdf/1507.02223#page=4) and two fitted slopes over six cycles in [Fig. 2](https://arxiv.org/pdf/1507.02223#page=3). Each output is in long cells per cycle. The first [eight returned trials](fast.json) include both 10 and 20 atoms per tube and an equal number of the two kinds of tube. The table shows the 20-atom preparation with the nominal trap.

| Period | Observation | Sites per cell | Local image | Wave image | Local image minus its first moment |
|---|---:|---:|---:|---:|---:|
| 2.5 ms | 0.513 ± 0.119 | 32 | 0.79224 | 0.79717 | −0.01036 |
| 2.5 ms | same | 48 | 0.79306 | 0.79407 | −0.00582 |
| 5 ms | 0.560 ± 0.110 | 32 | 0.96425 | 0.96248 | −0.00847 |
| 5 ms | same | 48 | 0.99133 | 0.99020 | +0.00066 |

The two dynamics give similar readings at matched resolutions. At 5 ms the change with resolution exceeds the inter-model difference. The camera fit on the finer grid changes the wave result by +0.00018. Both still overshoot. The fitted starting width is about 4.13 pixels. The finite preparation also moves the formerly marginal 2.5 ms result outside two plotted errors for both models. Check all three population assumptions and the independent slope controls before any physical verdict.

## Physical preparation

[Supplement S2 and Fig. S3](https://arxiv.org/pdf/1507.02223#page=9) model trapped tubes with 10 and 20 fermions at a thermal energy of 1.2 recoil energies and a ratio of trap quantum to recoil energy of 0.15. Those simulations concern lattice depths 20 and 26. Their transfer to the measured speed series at depths 30 and 30 and to both Fig. 2 paths is **an assumption**. Real images average many tubes. Neither the distribution of populations nor thermal equilibrium at the final depths is known for each exposure. Keep both populations and their equal-tube mixture. They are alternative preparations of the same observations.

For position $x$ in cells, the harmonic potential in recoil units is $(\pi r x/2)^2$, where $r=\hbar\omega_T/E_R$. Use the laboratory period and $E_R=h^2/(8md^2)$ with $d=532$ nm for both laws. The parent study's mass-number approximation is unchanged. Set the chemical potential by summing Fermi occupations over all states in the finite box. Evolve the lowest 64 states with their actual weights. Record omitted occupation, initial asymmetry, edge fractions and conserved action errors. These checks do not bound the full camera error.

[The two solvers](evolve.py) share the same open chain, preparation and time-dependent lattice. The wave solver uses symmetric splitting with exact discrete kinetic evolution by sine transforms. The local rule uses the original four-step real return, launched in two quadratures. Measure both its signed action and its positive intensity. Both solvers use the same spatial discretization. Their agreement alone cannot verify the continuum limit.

## Observation and controls

[Supplement S5](https://arxiv.org/pdf/1507.02223#page=14) gives 0.228 pixels per long cell, a typical observed full width at half maximum of 3.7 ± 0.5 pixels, optical resolution near 3 micrometres and a Gaussian fit. [Our camera](camera.py) integrates the blurred density over 25 pixels and fits a Gaussian with a constant background at the pixel centres. The primary Gaussian blur takes 3 micrometres as its full width at half maximum. The alternative treats it as a standard deviation. Pixel phase offsets are ±0.35 pixels. The exact point spread, fit weights and pixel origin are unknown. Keep the centroid, fitted position and width separate. Mix raw counts before fitting.

* [Speed grid](study.py) covers all nine periods with 20, 32 and 48 sites per cell, halved time steps, larger walls at ±32 instead of ±24 cells, a uniform local energy shift and release of the initial cloud from confinement. Check the edge fractions and wider box before interpreting release. Trap ratios 0.14 and 0.50 are stress tests inspired by [Fig. S11](https://arxiv.org/pdf/1507.02223#page=14), which used other lattice depths. The 48-site wave calculation also halves the time step relative to the nominal 32-site run.
* The 27, 30 and 33 recoil-energy depth grid and fixed 1/4, 1/2, 1/4 optical mixtures are sensitivity tests. They have no measured calibration interval. Compare the same choice at every speed. A post hoc match at an individual period has no predictive credit.
* [Transfer](transfer.py) retains six successive profiles at 50 ms for depths 20 and 30 and for the sliding lattice at 0 and 40. Subtract the initial fitted centre. Report the slope through the origin, the endpoint per cycle and the first-moment slope. The measured targets are 0.94 ± 0.07 and 0.94 ± 0.04 respectively.
* [Joint assessment](review.py) checks both pinned parent reductions and all 321 trials. It groups the eleven signed residuals at each shared setting, keeping reference-only passes visible. Twice the individual quoted uncertainty is a diagnostic. The same publications and calibrations are reused. The groups are not independent statistical tests.

## Audit and collection

The original mirror test in job `9ca1e0ef17694d7fbaa90439aaf2d2db` reversed the drive while truncating a possibly asymmetric four-state subspace. The [replacement](pilot.json) mirrors the input modes as well and checks the full profile. The thermal trials retain the measured numerical asymmetry of the truncated initial cloud. The pilot used 48 modes, the full batch uses 64.

I launched study `d238b08af4a24fe58ed1d46d705defe6` before the complete input check finished. Two quantities shared the key `residual`. The 39 affected trials failed in report generation, the dependent comparison failed and 258 jobs were cancelled. No result from that study is used. The output now distinguishes `fit_residual_norm` from the signed measurement residual. [Passing controls](checks.json) cover seven trapped-cloud checks and two additional six-cycle checks. The replacement is `409ab186818849119bbff16a7433d6fe`.

Fetch the reductions from the project root when complete. The [prior collection](../README.md#collection) also covers the fine spacing run. To reproduce a full study on the nodes, use `python3 -S -m rip_queue.client start NAME --revision REVISION` with the exact fields in [jobs.json](jobs.json). The joined report reads the two score IDs pinned in that file.

```sh
python3 -S -m rip_queue.client studies
u=foundations/local_dynamics/motion_phase/connected_pump/links/circulation/tube
mkdir -p build/brain-compute
for id in $(jq -r '.studies[].score' "$u/jobs.json") $(jq -r .id "$u/review.json"); do
  status="build/brain-compute/$id-status.json"
  python3 -S -m rip_queue.client status "$id" > "$status" || continue
  jq -r '.run | [.recipe,.status,.detail] | @tsv' "$status"
  if jq -e '.run.status=="completed"' "$status" >/dev/null; then
    python3 -S -m rip_queue.client fetch "$id"
  fi
done
```
