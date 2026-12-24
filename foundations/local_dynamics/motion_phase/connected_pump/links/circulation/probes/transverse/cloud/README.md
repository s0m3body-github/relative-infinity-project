# Does the trapped cloud reproduce the 15 ms image?

[Follow-up on optical depth, matched clocks, state convergence and the long-run camera profiles](resolve/README.md)

20 December 2026 · [Prior 10/11 comparison](../README.md#completed-comparison) · [Pinned studies](jobs.json) · [Live scheduler](https://scheduler.invalid/#studies) · [Node snapshot](node-status.csv)

## Completed comparison

**Both dynamics pass all eleven primary displacement readings when the quoted depth is used directly.** The criterion is within twice the reported uncertainty of each reading. All 2,547 scheduled entries finished on Brain (1,353), D1 (607) and D2 (587). An additional [audit on Brain](audit.json) reconstructed the scores from the saved cycle positions. Jobs include mode blocks, checks and reductions. There are eleven distinct primary readings.

The [complete comparison](complete.json) uses the same optical drive, initial distribution and camera for Hajduch’s local return update and a conventional wave calculation. Relative to the [earlier one-dimensional trapped cloud](../../../tube/README.md#completed-comparison), the three joint misses at 2.5, 5 and 15 ms are now inside the window. The [two-dimensional bulk test](../README.md#completed-comparison) previously retained the 15 ms miss. We knew these targets before improving the model. The new result demonstrates conditional agreement on this apparatus. It cannot select the physical origin of the update.

![Signed discrepancies for both dynamics and both depth conventions at all eleven settings](residuals.svg)

| Input and readout | Local passes | Wave passes | Mean absolute error, local / wave, in reported widths |
|---|---:|---:|---:|
| Quoted depth, raw density centre | 11/11 | 11/11 | 0.542 / 0.543 |
| Quoted depth, fitted image | 11/11 | 11/11 | 0.538 / 0.531 |
| Rescaled depth, fitted image | 9/11 | 9/11 | 1.042 / 1.032 |

These are descriptive scores for the original equal mixture. Each depth convention keeps its displacement verdicts under all five preparation choices. Those choices reuse observations. The pure ten-atom preparation misses the separate initial width check in all eleven settings. Its speed-series width is 2.87 pixels against a typical 3.7 ± 0.5. The equal mixture gives 3.66 pixels.

### What moved the predictions

All entries below are cells per cycle. The bulk column uses the previous matched spatial links. The raw column measures the displacement of the whole density in the new finite cloud. The image columns use the same fitting procedure on each model’s simulated CCD counts.

| Reading | Observation | Local bulk | Local raw | Local image | Wave image |
|---|---:|---:|---:|---:|---:|
| 2.5 ms | 0.513 ± 0.119 | 0.5545 | 0.5208 | 0.5213 | 0.5202 |
| 5 ms | 0.560 ± 0.110 | 0.4990 | 0.5044 | 0.5040 | 0.5013 |
| 10 ms | 0.790 ± 0.135 | 0.8701 | 0.7934 | 0.7801 | 0.7832 |
| 15 ms | 0.774 ± 0.095 | 0.9730 | 0.9384 | 0.9241 | 0.9161 |
| 20 ms | 0.964 ± 0.098 | 0.9674 | 0.9759 | 0.9743 | 0.9704 |
| 30 ms | 0.983 ± 0.098 | 0.9998 | 0.9669 | 0.9587 | 0.9523 |
| 40 ms | 0.933 ± 0.095 | 0.9841 | 0.9986 | 0.9990 | 1.0006 |
| 50 ms | 0.985 ± 0.128 | 0.9959 | 0.9979 | 0.9971 | 0.9988 |
| 60 ms | 1.020 ± 0.101 | 0.9999 | 0.9973 | 0.9992 | 1.0030 |
| 50 ms forward | 0.94 ± 0.07 | 1.0000 | 0.9994 | 0.9998 | 1.0000 |
| 50 ms sliding | 0.94 ± 0.04 | 1.0000 | 0.9991 | 0.9989 | 0.9990 |

* **5 ms.** The earlier axial trapped model gave 0.963. Including motion along the second direction of the diagonal optical drive already brought the bulk value close to 0.50. Here fitting the image changes the local result by only −0.00036. This points to the drive geometry as an important ingredient. The transverse state can carry part of the motion even when only axial displacement is recorded.
* **15 ms.** The upper edge is 0.96364. The raw finite cloud moves the local estimate down by 0.03459 from the matched bulk calculation. Imaging reduces it by another 0.01432. The corresponding wave sequence is 0.96857 → 0.93262 → 0.91613. The original signed image residuals remain positive at +1.58 and +1.50 widths. The bulk comparison also changes preparation and numerical resolution. Only the raw-to-image change isolates the readout for a fixed state.
* **Depth.** The second convention assumes the published long-lattice depth already includes transverse averaging. The applied depth for the speed curve becomes 36.11 instead of 30 recoil energies. The local predictions rise to 0.840 at 5 ms and 0.996 at 15 ms. The wave gives 0.836 and 0.997. Both overshoot both readings. [Methods B](https://arxiv.org/pdf/1507.02223#page=5) specifies pulsed-lattice calibration. Establish its relation to the [diagonal potential](https://arxiv.org/pdf/1507.02223#page=12) independently of the transport scores before resolving this ambiguity.

### How well are the dynamics resolved?

Across the original eleven fitted displacements the largest local–wave separation is 0.084 of one reported width. Halving the time step reduces the gap from 0.00274 to 0.00068 cells at 5 ms and from 0.00798 to 0.00209 at 15 ms. Reversing the path reverses the signed drift as expected. The three difficult readings remain inside the window for every direct-depth control in the [numerical comparison](complete.json). The finer grid changes the 5 ms predictions to 0.451 and 0.447. Changing the uniform energy origin moves the local result to 0.455 at 5 ms and 0.951 at 15 ms, while the wave result is stable. The local step count depends on the energy bound, so that comparison changes the step too.

The [saved transverse populations](side.json) show why the signed change of internal state still needs refinement. These are predicted fractions outside the uncoupled transverse ground mode after two cycles at 15 ms. They have no direct measurement here.

| Control | Local | Wave |
|---|---:|---:|
| Main | 0.165 | 0.108 |
| Half time step | 0.132 | 0.119 |
| Finer spatial grid and stencil | 0.375 | 0.394 |
| Shifted energy origin | 0.308 | 0.108 |

The ordering reverses with spatial refinement. A physical distinction requires convergence of this quantity itself. The [144-level check](thermal.json) bounds the omitted occupation of the equal mixture below 0.000037 for both main 15 ms twists and below 0.000800 for sliding. These bounds concern the initial state. They give no bound on accumulated phase or fitted position.

### Longer trajectories expose two separate discrepancies

The following last positions are in cells, using the equal mixture at an assumed 50 ms in [Fig. S11](https://arxiv.org/pdf/1507.02223#page=14). The final digitized point is near 10.47 cycles. Keep these exploratory scores separate from the primary eleven.

| Trap | Approximate observation | Local raw | Local image | Wave raw | Wave image | Image residual, local / wave, in plotted widths |
|---|---:|---:|---:|---:|---:|---:|
| Weak, 140 Hz | 9.01 ± 0.21 | 10.48 | 10.49 | 10.48 | 10.49 | +6.96 / +6.96 |
| Strong, 500 Hz | 7.34 ± 0.64 | 7.45 | 8.90 | 7.40 | 8.80 | +2.44 / +2.29 |

The fitted strong-minus-weak contrast looks convincing (−1.59 local, −1.69 wave, about −1.67 observed). Both absolute fitted positions are too high. The weak-trap excess is already present in the density and persists across all five preparations. The camera adds only 0.017 cells. In the strong trap all ten raw positions are within two plotted widths for the equal mixture. The Gaussian fit shifts the final centre by +1.45 cells locally and +1.40 in the wave model. Both fitted traces miss near 8.37 and 10.47 cycles. Using the raw centre as a substitute would change the experiment’s readout. The strongest confinement also puts up to 9.2% of the simulated population within two cells of the box edge, compared with about 1% in the weak case. Check wider domains and image shape before interpreting the difference. The strong case is also sensitive to tube populations.

In [Fig. S3c](https://arxiv.org/pdf/1507.02223#page=9), both calculations miss one of twenty non-origin points at 50 ms (near 1.3 cycles, about +2.21 widths). Both pass all twenty using the literal 7.72 ms interpretation of S2. Mean absolute errors change from 0.763 to 0.726 local and 0.763 to 0.727 wave. The two interpretations reuse the same digitization and origin. This small improvement cannot establish the duration. Preserve both.

### Next checks in order

1. Establish the depth convention and the supplementary run periods from independent apparatus records. Keep both readings of S2 and both input depths in the meantime.
2. Refine space and time together. Repeat the uniform shift at identical steps, record the transverse occupation and require it to converge alongside the image. Keep 5 ms, 15 ms and both 50 ms transfers fixed.
3. Enlarge both long-run boxes and retain full pixel profiles at each exposure. Test whether the strong-trap density develops a tail that the single Gaussian underweights. For the weak trap trace the onset of excess transport before fitting, with the same preparation and reported uncertainty. Retain the individual positions alongside the contrast.

## Original protocol

The bulk calculation put both models slightly above the 15 ms window. That experiment measures a fitted image of a finite atomic cloud. The new comparison keeps the transverse dynamics and follows each preparation through the camera. The fixed-angle auxiliary store remains excluded from the primary model after losing both slow transfers.

## Decisions fixed before scoring

1. Preserve [the nine published two-cycle readings](https://arxiv.org/pdf/1507.02223#page=4), the original digitization and two-width criterion. Retain the two separate [50 ms six-cycle slopes](https://arxiv.org/pdf/1507.02223#page=3). These outcomes are already known. Do not select temperatures, grids or depths separately by period.
2. Use a single shared input for each local and wave pair. The primary preparation mixes equal numbers of 10- and 20-atom tubes at thermal energy 1.2 recoil units. The trap quantum is 0.15 recoil energies. The authors used these assumptions in [S2 and Fig. S3](https://arxiv.org/pdf/1507.02223#page=9) for the 20/26 lattice. Applying them to the speed and transfer runs is conditional. Retain both populations separately and thermal stress cases 0.9 and 1.5.
3. For each reading distinguish the movement of the density centroid from the movement of the fitted image. Report signed errors, image width, sensitivity to blur and pixel origin, boundary population, thermal tail, population outside the uncoupled transverse ground mode and signed action. A result sensitive to these choices stays open. Side population remains a prediction.
4. Isolate the same effects on the previously passing speeds. The prior [one-dimensional finite cloud](../../../tube/README.md) and [two-dimensional bulk audit](../audit.json) are reused. The earlier finite calculation also has different spatial resolution and thermal truncation. Differences between archives include those changes.
5. The [apparatus description](https://arxiv.org/pdf/1507.02223#page=12) permits transverse excitation even when the average transverse motion is small. [Methods B](https://arxiv.org/pdf/1507.02223#page=5) reports pulsed-lattice calibration with ytterbium-174. The exact interpretation of the quoted long-lattice depth in a transversely distributed cloud remains unresolved. Test the quoted depth directly and an alternative dividing it by the overlap of the uncoupled transverse ground mode at zero twist. The alternative uses one physical drive for all momentum samples, with no period-specific correction.

## Evolution and instrument

[Equations and propagators](dynamics.py) · [Exposure definitions and fitting](study.py) · [Stationary controls](initial.json)

The optical potential in cell units is −S cos²(2πz) − 35 cos²(πx) − L cos²(π(z−x−f)), where f is the driven phase in units of π. Add the open axial trap (πrz/2)², where r is the trap quantum in recoil units. A finite sine grid implements reflecting Dirichlet boundaries in z. One transverse cell is periodic with a specified twist. This assumes equivalent transverse tubes. There is no external transverse cloud envelope or interatomic scattering.

The local two-sample return uses finite spatial links with the odd reflection at the walls. The wave calculation uses potential kicks in position space and the matching kinetic operator in the sine and Fourier bases. Main resolution is 16 by 10 sites per cell with an eighth-order spatial derivative. The finer test uses 20 by 14 and twelfth order. Other tests change the time step, momentum quadrature, common energy offset, box size, horizontal plot coordinate, trap calibration and drive orientation. Interpret the mirrored reading after correcting its sign. The [review](review.py) records which calculation each control changes.

Solve the trapped initial Hamiltonian, calculate Fermi occupations using the lowest 72 levels and evolve the first 48, extending a block boundary through a near-degenerate group. Blocks of modes are independent. Compare the eigenvalues across jobs before adding their weighted counts. The [144-state check](tail.py) separately brackets the chemical potential and the omitted occupation at the primary transverse twists. Its bounds assume ordered numerical eigenvalues. They do not certify the error of a nonlinear Gaussian fit.

[Supplement S5](https://arxiv.org/pdf/1507.02223#page=14) gives 0.228 pixels per cell, a typical width of 3.7 ± 0.5 pixels and optical resolution around 3 μm. Use the existing Gaussian pixel response and 25-pixel window. Fit only after adding populations and twists. The primary blur treats 3 μm as a full width at half maximum. Alternatives use it as a standard deviation or shift the pixel origin by ±0.35 pixels. The [stationary test](initial.json) obtained 3.658 pixels for the primary speed preparation at one twist. This checks preparation and readout without using the moving images. The width is not given for each trap.

The [first extended spectra](initial-bounds.json) place the omitted fraction for the equal-tube mixture below 0.000037 on both 15 ms twists. For the sliding transfer the first positive twist gives an upper estimate of 0.000800. These are preparation diagnostics only. Use the complete separate thermal report for comparisons.

## Two supplementary comparisons

* [Fig. S3c](https://arxiv.org/pdf/1507.02223#page=9) provides 21 measured positions at 20/26, including the origin. Use measured circles and squares. The blue curve is the authors' simulation. [Supplement S2](https://arxiv.org/pdf/1507.02223#page=10) equates 50 ħ/E_R with about 50 ms. With E_R = h²/(8md²), mass 171 atomic mass units and d = 532 nm, the literal duration is 7.72134 ms in the [worker calculation](initial.json). Test both as interpretations of this one panel. Keep the explicit laboratory periods unchanged everywhere else.
* [Fig. S11](https://arxiv.org/pdf/1507.02223#page=14) compares weak and strong trapping near 140 Hz and 500 Hz for 20/36. Preserve ten positions per curve and the strong-minus-weak contrast. The period is not explicit in the caption, so 50 ms is conditional. The strong case uses walls at ±16 cells instead of ±24 given the much narrower cloud. Inspect edge occupation before interpreting it. The model samples the plotted horizontal positions using the nearest even update.

Both panels use approximate manual pixel readings. The marker radius and bar overlap give several pixels of uncertainty in some readings. Preserve the individual widths and shared first point. Do not combine these scores with the eleven original measurements or claim a joint significance. Reproduce the input views from the [source PDF](https://arxiv.org/pdf/1507.02223) in the project build directory.

```sh
pdf=build/brain-compute/dec19-families/1507.02223.pdf
dir=build/brain-compute/dec19-matter/diagonal
pdftocairo -f 9 -l 9 -singlefile -png -scale-to 3600 -x 1800 -y 230 -W 646 -H 642 "$pdf" "$dir/s3b"
pdftocairo -f 14 -l 14 -singlefile -png -scale-to 1770 -x 669 -y 560 -W 628 -H 584 "$pdf" "$dir/s11b"
```

## Collection

[Five pilots](pilots.json) · [Stationary and early checks](interim.json) · [Four automatic comparisons](joins.json) · [Study revisions](jobs.json)

The [cycle audit](audit.py) ran as `81ead7774d8f4aa2abd61b142775eaa4` on Brain at revision `dc6fcd0`. It checks the thirteen propagation summaries against all four comparisons and three early images. The 30 early versus final fitted values agree to within 5 × 10⁻⁹ cells. It recomputes each two-cycle displacement and six-cycle slope from the stored centres and uses the original measurement tables. It shares the previous propagation, digitization and image fit. The fourteenth study checks the energy cutoff separately.

The saved [comparison](complete.json), [thermal bounds](thermal.json) and [audit](audit.json) include original output hashes and exact input IDs. [Side populations](side.json) are excerpts of the listed score packets. The twists study uses the label `main` internally. The CSV covers the original batch and the additional audit host is recorded in its own packet.

```sh
o=foundations/local_dynamics/motion_phase/connected_pump/links/circulation/probes/transverse/cloud
python3 -S -m foundations.local_dynamics.motion_phase.connected_pump.links.circulation.probes.transverse.cloud.workers
for id in $(jq -r '.[].id' "$o/interim.json" "$o/joins.json") $(jq -r '.studies[].score' "$o/jobs.json") $(jq -r '.run.id' "$o/audit.json")
do
    python3 -S -m rip_queue.client status "$id" > "build/brain-compute/$id-status.json"
    if jq -e '.run.status=="completed"' "build/brain-compute/$id-status.json" >/dev/null
    then
        python3 -S -m rip_queue.client fetch "$id"
    fi
done
```

Read the returned JSON under `build/brain-compute/results`. The CSV records each assigned host, phase, revision and scheduler state at collection. A dash denotes an unassigned job. The automatic comparisons verify scheduler receipts and the hash lists for their parent runs.
