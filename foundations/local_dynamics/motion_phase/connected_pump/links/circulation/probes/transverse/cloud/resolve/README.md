# What moves the centre of a pumped cloud?

20 December 2026 · [Earlier comparison](../README.md#completed-comparison) · [Study IDs](jobs.json) · [Automatic comparisons](joins.json) · [Machine assignments](node-status.csv) · [Live queue](https://scheduler.invalid/#studies)

The previous two calculations agreed with eleven quoted-depth readings within two reported uncertainty widths. The alternative depth missed 5 and 15 ms in both calculations. The internal transverse population had no stable ordering. Both calculated camera positions overshot the last points of the supplementary long runs. This batch tests three possible sources of those results, using the original measurements and error widths. All outcomes were known before these refinements.

## What the apparatus drawing says

Nakajima et al. [equation 1](https://arxiv.org/pdf/1507.02223#page=1) and [Methods B](https://arxiv.org/pdf/1507.02223#page=5) define the axial potential and report pulsed-lattice calibration using ytterbium-174. Their [Fig. S7b](https://arxiv.org/pdf/1507.02223#page=12) shows the calculated two-dimensional field at two phases with the short, diagonal and confinement lattice depths labelled 20, 30 and 35 recoil energies. The [group's description of its Lieb lattice](https://pmc.ncbi.nlm.nih.gov/articles/PMC4673054/) also specifies the diagonal beam depth separately. The directly relevant evidence for the numerical coefficient here is the pump paper's plotted potential.

We recovered the field values from each colour bar, masking the dashed ovals and contours. The [analysis](depth.py) fits a constant plus independent sine and cosine terms for the short, transverse and diagonal harmonics. Twice the harmonic amplitude estimates each depth because the potential uses squared cosines. The period is about 197 pixels in the recorded crop. We vary it by two pixels either way, change the colour mask and repeat over halves of the panel. Separate ratios using the short and transverse terms cancel a common error in the colour scale. No transport position enters this calculation.

| S7b field | Short | Confinement | Diagonal | Diagonal range over masks, subregions, periods and scales |
|---|---:|---:|---:|---:|
| Upper | 19.21 | 35.21 | 29.65 | 29.18–31.14 |
| Lower | 19.31 | 34.98 | 29.46 | 29.30–30.81 |

[Full numerical evidence](depth.json) · [Source PDF](https://arxiv.org/pdf/1507.02223) · [Two-panel registration check](phase.py)

**Use the quoted depth as the primary model of the illustrated apparatus.** All estimates favour 30 over 36.11. The spread describes digitization sensitivity. The drawing is a theoretical input from the experimenters and gives no independent measurement of the actual laser power, pulse timing or loading distribution. Keep the rescaled model as a control. The ±3% tests are illustrative sensitivities and carry no assigned probabilities.

The initial attempt at revision `9ac2591` took the wrong diagonal orientation as primary. Its opposite-orientation control already showed the problem. The [corrected report](depth.json) at `50189a9` fits both orientations for every setting and requires agreement on the orientation from the map residual. With PDF rows increasing downwards the fitted diagonal uses row minus column. Its RMS residuals are 0.80 and 0.73 recoil energies. The reflected sign gives 10.54 and 10.45. Reflection of the periodic transverse coordinate swaps the symmetric twist samples. No signed transverse direction is inferred from this drawing.

The diagonal harmonic's phase differs by roughly a quarter turn between the two panels while the static phases nearly coincide. The caption and equation 1 imply a half turn of the harmonic if they use the same phase convention. The [queued check](interim.json) registers the static patterns and tests the residual modulo a possible half-cell translation. Keep the main paper's full winding per cycle. Treat the drawing discrepancy as a source question.

To reproduce the input in the project build directory from the archived PDF, use the following crop. The source extract belongs to the private research workspace.

```sh
w=build/brain-compute/dec20-resolution
mkdir -p "$w"
pdftoppm -f 12 -l 12 -singlefile -scale-to 7400 -x 2690 -y 479 -W 782 -H 1322 \
  build/brain-compute/dec19-families/1507.02223.pdf "$w/s7b"
gzip -cn "$w/s7b.ppm" > "$w/s7b.ppm.gz"
```

The two original map receipts use the name `tube3-depth` at their pinned revisions. A fresh standalone map replay is named `tube3-map`. The current `tube3-depth` study propagates the depth alternatives.

## A camera test using the original 96 blocks

[Original profiles and reductions](original.json) · [Reconstruction](imaging.py) · [Observed trap curves and imaging method](https://arxiv.org/pdf/1507.02223#page=14)

D2 reconstructed every old profile from the mode blocks at `4f0f844`. The fitted trajectories for both dynamics and all five preparations reproduce the previous comparison. The following last positions are in cells for the equal mixture at an assumed period of 50 ms.

| Trap and dynamics | Physical centre | Pixel mean | Gaussian centre | Pixel skewness | Gaussian with broader blur |
|---|---:|---:|---:|---:|---:|
| Weak, local | 10.47544 | 10.47543 | 10.49206 | −0.016 | 10.48703 |
| Weak, wave | 10.47603 | 10.47602 | 10.49304 | −0.016 | 10.48788 |
| Strong, local | 7.45270 | 7.45260 | 8.89781 | −0.600 | 8.14043 |
| Strong, wave | 7.40124 | 7.40114 | 8.80470 | −0.576 | 8.06574 |

Under strong confinement the pixel distribution has a tail towards lower positions. A single Gaussian emphasizes the peak. The pixel mean tracks the simulated density centre closely even when the fitted centre shifts by more than a cell. In both weak cases the excess over the measured 9.01 ± 0.21 is present before projection. For the strong case the measured value is 7.34 ± 0.64. The broader blur treats the quoted 3 μm resolution as a standard deviation. It changes the comparison substantially. Preserve the original FWHM interpretation and fit alongside all controls. A different fit cannot replace the published observable on the basis of agreement. A wall artefact could also produce an asymmetric density.

## Scheduled comparisons

[Propagation](paired.py) · [Mode reduction](reduce.py) · [Comparison](review.py) · [Tests](test_resolution.py) · [Input and pilot receipts](pilots.json)

Each primary short run evolves exactly the same trapped eigenvectors in both dynamics and samples their states every quarter cycle. The local state used for comparison is the symmetric average of its two time levels. Normalize both states per initial mode. Record one minus their squared absolute overlap, the total variation of their axial densities, the signed action centres and transverse population. We average these diagnostics over the same thermal occupations and twists. The overlap discards individual mode phases and can depend on the mode basis within a degeneracy. Agreement on this preparation would leave the full state maps for other inputs open.

* **Clock and spatial resolution.** `clock`, `quarter`, `joint`, `small` and `axes` compare 5 and 15 ms, retaining 2.5 ms at two grids. The baseline uses 16 × 10 sites, eighth order. The finer grid uses 20 × 14 sites, twelfth order. Vary that grid to 24 × 14, 20 × 18 and 24 × 18 with the stencil fixed. Compare half and quarter time steps at both principal grids. For the uniform shift reuse the same eigenvectors, shift their energies and keep the exact local update count. `mirror` reverses the drive and corrects its sign only in the comparison. A sign reversal under refinement disqualifies a claimed distinction. Report the signed changes even when both pass.
* **Calibration and full curve.** `depth` compares the two disputed readings at 0.97 and 1.03 times the labelled long depth and the rescaled value. Use `joint` as the identical-grid primary. Combine `clock`, `curve` and `slopes` to score all eleven with halved steps. `transfergrid` independently checks both six-cycle slopes with finer spacing at the original step setting. Keep all five preparations. No selection by speed.
* **Saturation.** `near` moves the strong and weak walls from ±16 and ±24 to ±24 and ±32 cells. `far` moves them to ±32 and ±40. `traptime` halves the steps on the first widened domains. Compare the entire fitted trace, first moment of the pixels, raw centre, edge occupation, skewness and fitted width. Retain the two absolute positions before subtracting them. S11 does not specify the period in its caption. These checks condition on 50 ms. The two S3c timings remain separate in the earlier report.

The first five [pilot attempts](first-attempts.json) at `8db4dd6` stopped before propagation. The regression test requested 400 steps below the small-box clock guard. Revision `eacbb2b` keeps the guard and tests 800 and 1,600 steps against 6,400 for the wave. All five pilots passed nine tests each. The failed attempts remain in the history and contribute no scientific result.

## Interim results from the matched clocks

The [clock and reflection comparison](clocks.json) follows the same occupied initial states for two cycles on a 16 × 10 grid. Each row uses the same spatial operator for both methods. Gaps are local minus wave in cells per cycle. The energy shift column gives the change in the local image from setting the energy offset to zero at exactly the same local update count. State mismatch is the thermal mean of one minus squared overlap for each normalized pair of states.

| Period | Step | Image gap | State mismatch | Change with energy shift |
|---|---|---:|---:|---:|
| 5 ms | Half | +0.000677 | 0.0004763 | −0.01040 |
| 5 ms | Quarter | +0.000169 | 0.0000298 | −0.00266 |
| 15 ms | Half | +0.002091 | 0.0016670 | +0.00558 |
| 15 ms | Quarter | +0.000529 | 0.0001042 | +0.00100 |

Halving the step again shrinks the position gap about fourfold and the state mismatch about sixteenfold at both speeds. The latter is a squared quantity. Both behaviours are consistent with a second-order time error. The local update uses the same Hamiltonian in a centred time difference. These trials test convergence for this preparation and give no evidence for a distinct physical delay. The reversal check retains the opposite signed drift at 2.5, 5 and 15 ms.

The [20 × 14 comparison](finehalf.json) changes the grid, stencil and the local stability step. At 15 ms the predicted fraction outside the uncoupled transverse ground mode changes from 0.132 local and 0.119 wave to 0.384 and 0.389. Even its ordering changes. The fitted positions remain inside two reported widths at all three periods on both grids. Do not equate time convergence at fixed spacing with convergence of the internal physical state.

## Depth sensitivity at fixed spatial resolution

The [recovered comparison](depth-comparison.json) uses the same 20 × 14 grid and half-step settings at each depth. All ten checks passed before the [new reduction](depth-score.json). The original equal mixture gives the following fitted displacements in cells per cycle. The measurements are 0.560 ± 0.110 at 5 ms and 0.774 ± 0.095 at 15 ms.

| Long depth in recoil energies | 5 ms local / wave | 15 ms local / wave | Signed 15 ms error in reported widths, local / wave |
|---|---:|---:|---:|
| 29.1 | 0.606 / 0.603 | 0.586 / 0.583 | −1.973 / −2.010 |
| 30 | 0.451 / 0.450 | 0.940 / 0.940 | +1.755 / +1.749 |
| 30.9 | 0.596 / 0.593 | 0.970 / 0.970 | +2.070 / +2.063 |
| 36.126, rescaled | 0.819 / 0.817 | 0.995 / 0.995 | +2.329 / +2.330 |

At 29.1 and 15 ms only the local prediction is inside the two-width window for the primary preparation. Both miss with the ten-atom preparation and both pass with twenty atoms or the broader blur. At 30.9 both miss high across all five preparations. At 5 ms the nominal prediction is below both adjacent trials. The scale of these changes warrants checking the depth response on finer grids and through independently constrained beam profiles before attributing the result to a resonance or selecting a mechanism. The ±3% inputs are stress tests, with no assigned calibration probability.

## Full speed series with half steps

The [automatic comparison](speed-evidence.json) joins the three scheduled reductions for all nine periods and both six-cycle transfers. At the quoted depth, both the local and wave calculations keep all eleven fitted positions within two reported uncertainty widths. The equal mixture gives mean absolute normalized errors of 0.536 and 0.535 respectively. At 15 ms both predict a larger displacement than observed, by 1.57 and 1.55 widths. The two 50 ms transfers retain positive residuals for both calculations. All five preparation choices preserve the displacement verdicts. The ten-atom choice fails the separate initial width check against the same typical 3.7 ± 0.5 pixel reference throughout. This check is reused across settings. Keep the finer spatial grids, enlarged domains and depth dependence separate.

The [optical depth study](beam/README.md) now checks whether a fixed intensity distribution moves both speed readings, with the [eleven-reading transfer](beam/series/README.md) preserving the two successful six-cycle slopes.

## Collection

The [13 studies](jobs.json) use `f5bfa6ea90452e64bfc4e1898840f87e32096397`. The original [six dependent reports](joins.json) and phase check use `96bd1ffb8e5533f127114664edccb4564312bcaf`. **Collect the replacement combined report `9fb74dde363a4e01a3cc41e4cea9f835` and depth comparison `64279aa1a3944642abba21de6c5a1401` at revision `d5bd4d3`.** [Worker snapshot](node-status.csv) records actual assignments as of the collection time. It includes the eight completed diagnostics and pilots, excludes the five superseded pilot attempts and lists unassigned jobs with a dash.

All 144 depth propagations finished. Their first reduction `ce40738f58054522adb7c2e1b90ef39b` required bitwise identical eigenvector-derived depths across machines. For the same rescaled 5 ms case, D1 and Brain returned 36.12564161794997 and 36.12564161794995 with identical clocks. This blocked the original depth and combined reports. The [replacement score](interim.json) at `81df07b` uses the original 144 IDs, verifies the derived value against a fresh reconstruction and records its range. Only the derived depth permits a spread of up to 32 floating-point spacings. Step counts, phases, literal depths and measurement limits remain exact. The three historical failure records remain visible. Follow the `replaces` fields for the active attempts.

```sh
z=foundations/local_dynamics/motion_phase/connected_pump/links/circulation/probes/transverse/cloud/resolve
python3 -S -m foundations.local_dynamics.motion_phase.connected_pump.links.circulation.probes.transverse.cloud.resolve.workers
for j in $(jq -r '.[].id' "$z/interim.json" "$z/joins.json") $(jq -r '.studies[].score' "$z/jobs.json")
do
    if python3 -S -m rip_queue.client status "$j" | jq -e '.run.status=="completed"' >/dev/null
    then
        python3 -S -m rip_queue.client fetch "$j"
    fi
done
```

Read `build/brain-compute/results` for the retrieved packets. Each study score preserves parent hashes. The final comparison checks the revision, expected study name, receipts, parent list and coverage. Camera profiles for the new long runs live in their individual study scores.
