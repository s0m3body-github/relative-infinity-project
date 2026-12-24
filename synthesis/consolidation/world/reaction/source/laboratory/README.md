# Which dimensions does the instrument actually see?

23 December 2026 · [Calculation](method.md) · [Frozen tests](protocol.md) · [Node evidence and reproduction](runs.md) · [Where the local rule came from](../README.md)

**Start with the surveyed apparatus. A smaller description is justified for a particular reading only when it preserves the prediction to the required precision.** The same set of 62 spatial links gives the forces on two laboratory instruments and the gravitational potential along two atom clouds. The gravitational strength, measured dimensions, detector conventions and criteria were fixed before scoring. The mesh spacing is a resolution choice. None of these comparisons measures a minimum source size.

| Experiment | What the observations resolve | What we can simplify in these tests |
|---|---|---|
| Hanford rotating weights | The twofold and threefold mass patterns | Treating each individual weight and the mirror by their centres retains all 17 nominal decisions. Their locations on the wheel still matter. |
| Maryland pendulum | The spacing between opposite proof positions | At fixed surveyed mass the exterior reading cannot distinguish the tested spherical profiles. |
| Stanford atom interferometer | The spatial extent of the tungsten sector near the atoms | A thin arc retains the 24 decisions of the full sector. Putting all its mass at its centre of mass loses six. |

These are retrospective comparisons. The weak gravitational limit is shared with the conventional calculation, and the instruments retain their own response models. The [finite source instability](../derivation.md#the-point-source-obstruction) concerns a prescribed internal coordinate responding to its own field. The present experiments measure fields outside driven or stationary sources. Using a centre to summarize an exterior field does not require the physical body to have zero volume.

## A rotating source and a mirror

The [2019 Hanford forces](https://arxiv.org/pdf/2107.00141#page=10) and the [later optical comparison](https://arxiv.org/html/2609.01917v2) give distinct readings. Gravity acts on X, laser pressure on Y. Both arms share the interferometer readout. The [numerical predictions](isolated_results.json) meet the original two-error tests at all nine measured peaks and all eight swapped pairs. The published nominal references do too. Repeating the two experiments here and in Maryland with the same Tu torsion-balance value of G preserves their nominal decisions.

| Peak at 9.56 turns/s | Observed, pN | Finite field | Prediction minus observed | Published reference | Reference minus observed |
|---|---:|---:|---:|---:|---:|
| Twice per turn | 19.28 ± 0.21 | 19.15264 | −0.12736 | 19.16 | −0.12 |
| Three times per turn | 9.15 ± 0.24 | 9.05826 | −0.09174 | 9.06 | −0.09 |

The centre approximation for the separate weights and mirror predicts 19.09595 and 9.01705 pN. Keeping the twofold moment alone loses all five threefold force readings and all four threefold optical comparisons. Replacing the complete wheel by its stationary centre loses every alternating force. Keep the [two-byte and shape reductions with their joint survey bounds](../../../../../../gravity/rotating_source/README.md) and their restriction to amplitudes. Reversing the shaft conjugates the computed coefficients. The measurement supplies no absolute phase for a speed test.

**The first torque error came mainly from the box.** The [original finite box](laboratory_results.json) at 12.5 mm pitch gave 19.11953 pN at twice the shaft rate. It also left a spurious combined torque on the two bodies. Using successively more distant boundaries with the same local operator reduced the relative torque from 0.003566 to 3.70 × 10⁻⁸. At three times the shaft rate it fell from 0.002025 to 6.96 × 10⁻⁸. That ratio uses the peak force times the surveyed horizontal separation. It diagnoses the calculation and was never used to set a force or an error bar.

The finest corrected peaks differ from a direct volume integral by less than 0.0000032 pN at the same quadrature. Raising the mass and phase quadrature changes them by 0.000067 and 0.000056 pN or less. Doubling the pitch gives relative torques 5.88 × 10⁻⁷ and 1.10 × 10⁻⁶. The coarse 50 mm mesh has a slightly larger twofold torque after correction. The [box and orientation tests](boundary.md) support numerical convergence. They supply no measurement of a gravitational torque or a proof of exact rotational symmetry on the lattice.

**Two survey changes still fail.** The [matched geometry check](phase_results.json) keeps the reported denominator fixed and recomputes both predictions at all 27 input settings. Moving the wheel 2.4 mm closer or shifting every input to its lower quoted value makes the first optical threefold difference miss. In the distance-only case the observed difference is +0.014795 ± 0.0119196. The predicted difference is −0.0101255 with the original shared-input error floor 0.0118628. The entire conventional force enclosure also misses, giving differences between −0.010310 and −0.009928. The nominal comparison passes. The two offsets are stress tests of the calibration, with no change to the original surveyed centre or inferred probability of a discrepancy.

## A finite gravity gradiometer

[Moody and Paik](https://physics.umd.edu/studinfo/courses/Phys798g/Paik07/Paik_PRL93.pdf#page=4) reported a three-direction measurement with a 0.1905 m baseline. Using the stable channels and the gyro correction, the reading before baseline removal is −3.985 ± 0.310 mE at two errors. The isolated field gives **−4.16135 mE**, a residual of −0.17635 mE. The full inverse-square reconstruction gives −4.16189 mE, a residual of −0.17689 mE. Their own simulation gave −4.04 ± 0.11 mE. Its difference from the reconstruction remains open. Their final +0.058 mE after subtraction reuses the same observation.

Holding everything else fixed, half the detector baseline gives −1.04020 mE. The zero-baseline continuum trace vanishes outside matter. Both changes fail. The axis-only spatial control at the two coarser pitches also fails. With all 62 links the 200, 100 and 50 mm results are −4.02615, −4.15344 and −4.16135 mE. The closest value to the measurement is the coarsest one. The resolution study prevents selecting that numerical error as a physical correction.

**The printed pendulum diameter is inconsistent with the mass.** [Page 1196](https://physics.umd.edu/studinfo/courses/Phys798g/Paik07/Paik_PRL93.pdf#page=2) gives 0.324 m diameter, a 6.4 mm aluminium shell, lead core and 1,498 ± 3 kg. With [NIST lead density](https://physics.nist.gov/cgi-bin/Star/compos.pl?matno=082&mode=text) and [aluminium density](https://physics.nist.gov/cgi-bin/Star/compos.pl?matno=013), the printed dimensions give 184.6 kg, or 202.1 kg even if filled entirely with lead. Reading 0.324 m as the radius gives 1,545.4 kg. The measured mass with the idealized construction implies a radius of 0.32070 m. The [laboratory's account](https://www.physics.umd.edu/GRE/isl.htm) corroborates the 1.5-tonne scale. The actual diameter remains unresolved.

Preserve the measured mass in all three size controls. Each prediction and the centre-only control agree within 0.000001 mE at the finest resolution. That insensitivity is expected for an exterior spherical field. The reading cannot recover the radius or settle the apparent printing problem. The alternative model filling the whole accelerometer housing gives −4.17495 mE. Its assumed active volume lacks an independent calibration.

## A close encounter with a tungsten sector

The [two-laboratory test](response/README.md) follows the upper narrow discrepancy into Florence. Spreading the response over a sphere rescues the Stanford settings alone. The discrepancy reappears in the independent atom phase. The same study checks a separate horizontal camera shot and the corrections allowed by the other Stanford heights.

The [Stanford experiment](https://par.nsf.gov/servlets/purl/10340035N#page=2) compared rubidium phases with and without a 1.25 kg source. Use the [same nine runs](../../../../../../foundations/five_dimensional_model/clock_and_fall/ring/fig2.csv), corrected output momenta, one position calibration, both narrow phases already scaled by 13, and the original subtraction inside each run. Each row below is measured in archive radians. The first uncertainty is statistical. The signed pulls include the corresponding placement uncertainty.

| Setting | Observation | Full sector | Full pull | Thin arc | Centre only | Published midpoint | Published pull |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wide, −0.276 cm | −0.26965 ± 0.00857 | −0.26266 | +0.39 | −0.26368 | −0.40735 | −0.25684 | +0.74 |
| Wide, +4.31 cm | −0.23832 ± 0.00600 | −0.26409 | −1.40 | −0.26531 | −0.42711 | −0.26099 | −1.34 |
| Wide, +8.95 cm | −0.17398 ± 0.00779 | −0.17321 | +0.04 | −0.17394 | −0.28870 | −0.18029 | −0.33 |
| Upper, +4.31 cm | −0.05435 ± 0.03366 | +0.09005 | +2.68 | +0.09382 | +0.23790 | +0.05082 | +2.01 |
| Upper, +8.95 cm | +0.24485 ± 0.03861 | +0.35518 | +2.34 | +0.35670 | +0.54769 | +0.29089 | +1.08 |

The sector and arc pass six of six wide settings, ten of twelve narrow readings and five of six derived differences. The published bands pass one additional narrow reading. The upper and deflection-subtracted phases at 4.31 cm remain shared misses. The centre-only model fails three wide settings and six other readings. Keeping the full-sector placement errors fixed gives the same decisions. The 24 comparisons share data, especially the derived differences. Counting them does not give a joint significance.

The [same-link potential](potential.py) at 1 mm pitch differs from the earlier continuum-sector calculation by at most 2.12 × 10⁻⁸ rad across the 24 channels. Removing radial thickness, vertical thickness or both leaves the same decisions. The thin arc can change a phase by 0.00665 rad, so equal decisions do not imply equal phases. The [earlier incoming drift, bounded placement, common rear displacement, two individual 8.95 cm runs and population contrasts](../../../../../../foundations/five_dimensional_model/clock_and_fall/ring/timing/README.md) remain separate controls. The authors' time traces are simulation output.

## Can velocity spread explain the remaining reference-only success?

At 8.95 cm the corrected upper reading needs a reduction of at least **0.01608 rad** to reach the original two-error boundary. The [paper](https://par.nsf.gov/servlets/purl/10340035N#page=1) gives a launch width of 2 mm/s. Suppose the selected velocities in each cloud have zero mean deviation and longitudinal RMS at most that value. Assume common shifts of both arms within a cloud, unchanged transverse paths and no velocity dependence in the laser response. Under these assumptions the [distribution-independent bound](velocity.md) on the phase change is 0.006001 rad with spreading starting at the splitter and 0.011998 rad with up to 380 ms of prior free spreading. The latter still leaves at least 0.00403 rad after allowing for the original integration error. The [Gaussian calculation](velocity_results.json) at 380 ms changes the phase by −0.000193 rad.

The one-second example gives a bound of 0.02663 rad and is inconclusive at 8.95 cm. The launch number alone cannot establish the detected velocity mean, distribution or spreading time. With the original position allowance held fixed, the tested centred widths explain too little in the shorter examples. A changed mean velocity, selection by finite laser pulses and transverse correlations remain live. The 4.31 cm upper discrepancy survives even the one-second bound.

## Decision and handoff

For the next simulator iteration keep the finite mass distribution and detector geometry as the common inputs. Permit the centre or arc approximation only for an observable whose tolerance has been checked. The [pulse and atom-count study](selection/README.md) keeps the **two separate 8.95 cm runs**. Its centred filters preserve the discrepancy and a deliberate resonance bias gives conditional agreement on the pooled phase. The earlier Stanford experiment independently constrains how lost atoms affect the measured counts and contrast. Keep those controls before transferring a correction to the phase.

[All 525 scheduled jobs](runs.md) completed. The [registered simulation](regression.json) passed 976 tests and retained its two parity digests, 260 cases, 8,926 readings and 55 open priority targets per preparation. This study establishes a shared weak-field calculation on the surveyed experiments. It makes no new GR/SR parity claim for other regimes. No published or registered prediction was replaced.
