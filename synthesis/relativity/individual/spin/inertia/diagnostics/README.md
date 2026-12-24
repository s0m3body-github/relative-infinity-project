# J0651 fault isolation

22 December 2026 · [Original discrepancy](../README.md#one-earlier-velocity-measurement-changes-the-verdict) · [Study IDs, pinned code and replay](../../../../../../repo/continuity/individual-parity.md#j0651-fault-isolation)

**Two different failures appear in the same experiment.** At fixed stellar parameters where GR fits, changing the orientation of a stored signal can recover the timing reading. At the velocities of both nominal Gemini light-curve fits the tighter reading is out of reach even if the entire wave is transmitted. Changing both velocities together can leave the light curve unchanged. Independent constraints on the companion's radius and orbital velocity are therefore decisive.

Derivatives are in 10⁻¹² s/s. The [preliminary 2019 eclipse measurement](https://files.speakerdeck.com/presentations/8517485f847e40029f872d11760c1acd/slide_15.jpg) is −9.090 ± 0.023. The [older survey](../../../../../../gravity/compact_binary/strong_fall/moving_shell/stress/delay/observations.md) accepts magnitudes between 8.45574 and 9.52250. These comparisons share observations. Leave the original registered simulator unchanged.

The [next comparison on withheld orbits](brightness.md) changes the ratio of the two speeds. It isolates the five-pixel discrepancy to the sensitivity of the inferred velocity to one cosine at twice the orbital frequency. The earlier failed fits below remain controls.

## 1. Reproduce the failed test before changing the model

At the archived [GR fit at the earlier primary velocity](../hermes-velocity.json), keep 0.2775624 and 0.5140911 solar masses, 0.03596 and 0.01319 solar radii, inclination 86.3°, and the same gravity, detector, mode tables and matched spin inertias. The two projected velocities are 616.89999 and 333.06987 km/s. This geometry used timing information.

First hold the fitted spin-up at 0.966037 times orbital acceleration. GR gives −9.090000. The quarter-amplitude storage law gives −8.578226. Let the stored signal retain the same components in rotating matter with each star spinning at 95% of the orbital rate. The output changes to **−9.088665**. A coordinate transformation alone makes no difference. This change specifies which physical direction the star remembers.

Next keep the ratio of spin frequency to orbital frequency constant at 95%, so the spin-up fraction is also 0.95. Vary one return at a time. A positive residual means the predicted decay is too slow.

| Rule at identical inputs | Predicted rate | Model minus eclipse | Within one error |
|---|---:|---:|---|
| Prompt GR | −9.086211 | +0.003789 | Yes |
| Both returns keep inertial orientation | −8.574650 | +0.515350 | No |
| Only the companion carries its return | −8.579578 | +0.510422 | No |
| Only the primary carries its return | −9.046106 | +0.043894 | No |
| Both carry their returns | −9.084877 | +0.005123 | Yes |

The primary accounts for most of the change. The companion matters at the precision of the new clock. Carrying both gives χ² 12.26 on eight subsequent arrivals against 15.51. The eleven adverse eclipses still fail at 28.50 against 19.68. Every branch in the [42-geometry experiment](transport.json) retains that failure.

### Which part is demonstrated?

A quadrupole rotates at twice the angle of the material. The [transport calculation](transport.md) therefore replaces the phase accumulated over delay τ from 2Ωτ to 2(Ω−Ωᵢ)τ. Tests use an independently rotated Cartesian tensor, an arbitrary coordinate rotation, reversed sign, missing factor of two, double rotation and the zero and synchronous limits. With no lag the change recovers the prompt answer by construction.

There is a stronger check away from that limit. At all eight archived velocity geometries selected for a GR match with spin feedback, the [second-moment bound](transport.py) keeps the carried prediction within **one eclipse error for every independent pair of constant spin ratios between 0.95 and 1**. At the 616.9 km/s geometry the entire magnitude interval is contained in [9.08452, 9.09804]. Every one of those eight geometries also satisfies the necessary prompt heat limit under the updated central temperatures. With the older, cooler secondary, a 5% lag fails that heat test at the example geometry. A 1% maximum lag passes the luminosity bound for both temperatures at all eight.

The eight examples are reused fits. Their number supplies no independent probability. The [usual tidal forcing frequency](https://arxiv.org/pdf/1211.1393#page=13) motivates testing this rule. Applying it to the delayed *orbital radiation* is an additional physical hypothesis. We have no measured spin ratios, no dynamical torque selecting them and no derivation of the stored tensor's angular momentum transfer. The periods assume spherical interiors rescaled to these stars. The exercise identifies a consequential choice in the implementation. It cannot establish that nature chooses it.

## 2. Can data reduction manufacture the missing speed?

The fixed-orientation model requires K₁ above 628.15 km/s under the earlier [two-error spectroscopic comparison](../conditions.md). Three related velocity estimates give different decisions at that cut.

| Input | K₁ in km/s | Two-error upper edge | Original delayed fit |
|---|---:|---:|---|
| [2012 adopted uncertainty](https://arxiv.org/pdf/1208.5051#page=2) | 616.9 ± 5.0 | 626.9 | Excluded |
| [2019 slides](https://files.speakerdeck.com/presentations/8517485f847e40029f872d11760c1acd/slide_12.jpg) | 617.9 ± 5.8 | 629.5 | A fit exists |
| [2020 ELM Table 3](elm.tsv) | 617.9 ± 5.0 | 627.9 | Excluded |

These are alternative cuts on the same updated spectroscopic box. The 2020 row changes the decision even though its central speed is identical to the slide. The restricted case uses both specified spectra and the graph as printed. Allowing an arbitrary secondary phase or uncertain last digits leaves the catalogue case open. The 2012 cut remains below the more permissive threshold.

The [78 published velocities](spectroscopy.md) cannot identify exactly how 79 reported spectra became the catalogue rows, or how the Keck data on the slide entered its quoted result. The following are controlled reruns on the public rows.

| Fit at the 2012 photometric period | K₁ | Formal error | χ² / degrees of freedom |
|---|---:|---:|---:|
| Common phase and zero, quoted errors | 614.715 | 5.247 | 176.10 / 75 |
| Separate phases and zeros, quoted errors | 615.053 | 5.269 | 129.12 / 71 |
| Common, extra 15 km/s in quadrature | 615.727 | 5.865 | 141.11 / 75 |
| Common, extra scatter estimated on the same data | 617.557 | 8.081 | 75.00 / 75 |
| Separate phases and zeros, equal weights | 617.885 | 5.231 | 145.68 / 71 |

The agreement of the last amplitude with 617.9 does not identify the original procedure. Changing which night is omitted moves the quoted common fit from 606.03 to 624.90. Under that fit, zero, one and two corrections for the 90-second shutter give 600.823, 614.715 and 628.929 km/s. **Applying the correction twice would manufacture a passing speed.** The known-input tests catch this mutation. There is no evidence that the observers applied it twice.

The cost Δχ² of imposing K₁ = 628.15 drops from 6.56 with quoted errors to 4.49 with the illustrative survey-median addition and 1.72 after estimating extra scatter. Under the quoted weights the simulated standard deviation is 5.22 km/s for Gaussian errors, 7.89 for independently signed exposure residuals and 7.99 or 10.35 for two choices of orbital blocks. Each of the twelve [resampling comparisons](spectroscopy.json) uses 10,000 draws. These conditional results describe sensitivity to the error model.

### Numerical failure found and repaired

Six of 48 solver cases failed the independent linear test. All used nightly velocity offsets with one phase. The nonlinear stopping point differed from the linear amplitude by up to 0.000156 km/s across fits and deletions. Eliminate the nightly means by weighted centering of both the observations and the sine and cosine columns. Then initialize the nonlinear solver at the centered solution. Its maximum disagreement in those six cases fell below 1.1 × 10⁻⁹ km/s. The [test](test_spectroscopy.py) replays the original discrepancy and enforces the same acceptance threshold. That numerical error was much too small to explain the physical gap.

## 3. Check the observer's clock

Using the rounded catalogue period as an exact clock for all three nights is a deliberate failure. It gives 286.68 km/s and χ² 11,007.63. Allowing separate nightly phases and offsets gives 614.93. A rounded period cannot be transported across that date range at full phase accuracy.

With the photometric period, converting the recorded heliocentric dates to barycentric dates under two possible input time scales changes the common fit from 614.715 to 614.640 km/s. For all 18 combinations of clock, ephemeris and weighting, training on two nights and predicting the third favors 621.89999 over 628.15 in total χ². Individual nights disagree. For example, with a UTC input interpretation and the 2012 period derivative the totals are 197.58 and 201.83. The middle night slightly favors the higher speed. These are repeated analyses of the same velocities.

Across the [sampled distances and smooth Galactic models](clock.md), the apparent derivative minus intrinsic derivative ranges from +0.000054 to +0.000504. The DR3 central input in the adopted three-component Galaxy gives +0.000157. The [continuous force bound](clock.json) permits a negative shift of magnitude at most 0.001159 across these models, smaller than the 0.004934 needed even for the rounded one-error timing edge. No correction was applied to the slide. Unreported processing, local accelerations or a third body lie outside the test.

## 4. Remove the timing-selected geometry

[Frozen optical inputs](geometry.json) · [Independent formula and inverse test](optical.md) · [Results for all 260 fits](optical.json)

The Gemini fits used light and primary velocity data with the orbital decay forecast disabled. Keep their geometry unchanged, with the same stellar profiles as above. The numerical results below use constant spin ratios of 95% for both stars. The ceiling allows any spin-up through full tracking and any transmission of normalized amplitude at most one with the table allowance.

| Full nominal Roche fit | Five pixels | Seven pixels |
|---|---:|---:|
| Inferred K₂ in km/s | 310.954 | 328.138 |
| GR | −7.94810 | −8.90054 |
| Fixed orientation | −7.46859 | −8.36258 |
| Carried by both stars | −7.94685 | −8.89913 |
| Fastest possible magnitude, rounded up | 7.95903 | 8.91309 |
| Minimum K₂ for older survey, rounded down | 320.453 | 319.731 |
| Minimum K₂ for 2019 within two errors, rounded down | 331.228 | 330.490 |

With five pixels the older survey requires more power than prompt GR can deliver. With seven pixels GR and the rotating version pass the older survey while the original fixed orientation misses. Both nominal geometries miss the tighter two-error lower edge of 9.044 **even under perfect transmission**. The seven-pixel secondary radius of 0.0140021 solar radii also exceeds the updated two-error upper cut of 0.01385. The speed inversions above hold K₁, fractional radii and inclination fixed. They are conditional thresholds.

The direct velocity and reconstructed mass calculations agree to within 1.5 × 10⁻¹⁴ in the largest absolute difference across G, feedback and dimensionless frequencies. For the older survey, the main Roche results without imposing any second optical cut are as follows. Each cell counts analyses of overlapping exposures.

| Free companion speed | Geometries | GR | Fixed orientation | Carried | Carried recovers GR pass lost by fixed | Fixed pass lost by carried |
|---|---:|---:|---:|---:|---:|---:|
| Five pixels, all exposures | 5 | 0 | 0 | 0 | 0 | 0 |
| Seven pixels, all exposures | 5 | 5 | 2 | 5 | 3 | 0 |
| Five pixels, four training splits | 20 | 4 | 0 | 4 | 4 | 0 |
| Seven pixels, four training splits | 20 | 7 | 6 | 7 | 5 | 4 |

The seven-pixel splits expose four regressions that aggregate counts hide. Imposing the Brown box on those splits leaves five passes for GR and rotating storage and none for fixed storage. Keep the four adverse cases in the unconstrained test.

Of the twenty full-data fits, only the seven-pixel Roche reduction **including the flagged exposure** gives a two-error 2019 timing pass for GR and rotating storage at 95%. It gives −9.12801 and −9.12654 respectively. Its primary mass of 0.277458 solar masses exceeds Brown's limit and its companion radius of 0.014228 solar radii exceeds the updated limit. It fails all three optical boxes. Across all 260 fits there is no joint match to the updated spectroscopic box and the two-error eclipse band at this spin setting. The eleven adverse eclipses remain above 28.47 versus the limit of 19.68.

## 5. Which measurement blocks the fit?

The [velocity search](shape.md) frees both speeds while keeping the observed fractional radii and inclination of each fit. Each of the 100 free-speed geometries was tested against three optical calibrations. The [results](shape.json) retain the 32-, 128- and 512-cell bounds, each single change to the optical cuts, and the actual velocity pairs where found. A slower upper bound rules out every passive model in the test. A GR example is conditional on adjustable spin-up. Moving the velocities can worsen the light-curve fit, a cost deliberately omitted here.

| Nominal Roche shape, updated spectroscopic calibration | Magnitude ceiling, rounded up | Within the 2019 two-error band |
|---|---:|---|
| Five pixels, all cuts | 9.22201 | GR example at 613.829 and 335.242 km/s |
| Seven pixels, all cuts | 8.52250 | Excluded |
| Seven pixels, widen only primary speed to the Keck interval | 8.72433 | Excluded |
| Seven pixels, omit only companion radius | 9.55387 | GR example at 616.510 and 333.871 km/s |
| Seven pixels, earlier Brown inputs instead | 9.35055 | GR example at 620.546 and 329.836 km/s |

**The seven-pixel reduction is sensitive to the companion radius.** Removing either mass bound, the primary radius or the inclination separately leaves the same 8.52250 ceiling. The tighter radius forces a smaller total speed because the fractional radius is fixed. Even the wider Keck speed range cannot reach 9.044. Removing the companion radius permits a GR example with spin-up fraction 0.503. This says where the constraints conflict. It gives no reason to drop a measured radius.

This exclusion holds for all five full-sample seven-pixel settings under both brightness prescriptions and both updated calibrations. With the companion radius removed, every one has a GR example. The held-orbit splits are less uniform. Of twenty seven-pixel Roche training fits under the updated spectroscopic cuts, three have incompatible optical constraints, eleven have insufficient power and six have a GR example. The observations overlap. The Brown results and all partial failures remain in the data.

Two [numerical regressions](test_shape.py) protect the conclusion. Taking the reciprocal of a fifth power on the fixed 96-bit grid lost over 1% in relative interval width. Inverting the speed first and multiplying the scaled coefficient one factor at a time repaired this. Separately, a fixed velocity sum still allows different mass ratios. The test now checks containment on that whole interval and verifies the rate and feedback against an independent formula with both speeds fixed. The rate width must then be below 10⁻¹⁰.

## 6. Which velocity changes are invisible to the light curve?

The [software test](scale.md) changes both orbital velocities by the same factor $s$. In this reduction the flux calculation takes the ratio of the two velocities. The eclipse delay and brightness harmonics are fitted separately. At fixed orbital period and fractional geometry the inferred radii scale as $s$, masses as $s^3$ and the predicted period derivative as **$s^5$**. With the same stellar profiles the dimensionless response times and spin feedback stay constant. The separate velocity measurement breaks this symmetry. A model that predicted the eclipse delay or beaming strength independently could also break it.

On all 80 held fits the [returned comparisons](scale.json) reproduced the archived weighted losses within 2.3 × 10⁻¹¹. Increasing both speeds by the factor 65/64 changed predicted normalized flux by at most 1.37 × 10⁻¹⁴. Doubling both changed it by exactly zero in the returned arrays. Changing just one speed produced a difference above 10⁻⁸ in every fit for each of the two controls. The largest rescaled discrepancy against independent mass reconstruction and mode summation was below 2.85 × 10⁻¹⁴.

Hold both spin ratios at 95%. Each of the following comparisons uses the **same nominal seven-pixel Roche brightness curve** and the preliminary two-error eclipse band. The scale limits below are approximate. The [calculation](scale.py) intersects bounds in the fifteenth power of the scale before rounding.

| Calibration | GR | Fixed orientation | Carried by both stars |
|---|---|---|---|
| Brown | 1.003203 to 1.005236 | Excluded by primary mass | 1.003235 to 1.005268 |
| Updated spectroscopy | Excluded by companion radius | Excluded by companion radius | Excluded by companion radius |
| Updated spectroscopy without the companion radius | 1.003203 to 1.005236 | Excluded by primary mass | 1.003235 to 1.005268 |

Under Brown the GR and carried intervals overlap. For example, the carried calculation reaches −9.08991 at 619.523 and 329.533 km/s, inside the shared interval. The fixed orientation would need at least 1.01579, above the Brown mass ceiling of 1.00621. With updated spectroscopy the radius restricts the scale to at most 0.98914, in the opposite direction to the needed change. In the five-pixel fit the primary velocity is decisive. The carried calculation needs at least 1.02620 and the updated primary speed permits only 1.02043.

The seven-pixel Brown overlap occurs in each of the five full Roche settings for GR and carried storage. It survives in only five of twenty seven-pixel Roche training fits for each. None of the five full fits with a free second harmonic gives this overlap. Under the updated spectroscopic calibration none of the 100 free-speed geometries admits the carried solution by a common rescaling at 95% spin. These are calibration sensitivities. The common scale was selected with the clock in view, and the shifted speeds carry an independent spectroscopic cost. The fit supplies neither a measured spin nor a prospective prediction.

## 7. Protect the original measurement

The [full private replay](regression.json) passed all 968 software tests without skips. Both preparations produced 260 registered cases, 164 reference passes and 55 open priority targets across the entire project. The registered J0651 survey case passes for both laws under its original full criterion. Its narrower adverse calibration and the newer clock are separate tests. None of the conditional fits on this page updates those decisions.

The [published edition replay](edition.json) includes the release supplement. Its two preparations matched all tracked decisions, with 261 cases, 165 reference passes and 52 open targets in each. The Brown calibration failure and the original universal shadow law remain in that edition. Counts in the two editions use different registers.
