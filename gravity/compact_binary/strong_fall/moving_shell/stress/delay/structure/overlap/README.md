# How much orbital stress can a white dwarf store?

The same mass-ratio law reaches the independent J1539 gravity interval for every passive return at the central shape. One response time per star changes the gravity by at most 0.000190 dex across the shape box. The fixed-quarter J0651 comparison now separates the original wide mass calibration from the tighter Brown exclusion. [Eclipse clocks, Keck spectra and model error bounds](eclipse/README.md)

**The revised Hajduch law passes eight J0651 eclipse arrivals that the earlier law failed. At J0348, ordinary stellar oscillations coupled through the same quadrupole that excited them store too little stress to reach the radio timing band on the original optical calibration.** The second conclusion needs only the star’s moment of inertia and its response to a steady tide. It applies even if some individual oscillation periods are arbitrarily long. [Derivation and reproduction](method.md) · [Frozen source hypothesis](protocol.md)

A star can ring for a long time in a pattern that a particular push hardly excites. We specify the push and give each oscillation the weight with which that same pattern reads it back. The candidate then sends each contribution back after one oscillation. The stellar data determine the weights before the clock calculation. The shape of the push, the one-period return and the rule that divides stress between the two stars are physical hypotheses. The orbital records were known during development. [Stellar calculations](https://arxiv.org/abs/1408.6708) · [Published tidal overlaps](https://arxiv.org/abs/1211.1393) · [Earlier binary law](../../impedance.md)

![Maximum weighted stellar return times fall below the J0348 timing requirement. Two separate changes to the earlier law each pass eight J0651 eclipse arrivals.](results/binary-overlap.png)

The independent J0348 radio follow-up keeps the original stellar calibration and quantifies the information in the measured pulse delay, polarization and projected orbit. [Radio calibration and outstanding Parkes discrepancy](../../../spectra/inclination/README.md)

## Which eclipse failure did we repair?

Four early eclipses set the clock. Eight later arrivals from the published figure score it with their joint covariance. The table keeps the central masses of 0.26 and 0.50 Suns, the two measured radii, zero spin feedback and the original errors fixed. A joint squared residual at or below 15.51 passes. [Hermes et al.](https://arxiv.org/abs/1208.5051) · [Individual signed residuals and controls](results/orbits.json)

| Law at the same calibration | Orbital period change (10⁻¹² s/s) | Joint squared residual |
| --- | ---: | ---: |
| Earlier half-storage law with uniform-star ringing periods | −1.674 | 24.22 |
| Change only the share of stress sent into the stars | −7.690 | 9.96 |
| Change only the stellar oscillations and their weights | −7.395 | 9.75 |
| Apply both changes | −8.122 | **10.45** |
| Prompt GR | −8.189 | **10.54** |

The earlier law also fails over its full one-error stellar range, with a lower bound of 16.43. Either change alone repairs these arrivals. Their timing cannot identify which physical explanation is right. The eleven journal-table targets give 28.50 for the revised law and 28.49 for GR against 19.68. Even a freely chosen constant period derivative gives 28.47 under that error model. Both records share the four early calibrators. [Earlier failure and original uncertainty propagation](../../observations.md) · [Eclipse protocol](../../../../../../j0651/protocol.md)

The longer ZTF clock gives **−8.987 ± 0.103** in the same units. At the central Brown masses and zero spin the revised law gives −7.630 and GR −7.703. At the existing linked optical example, with 0.262 and 0.50450 Suns, primary speed 616.9 km/s and synchronous spin, they give **−8.480 and −8.550**. Every positive return spectrum with the adopted static stellar response lies between −8.550 and −8.477 at that example. The widened acceptance interval is −9.522 to −8.456. These are attainable stellar inputs within one quoted marginal error. Their joint confidence is unknown. [Brown stellar calibration](https://arxiv.org/abs/1604.04269) · [Survey clock and photometric controls](../../README.md)

For that calculation the hot primary uses the shape of an evolved 0.1967-solar-mass helium star at 16,652 K, scaled to the optical radius and mass. The faint secondary uses the index-1.5 fluid profile. Replacing it with seven published carbon/oxygen modes and allowing every other mode any phase makes the verdict sensitive to the secondary inertia at the 616.9 km/s example. At 620.0 km/s the entire range is **−8.526 to −8.470** for secondary inertia coefficients 0.16–0.18. This second example also lies inside the adopted mass and radius ranges. The speed was chosen retrospectively to test compatibility. [Public stellar profiles](https://zenodo.org/records/2634020) · [Carbon/oxygen modes, Table 1](https://arxiv.org/abs/1009.3316)

## Why the same law misses the J0348 radio clock

The corrected radio rate is **−218.24 ± 7 fs/s**. Its widened band begins at −232.81 fs/s. On the central original stellar calibration the revised law gives **−258.72 fs/s** and GR gives **−259.30 fs/s**. Over the entire original two-error mass, mass-ratio and radius box, the revised model misses the band by **at least 6.81 fs/s** and GR by **at least 7.81 fs/s**. A separate joint optical-spectrum example gives **−230.13 and −231.42 fs/s**, both inside. The radio timing therefore distinguishes the assumed stellar calibrations more strongly than these two radiation laws. [Original optical measurements](https://arxiv.org/abs/1304.6875) · [Saffer et al. timing](https://arxiv.org/abs/2412.02850) · [Alternative spectral calibration](../../../spectra/README.md)

To reach the widened band anywhere in the original box, the white dwarf needs a **root-mean-square return time of at least 316.38 s**. A reconstructed 0.1762-solar-mass, 10,000 K model gives 64.81 s at its own radius and **at most 112.92 s** when rescaled across the box. Two separate interiors of a heavier helium star bracketing the observed temperature give upper values of 180.54 and 187.89 s. The limit includes the cumulative weight of every undetected slow oscillation. In terms of the apsidal constant divided by the inertia coefficient, the target requires at least **0.590** and the reconstructed star supplies **0.0751**. [Moment identity, calibration and interval proof](method.md) · [Evolved radial profiles](data/mesa-models.csv)

A separate published calculation gives the strengths of 500 buoyancy modes in a 0.20-solar-mass helium star at 9,900 K. Together they account for **0.2033%** of this particular stress pattern. Including every higher-order buoyancy mode raises the conservative upper bound to **0.2446%** for that model. On the earlier 9,500 K grids, explaining J0348 by replacing some fundamental-mode signal with an arbitrary-phase component required at least 11.58% at 0.1706 Suns and 19.56% at 0.1762 Suns. These are different stellar models. The mass-matched reconstruction above supplies the separate test at J0348. [Burkart et al., Figure 4](https://arxiv.org/pdf/1211.1393#page=9) · [Earlier phase requirement](../results/helium-models.json) · [Reduced published overlaps](data/burkart-he10.csv)

At the most favourable original mass ratio and radius, the fast edge of the radio band corresponds to a companion mass of **0.16309 Suns** for the revised law and **0.16274 Suns** for GR. The original two-error lower mass was 0.166 Suns. At the central velocity ratio and radius, the same edge corresponds to inclinations **41.240° and 41.264°**. An independent inclination would test the stellar mass interpretation. The small separation between the two radiation laws sets a much harder observational target. The current Shapiro amplitude and brightness measurements have insufficient precision to make that distinction. [Threshold calculations](results/orbits.json) · [Independent inclination and parallax budget](../../../spectra/method.md#what-another-observation-would-need-to-resolve)

The older scalar failure at J1738 is also preserved. Its central prediction was −4.59 fs/s against the two published reductions −25.9 ± 3.2 and −27.2 ± 3.13 fs/s. The revised response gives −27.540 fs/s and prompt GR −27.542 fs/s. The earlier directional law already passed this pulsar. [Two timing reductions and optical controls](../../../observations.md) · [Signed residuals](results/orbits.json)

## Replay

~~~sh
python3 -S -m unittest simulator.test_stellar_overlap simulator.test_binary_structure
python3 -S -m simulator check --case j0348-overlap-radiation --json
python3 -S -m simulator check --case j0651-overlap-radiation --json
python3 -S -m simulator check --case j0651-overlap-arrivals --json
~~~

The J0348 command exits 1 for the scored discrepancy. The two J0651 commands exit 0. The independent reductions, two preparations and archived test counts are documented in the study. [Source files and scientific replay](method.md#reproduction) · [Full-suite verification](results/replay.json)
