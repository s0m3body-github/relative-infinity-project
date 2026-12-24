# Can an error in the velocity scale hide from the eclipse fit?

Keep the four early eclipse origins, finite shutters, both apertures, noise weights from the 40 original [training jobs](../../../photometry/orbits.json), 690 and 691 frames, the four orbit splits and both brightness prescriptions. The [noise table](noise.jsonl) is an extraction of each verified packet's ID, parameters and per-block levels. The original flux loss must reproduce before any intervention. Leave the nonlinear geometry, eclipse time shifts and fitted light fractions fixed. In this photometric implementation the mass ratio enters as $K_1/K_2$. The differential time shift and fundamental harmonics are fitted separately. This statement concerns this reduction, which does not enforce a physically predicted differential light delay or a predicted beaming amplitude.

Multiply both speeds by $s>0$. The brightness design is unchanged. At fixed period, inclination and fractional radii, lengths scale as $s$, masses as $s^3$, and dimensionless frequencies and feedback stay fixed. With the same rescaled stellar interiors, spin ratios and storage rule, the period derivative scales as $s^5$. Check by reconstructing the geometry and independently summing the delayed return. Vary only the primary or only the secondary speed as controls. The 65/64 step is an intervention, not an observational estimate. Doubling both velocities is a pure software test.

For the 80 fits with a held sample, score those exact exposures and weights. Check the original loss, both common scalings and both one-speed interventions. Refit linear nuisance terms only on training exposures for each intervention. Keep signed differences from the original loss. Give the primary velocity its separate Gaussian penalty under 616.9 ± 5.0 km/s. The doubled pair lies outside physical cuts. Report it only as a control.

For each of 100 free-speed geometries, compare the two-error mass and radius constraints, inclination, primary velocity and secondary speed range [220,500] with the survey and preliminary two-error eclipse clock. Hold both spin ratios at 95%. Keep Brown and the two updated calibrations separate. Check the effect of omitting the secondary radius alone, and of allowing just the two speed cuts. Use an exact interval intersection in $u=s^{15}$. Each requirement $L\le X s^p\le H$ for positive $X$ and $p=1,3,5$ becomes

$$
(L/X)^{15/p}\le u\le(H/X)^{15/p}.
$$

Archived binary geometry and velocity values are fixed inputs. For the timing interval use both directed endpoints of the archived rate to distinguish exclusion, contact and a positive-width guaranteed overlap. The pressure and temperature calibrations, earlier heat constraints and dynamical mechanism would require additional checks before treating an overlap as a physical fit. This test can exclude a pure change of scale at a fixed ratio. It never excludes changes to the measured shape or ratio. Keep all earlier measurements unchanged.
