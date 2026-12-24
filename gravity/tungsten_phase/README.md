# Moving a source mass changes an atom-interferometer phase

Rosi and colleagues moved 24 tungsten-alloy cylinders beside two falling rubidium-87 clouds. The measured change in their differential phase was **0.547870 ± 0.000063 rad**. From the published nominal geometry we obtain **0.546630 rad**, 0.2264% low. Two independent calculations give this result with the same inputs. Using the collaboration’s detailed apparatus simulation instead gives **0.548000 rad** at the same externally measured value of G. That is 1.58 combined standard uncertainties above the measurement. Neither calculation uses the measured atom phase or the experiment’s fitted G to set its strength. [Experimental paper](https://doi.org/10.1038/nature13433) · [Collaboration’s analysis, §§3–4](https://pmc.ncbi.nlm.nih.gov/articles/PMC4173270/) · [Updated paper, page 3](../quantum_exchange/Hajduch_Exchange_and_Gravity.pdf) · [Numerical comparisons](results/comparison.csv)

For an extended source on the specified weak kernel, the finite transfer law changes the nominal phase by less than 4.0 × 10⁻²² rad through saturation. The remaining discrepancy concerns the apparatus or other physics. [Derivation and scope](../../foundations/local_dynamics/contact_clock/derivation.md#matter-in-the-laboratory)

A new calculation includes the falling clouds’ different vertical and horizontal widths in this same phase comparison. The shift is +308.2 µrad and the remaining residual is −932.2 µrad. The independent force integral gives the same change. The collaboration’s apparatus transfer has a separate uncertainty budget. [Cloud inputs, sensitivities and signed results](clouds.md)

## What the instrument recorded

The subsequent three-cloud experiment kept the source masses fixed and measured the difference between adjacent gravity gradients. Its independent reconstruction holds out the cloud regions when estimating the source heights. [Three-cloud phase and height sensitivity](curvature/README.md)

The Florence team fitted ellipses to the two simultaneously detected atomic populations. They alternated the nearby masses between close (C) and far (F) configurations and reversed the Raman momentum transfer. Their reported average comes from 107 determinations in July 2013. They multiplied the fit errors by 1.17 to account for excess scatter. We use their pooled angle and statistical uncertainty directly. The calculation does not refit individual atom detections. For upward-positive acceleration take lower cloud minus upper, C minus F, then average the two momentum directions after changing the sign for the reversed direction. The table uses this positive modulation convention. [Protocol and measurement, Fig. 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4173270/)

| Input | Value and provenance |
| --- | --- |
| Source strength | G = (6.67349 ± 0.00018) × 10⁻¹¹ m³ kg⁻¹ s⁻² from the 2010 HUST torsion balance. This value predates the atom measurement and is common to all three comparisons. [Tu et al.](https://doi.org/10.1103/PhysRevD.82.022001) |
| Tungsten | Two layers, each with six cylinders at radius d and six at √3 d from the beam. Diameter d = 99.895 mm, height 150.107 mm, bulk density 18,263 kg/m³. These imply 515.66 kg in all. Use uniform density for the nominal run. [Machining and metrology, §4a](https://pmc.ncbi.nlm.nih.gov/articles/PMC4173270/) |
| Heights | Relative to the lower ballistic apex, the two cylinder centers are at (+40,+261) mm in C and (−74,+377) mm in F. Cloud apex separation is 328 mm. [Rosi et al., apparatus](https://arxiv.org/pdf/1412.7954) |
| Supports | Use all seven annuli per platform from Lamporesi Table III with their signed center heights. Scale the nominal ring masses by a common factor to the independent 34.476 kg weighing per platform. Assume the cylinder bases rest at the platform top. [Annulus data](platform.csv) · [Original Table III](https://flore.unifi.it/retrieve/handle/2158/316414/6851/2007%20source%20masses.pdf) · [Weighing](https://pmc.ncbi.nlm.nih.gov/articles/PMC4173270/) |
| Other moving parts | About 7 kg in total, roughly 0.30 m from the axis. Model half the mass at each platform’s upper-surface height. That height is a proxy for the mass-weighted hardware centers. On the beam axis their azimuth does not affect the potential. The sensitivity table varies this assumption. [Moving hardware description](https://pmc.ncbi.nlm.nih.gov/articles/PMC4173270/) |
| Atoms and pulses | T = 0.160 s, middle pulse about 6 ms before apex. Use g = 9.80492 m/s² for the local ballistic path, k = 4π/(780.24121 nm) and rubidium mass 1.44316060 × 10⁻²⁵ kg. The optical wavelength is a D₂-line approximation to the effective Raman momentum. The primary comparison takes short pulses and on-axis central atoms for both recoil signs. [Pulse sequence](https://arxiv.org/pdf/1412.7954) · [Florence gravimetry](https://doi.org/10.1140/epjp/i2012-12027-9) · [Rubidium data](https://steck.us/alkalidata/rubidium87numbers.pdf) |

## One potential, two calculations

For a fixed configuration, each volume element supplies positive U = G dm/r. The previous local action gives a perturbation +mₚU to the Lagrangian because Φ = −U. The source coefficient of each body and the passive atomic coefficient mₚ come from the same proper-energy term. Stationary laboratory masses with ordinary composition are the inputs here. At first order the source phase is the action difference on the unperturbed α and β arms. The source-independent laser and Earth terms cancel in the double difference. The perturbative paths already include the momentum kicks. [First connection](../quantum_exchange/README.md) · [Interferometer phase derivation, Eq. 2.2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4173270/)

    z₀(t) = z_apex − g (t − T − 0.006 s)²/2
    zα(t) = z₀(t) + ε vᵣ min(t,T)        zβ(t) = z₀(t) + ε vᵣ max(t−T,0)
    φε = (mₚ/ℏ) ∫ [U(zα) − U(zβ)] dt      vᵣ = ℏk/mᵢ,   ε = ±1

The three laser pulses supply the local events at 0, T and 2T. The finite calculation integrates each cylinder vertically, then sums its cross section in radial strips about the atom axis. Each annular support is integrated analytically. The standard calculation instead integrates vertical acceleration using polar coordinates around each cylinder, then averages the force across the instantaneous arm separation. Its integrand has the triangular weight k min(t,2T−t). The fundamental theorem of calculus relates the two formulas for this shared weak-field law. There is no new tungsten coupling or phase multiplier. Exchanging the source positions reverses the signed output. Coincident clouds or identical source positions cancel the modulation. Translating all heights together preserves it. [Potential calculation](action.py) · [Force calculation](newtonian.py) · [Regression checks](../../simulator/test_tungsten.py)

| Contribution | Nominal phase (rad) |
| --- | ---: |
| 24 homogeneous cylinders | +0.529928436 |
| Two annular support assemblies | +0.015959425 |
| Additional moving hardware | +0.000741735 |
| Total | **+0.546629595** |

The shortfall is 1.2404 mrad, about 19.7 times the *statistical* error of the reported angle. This diagnoses precision lost in the nominal reconstruction. Its apparatus uncertainty is unquantified. The standard force calculation gives 0.546629601 rad at its default resolution and converges to the same idealized value. Both predictions remain red at the two-statistical-error criterion. [Measured and calculated phases](results/comparison.csv) · [Independent force refinement](results/force_check.csv)

## Which details can explain a change at this scale?

A mean-radius sensitivity check moves the inner cylinder circle outward by 0.1 mm and scales the outer one by the same fraction. This changes the phase by −1.018 mrad. Moving the assumed hardware centers up by 50 mm gives +0.153 mrad. These are derivatives probed by finite changes, not measured displacements or fitted corrections. A separate physical cross-check redistributes −8.8 g to the center of each cylinder, adding the same mass to its uniform component. The resulting −51.2 µrad agrees with the authors’ density-model estimate of −50 ± 10 µrad. This checks one apparatus contribution using its published model. It does not determine the cause of the full residual. [Sensitivity table](results/sensitivity.csv) · [Density and cloud analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC4173270/)

The experiment measured individual cylinder positions, launch conditions, cloud sizes and the sensitivity of its detection optics. The main paper reports rounded stage positions and the detailed paper gives ranges for some cloud widths. Our reconstruction uses those public summary inputs, a central trajectory, nominal circle radii and an assumed hardware height. The exact as-installed coordinates, run- and recoil-specific cloud distributions, and detection weights used by the collaboration were not recovered here. The reported 2.8% and 0.2% phase shares for supports and auxiliary hardware are *outputs* of the collaboration’s model and do not set our component amplitudes. [Experimental methods and uncertainty budget](https://pmc.ncbi.nlm.nih.gov/articles/PMC4173270/)

**Benchmark using the published apparatus simulation.** Prevedelli et al. independently report 0.548105 rad from their simulation at the contemporary G₀ = 6.67384 × 10⁻¹¹. Their signed corrections include −50 µrad for density, −33 µrad for displaced air and +7 µrad for the ellipse fit. Scale only the gravity-dependent terms to the independent HUST value. The result is (0.548105 − 0.000050 − 0.000033) G/G₀ + 0.000007 = **0.54800026 rad**. Using the paper’s 51 µrad apparatus uncertainty, the reported 63 µrad statistical uncertainty and 14.8 µrad from external G in quadrature gives 82.4 µrad combined, assuming independence. The residual is +130.3 µrad. This calculation uses the collaboration’s field, trajectories and readout model. It is a second analysis of the same observed angle. [Published simulation and signed corrections, §4g and Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4173270/)

## Numerical accuracy

The refined positive-potential quadrature gives 0.5466295950 rad. For this fixed, nominal on-axis geometry, its analytic quadrature truncation is below **0.065 µrad** at 96 panels in each integration variable. Floating-point evaluation is checked by refinement and the independent force calculation. The analytic bound concerns exact-arithmetic quadrature and excludes roundoff and apparatus approximations. [Quadrature table](results/quadrature.csv) · [Rational bound](analyse.py)

For a panel of width h, a four-point Gauss rule integrates through degree seven. If the integrand is analytic and bounded by M in disks of radius b about the real interval, Cauchy's derivative bound and the Gauss remainder give an integrated absolute error at most L M (h/b)⁸ / 44100 on an interval of total length L. The factor is (4!)⁴/[9(8!)²]. We apply this bound successively in time and over the disk strips. Positive quadrature weights sum to their integration interval.

- **Time.** Treat each side of the middle pulse separately. In a complex time disk of radius 1/80 s, the imaginary vertical displacement is below 1.7/80 + 9.81/(2·80²) m. This is less than half the 0.047 m minimum transverse distance to any mass. The analytic continuation of the inverse-distance kernel is then bounded by 2/0.047 m⁻¹. Total moving mass is below 600 kg. Summing absolute weights for two arms, two clouds, two settings and the recoil average gives a factor 8 over 0.320 s. This gives 0.0137 µrad for the time integral.
- **Disk strips.** Write s = D + R sin u with u in [−π/2, π/2], D the horizontal distance to a cylinder center, and R its radius. The strip area is 4 asin[R cos u/(2√(Ds))] sR cos u du. In a complex disk of radius 1/4 in u, Re(s) exceeds 0.047 m, |s| is below 0.24 m, and |cos u| is below 1.04. The arcsine argument has magnitude below 0.39, so the magnitude of its principal arcsine is below 0.5. At real time the height-integrated inverse distance has magnitude at most 0.151/0.047. Applying the same remainder to all 24 cylinder contributions gives 0.0512 µrad. The support and hardware potentials have no disk quadrature. These constants apply only to the nominal geometry.

## What this adds to the theory

The previous neutron calculation supplied the external field from a gravimeter. Here a change in the material source generates a field change which, with the same local coupling, predicts a change in an atomic interference phase. The leading relation is shared with standard physics. This experiment constrains the product of the ordinary source and probe responses relative to the independent gravitational calibration. It cannot pick out a separate gravitational coefficient for the interaction energy inside a coherent doublet. The present calculation also takes the quasistatic Newtonian field equation as an input. [Conditional dressed-state prediction](../quantum_exchange/README.md#what-a-cavity-swap-would-weigh)

Run from the project root. The simulator and the research tables need only Python 3.

```sh
python3 -m simulator check --case tungsten-source-phase --json
python3 -m gravity.tungsten_phase.analyse build/tungsten/reproduced
python3 -m unittest simulator.test_tungsten
```

The first command exits with status 1 for the nominal apparatus gap. The analysis writes the measured comparison, source decomposition, refinement and sensitivity tables. Use Matplotlib to rebuild the paper figure with `python3 -m gravity.tungsten_phase.figure`. Build the updated paper with `typst compile --root . gravity/quantum_exchange/paper.typ gravity/quantum_exchange/Hajduch_Exchange_and_Gravity.pdf`.

The central-pulse replay preserves every laboratory read when excluding the measured 24 µs mirror from the perturbative integral. The nominal zero-width solution and the original full-phase calculation remain independent controls. [Delayed-read comparison with direct quadrature](../../foundations/five_dimensional_model/clock_and_fall/ring/timing/README.md#independent-optical-measurement-and-florence-pulse-timing)
