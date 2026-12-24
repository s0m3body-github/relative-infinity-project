# What three falling clouds measure about a local gravitational field

Subtracting the lower atom-gradiometer phase from the upper, Rosi and colleagues found **0.5533 ± 0.0006 rad**. Both calculations here give **0.547412 rad**, a deficit of **5.888 mrad** or **9.81 reported statistical errors**. They also predict the observed reversal of the vertical gravity gradient. The authors’ apparatus simulation gives **0.5528 rad**, a deficit of 0.50 mrad. The nominal reconstruction remains an open measurement case. [Rosi et al., pp. 2–4](https://arxiv.org/pdf/1501.01500) · [Results figure](../../../foundations/local_dynamics/neighborhood_tests.png)

## What goes into the prediction

Three rubidium-87 clouds rose and fell past 24 tungsten cylinders on two platforms. The adjacent separations were **0.3098 ± 0.0002 m**. The common Raman pulse spacing was 160 ms, and the middle pulse followed the apogees by 5 ms. The team reversed the effective laser momentum and fitted two 720-point series. Their public paper supplies the reduced phase, the adjacent gradients, and a drawing of the field and trajectories. The plotted axial field is an apparatus calculation. It supplies geometric calibration information independently of the measured atom phase. The earlier two-cloud campaign used different platform positions, apogees, and a close-minus-far observable. [Experimental protocol](https://doi.org/10.1103/PhysRevLett.114.013001) · [Earlier experiment and apparatus metrology](../README.md)

We recovered the center of the printed field curve every 2 mm. The three upper red endpoints give a common lower apogee of **0.152375 m** after imposing the measured spacing. In the source calculation the independent torsion-balance value of G, cylinder densities and sizes, coaxial annular supports, and nominal residual hardware come from the earlier apparatus study. We infer two missing source-layer heights, a constant background, and a linear vertical gradient from **75 graphic coordinates outside all three red regions**, leaving a 4 mm guard at each edge. The fit gives **0.50157 and 0.69441 m** for the layer centers. These are heights inferred from the authors’ calculated field. A survey of the 2015 layer centers would give an independent check. [Digitized field](data/field.csv) · [Cloud markers](data/cloud_marks.csv) · [Source and fit](source.py)

The field RMS discrepancy is **0.64 nm/s²** at those 75 coordinates and **1.54 nm/s²** at the 188 withheld coordinates inside the cloud regions. Graphic points on one curve share the drawing and its calibration. They carry no independent statistical weights. Height increases upward and the printed background gravity decreases with height. We therefore project the calculated upward force onto the downward acceleration readout. A source below a cloud contributes positive downward acceleration. The effective optical wave number uses the rubidium wavelength in the shared apparatus model. [Figure extraction](extract.py) · [Apparatus inputs](../apparatus.py)

## Which part of the local state matters

For one rising and falling cloud the Hajduch calculation integrates the weak source potential along the two recoil-separated arms, using the existing rest-energy coupling for the source and the probe. The Newtonian calculation integrates the vertical acceleration across the same arms and weights it by the triangular laser response. Both average the two momentum directions with the experimental sign convention. Their common weak-field limit follows by integrating the force across an arm separation. Each cloud uses the same three local pulse events. [Local matter action](../../quantum_exchange/bridge.py) · [Independent force and potential calculations](source.py)

Write the single-cloud response as φ(z) at ballistic apogee z. Equal baselines d select **φ(z+2d) − 2φ(z+d) + φ(z)**. A constant acceleration and a constant vertical acceleration gradient cancel exactly. A term proportional to z² survives, even if the field and its first derivative at the middle point coincide with those of a comparison field. For a downward acceleration increment A(z−zₘ)², the difference is 2AkT²d² under the stated pulse approximation. The spatial information can be carried by neighboring scalar potentials. This experiment constrains their variation along one direction. An evolving source and the full tidal tensor require other observations. [Executable counterexample](../../../simulator/test_neighborhood_measurements.py)

| Observable | Rosi et al. | Reconstructed sources | Directly traced field |
|---|---:|---:|---:|
| Lower gradient, 10⁻⁶ s⁻² | −4.112 ± 0.008 | −4.079 | −4.088 |
| Upper gradient, 10⁻⁶ s⁻² | +0.223 ± 0.003 | +0.207 | +0.210 |
| Upper minus lower phase, rad | +0.5533 ± 0.0006 | +0.547412 | +0.549053 |

These are related reductions of the same campaign. The suite scores the last row once. The traced-field column uses the entire printed profile as input. Integrating its piecewise-linear acceleration or its piecewise-quadratic potential gives the same phase to numerical precision. The time integral splits at every field-knot crossing, after which its integrand is at most quartic on each interval. [Reported measurements](data/reported.csv) · [Field integration](gravity.py)

## Where the nominal reconstruction falls short

Moving all three nominal apogees down 2.5 mm raises the source prediction to **0.551651 rad**. Moving them up 2.5 mm lowers it to **0.542727 rad**. Changing the spacing by its quoted 0.2 mm moves the answer by about 0.11 mrad. The red cloud limits are drawn regions. The mark width, actual selected velocities, transverse cloud distributions, finite 24 µs middle pulse, nearby masses and momentum-reversal alignment all matter at the reported precision. The paper leaves the complete systematic error budget open.

A separate check uses only the measured lower gradient to set the common apogee on the branch within 10 mm of the figure height. It gives **0.149502 m** and predicts **+0.21144** for the upper gradient, against **+0.223 ± 0.003**, in units of 10⁻⁶ s⁻². Shifting that lower input by one quoted error gives upper forecasts of +0.21206 and +0.21063. The middle cloud is shared, so the two printed errors do not establish an independent significance for this comparison. A better absolute clock or an arbitrary linear background added to all heights cannot repair the double difference. [Sensitivity calculations and signed reports](records.py)

The primary potential calculation uses 48 four-point Gauss panels per integration variable. At fixed reconstructed heights the inherited analytic domains still apply. The radial separation exceeds 0.047 m and the speed on either pulse interval stays below 1.7 m/s. The absolute cloud coefficient sum is four, and two layers give the same total weight eight as in the earlier bound. The rational truncation bound is **below 16.6 µrad**, within the 20 µrad numerical allowance. The bound scales as the inverse eighth power of the panel count and concerns quadrature in exact arithmetic. The independent six-panel force calculation serves as a floating-point check. The calibration and apparatus errors have separate origins. [Quadrature proof and bounds](../README.md#numerical-accuracy)

## Reproduction

Run from the project root. The stored reductions need Python’s standard library. The extraction uses Poppler and verifies the source PDF by SHA-256. The measurement command returns exit status 1 for the recorded gap. [Source PDF](https://arxiv.org/pdf/1501.01500)

```sh
python3 -S -m gravity.tungsten_phase.curvature.extract build/published-local-evidence/rosi-2015.pdf build/rosi-curvature
python3 -S -m unittest simulator.test_neighborhood_measurements.ThreeCloudTests
python3 -S -m simulator check --case three-cloud-gravity-phase --json
```

## Which 2015 metrology would resolve the discrepancy?

The published spacing, pulse times and nominal launch temperature constrain the relative trajectories. Rosi et al. also report submillimetre vertical overlap when reversing the Raman momentum and an optical readout of the source platforms. The overlap compares the two recoil configurations. Determining the absolute height of the selected atoms relative to the source cylinders requires a common survey coordinate. I found the paper and its three figure files in the original article deposit, with no numerical survey or per-cloud selected position and velocity distribution. A DataCite search on the article DOI and title returned only its arXiv text deposit. A Zenodo search on the article DOI returned no linked record. The later D’Amico campaign measured separate baselines of 308.6 ± 0.4 mm and 307.2 ± 0.3 mm using a changed central pulse and two mass configurations. Those measurements belong to the 2017 experiment. [2015 article and source deposit](https://arxiv.org/abs/1501.01500) · [Florence institutional record](https://flore.unifi.it/handle/2158/949435) · [D’Amico et al.](https://doi.org/10.1103/PhysRevLett.119.253201) · [Rosi’s report of the later baselines](https://agenda.infn.it/event/14361/contributions/24305/attachments/17290/19633/QWF-Rosi.pdf)

With the source heights fixed at the outside-region calibration, vary position and velocity **at the first Raman pulse**, including the fitted background gradient. The entries below give the change in the measured upper-minus-lower phase per unit upward displacement or velocity. The middle column already includes the factor −2 for that cloud. A translation of 0.336 mm, or a common velocity change of 2.21 mm/s at fixed initial position, moves the nominal phase by one quoted statistical error. The quantities are local sensitivities. The calculation does not measure either offset. [Phase-space calculation](metrology.py)

| First-pulse perturbation | Lower cloud | Middle cloud | Upper cloud | All three together |
|---|---:|---:|---:|---:|
| Position, rad/m | −1.5864 | +0.1494 | −0.3482 | −1.7853 |
| Velocity, rad/(m/s) | −0.2535 | +0.0344 | −0.0529 | −0.2720 |

The response follows from shifting a ballistic trajectory by δz + δv t throughout both arms. With the other inputs fixed, a common shift of −3.55 mm would bring the nominal calculation to the published phase. This value uses the scored phase and supplies no independent calibration. The records that would test it are the three selected centers and velocity distributions at a dated pulse, in the coordinate system of the 2015 optical platform readouts, for each recoil direction. Reproduce the calculation with `python3 -S -m gravity.tungsten_phase.curvature.metrology`.
