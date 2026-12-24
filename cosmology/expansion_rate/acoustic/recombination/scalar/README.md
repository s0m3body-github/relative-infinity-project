# Where could an electron’s extra rest energy go?

If electrons were about 5% heavier when the early universe became transparent, where did their extra energy go? We tested a field that can absorb work from every electron. Its energy balances, and a single coupling fixes both the mass history and a force on ordinary matter. **The galaxy-calibrated field returns the energy too slowly and pulls titanium and platinum apart much too strongly.** Methanol spectra and satellite free fall give independent ways to see the failure. The high initial mass is conditional on the high local expansion rate and the acoustic model. [Earlier microwave and distance comparisons](../README.md) · [ALMA observations](https://doi.org/10.1051/0004-6361/202140531) · [MICROSCOPE final result](https://arxiv.org/abs/2209.15487)

![The electron excess falls gradually from five percent. At the methanol absorber the predicted velocity slope lies far above the measured one. The right axis is linear around zero and logarithmic at larger amplitudes.](history.png)

## What the two instruments say

| Record | Prediction from the galaxy-calibrated reservoir | Measurement | Fixed-mass reference |
| --- | ---: | ---: | ---: |
| Methanol line-velocity slope at redshift 0.88582, in units of 10⁻⁷ | +30,323 ± 6,483 | −1.8 ± 1.2 | 0 |
| Fractional acceleration of the Ti alloy minus the Pt alloy toward Earth | +(9.90 ± 2.36) × 10⁻⁷ | (−1.5 ± 2.3 statistical ± 1.5 systematic) × 10⁻¹⁵ | 0 |

The ALMA measurement compares methanol lines whose frequencies respond differently to the proton-to-electron mass ratio. Reconstructing the published regression from 22 line velocities gives **−1.85 ± 1.20** in the table’s units. Omitting observation date and excitation energy gives +2.99 ± 3.15 and raises the reduced χ² from 3.46 to 27.05. Treating the laboratory frequency of a repeated line as a shared calibration gives −1.50 ± 1.27. The score uses the published signed velocity slope. The model's physical proton-to-electron mass ratio in the absorber is **0.303% ± 0.065% lower** than today's. The conversion from molecular frequency to apparent redshift fixes the two signs. [Transcribed line measurements](methanol.csv) · [Fit and signed residuals](records.py) · [Original Tables 1–3 and A.1](https://arxiv.org/pdf/2105.08015)

All five observing groups in ALMA project **2018.1.00051.S** are public. They cover two visits in band 4 and one each in bands 5, 6 and 7. The test suite uses the paper’s fitted line velocities. The archive identifiers also make the original interferometer observations available for an independent reduction. [ALMA archive query](https://almascience.eso.org/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY=SELECT+DISTINCT+proposal_id%2Cmember_ous_uid%2Cband_list%2Cdata_rights+FROM+ivoa.ObsCore+WHERE+proposal_id%3D%272018.1.00051.S%27) · [Five public dataset identifiers](alma-archive.csv)

The satellite reading also lets us run the calculation in reverse. Give the field its largest coupling at the upper end of the published two-sided 95% measurement interval. At recombination the resulting electron mass excess is only **1.85 × 10⁻¹⁰**. The calculated sound ruler is then 142.304738 Mpc, the ordinary-electron result to the six decimals printed by the solver. The galaxy target from the high local rate is 138.15 Mpc. Allowing all the external controls to move with their covariance to match the ruler at fixed mass costs χ² = 19.56, at H₀ = 70.61 km/s/Mpc. With the red-giant distance calibration the cost is just 0.42. That distance scale allows an ordinary electron throughout. [Controls, displacements and fitted histories](forecast.json) · [Alloy and flight records](../../../../../gravity/material_universality/README.md) · [Distance calibrations](../../../README.md)

## When the energy leaves

We start with a quiet field in a finite plasma at 10 million kelvin. The electron count in each expanding material cell is conserved. Motion of the field changes electron rest energy, and lost electron energy increases field motion. As the cell expands, that motion does pressure work. We calibrated the constant coupling on the galaxy ruler by running the changing masses through recombination. The absorber and the satellite supplied no model parameters. The energy exchange has a precedent in the dynamical-electron model of Barrow and Magueijo. [Local equations and finite contact](derivation.md) · [Original scalar model](https://doi.org/10.1103/PhysRevD.72.043521)

The fit gives a mass excess of **5.00% ± 1.14% at recombination**. Half its subsequent decrease occurs by **redshift 34.40 ± 0.85**. From recombination to today electrons lose 22.410 keV per nucleon. The field does 22.469 keV per nucleon of pressure work and its stored kinetic energy falls by 0.060 keV per nucleon. Some field motion was already present at recombination. This branch assigns no heat to the microwave photons. Its clock and acceleration forecasts fail independently of the earlier microwave heat test. [Energy accounting and numerical checks](derivation.md) · [Earlier FIRAS test](../energy.md)

## What a simpler law has to accomplish

A finite argument rules out choosing a lower-energy state using only electron density and an energy of the form \(V(s)+n m(s)c^2\). Increasing the density can only favor a state with an equal or lighter electron. A second supply can reverse that ordering. For example, two states with positive energies \(s^3+s^4\) and \(2+2s^3\), where \(s\) is the inverse cell length in fixed units, choose the lighter electron at \(s=1\) and the heavier electron at \(s=2\). The extra \(s^4\) term carries independent physical content and would need an identified source. [Exact finite proof and scope](derivation.md#what-one-density-can-select)

**A target for the next law follows directly from the spectra.** If the proton is fixed and local environments sample the same electron-mass history, at most **16 parts per million of the original high-rate excess** could still be present at redshift 0.886, under the stated joint Gaussian allowance. This field leaves **6.07%**. The next candidate needs an independently constrained way to end the change early and a measurable destination for its energy. One published example uses an oscillating field with an electron coupling that falls toward zero. Its oscillation period and contribution to late matter provide two controls to bring to that test. The WMAP-calibrated conventional model also passed the earlier polarization test. [Timing bound](derivation.md#how-much-could-still-be-present) · [Quadratically coupled scalar cosmologies](https://arxiv.org/abs/2405.10358) · [Microwave controls](../README.md)

Two follow-ups now test that target. The measured thermal work is too small. A quadratic field with a specified period passes the high-redshift hydrogen test on one branch and gives a strongly phase-dependent laboratory drift. [Independent calibrations and tests](../supplies/README.md)

Run the portable checks from the project root. The measurement command returns exit status 1 for the rejected reservoir.

~~~sh
python3 -S -m unittest simulator.test_electron_reservoir
python3 -S -m simulator check --case methanol-electron-history --json
python3 -S -m cosmology.expansion_rate.acoustic.recombination.scalar.contact
~~~
