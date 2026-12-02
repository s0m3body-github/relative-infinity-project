# Relative Infinity Project

*Finite models of physical change, tested against measurements.*

**[All 122 measurement cases](simulator/measurement-results.md)** · **[Run the simulator examples](simulator/core.md)** · [Space, change and the speed limit](repo/publication/basics.md) · [How we test](repo/publication/how-we-test.md)

Hajduch starts with events in space and treats time as a way to measure one physical change by counting another. It asks how far a finite local law, with the same speed limit for matter and light, can predict what we observe. The project compares those predictions with published measurements and the established rules for each apparatus. [Plain-language introduction](foundations/five_dimensional_model/Hajduch_in_Plain_Words.pdf)

## What the simulator has tested

The 2 December 2026 replay covered **122 cases**. Both predictions passed in **71**, both had a gap in **43**, only the reference passed in **6**, and only Hajduch passed in **2**. Some cases reuse the same measurements to check a different assumption or readout. The verdict applies to the case's stated criterion. [Full table with reference models and measurement sources](simulator/measurement-results.md)

| Measured record | Observation | Hajduch | Standard reference | Case verdict |
| --- | ---: | ---: | --- | --- |
| Optical clock lifted 33 cm, fractional shift in 10⁻¹⁷ | +4.1 ± 1.6 | +3.5983 | +3.5983, general relativity | Both pass |
| Gravity Probe B joint north–south gyroscope drift, milliarcseconds per year | −6601.8 ± 18.3 | −6608.01 | −6606.1, mission GR prediction | Both pass |
| Cavity swap time at photon occupation 2, ns | 17.8092 | 17.0079 | 17.0079, circuit QED | Both pass the timing test across all 14 higher occupations |
| 2021 neutron Ramsey transition, Hz | 972.81 ± 0.12 | 972.328 | 972.340, quantum mechanics in a Newtonian field | Both have a gap |
| Hydrogen elastic-to-excitation ratio at 100 eV and 60° | 14.8 ± 0.8 | 17.4576 | 15.0, published coupled-channel calculation | Only the reference passes the six-ratio case |

Coverage includes relativistic clock shifts, light bending and orbits, weak gravity and material free fall, atomic spectra and collisions, and coherent exchanges and readouts in quantum systems. The case table gives the errors against data and the direct difference between predictions. In 48 cases the reported predictions coincide point by point. The agreement applies to the specified regimes and physical inputs. [Coverage by reference](simulator/core.md#standard-predictions-on-the-same-inputs) · [Results and criteria as CSV](simulator/measurement-results.csv)

## Test-driven research

We start with a physical record or a mathematical counterexample. We specify the observable, preparation, independent calibration and scoring criterion. The simulator runs the candidate rule and the standard reference against the same observations. A miss remains in the suite so the next revision can be checked against it and against earlier results.

The executable rule gives a derivation a precise starting point. Its state, inputs, update and readout can be written as equations, then checked for properties such as conservation and agreement with known limits. The experiments constrain where the rule works. Extending it to new conditions requires a derivation and further tests. The project still seeks one local law for how matter moves and how it produces gravity. [Test method and assumptions](repo/publication/how-we-test.md)

The runnable examples show one finite exchange, one optical-clock match and one open cavity result. They use the same updates and scoring code as the research replay. [Simulator core and examples](simulator/core.md)

Original release material is under the [Apache License 2.0](https://www.apache.org/licenses/LICENSE-2.0). Cite the Relative Infinity Project study and release you use, along with the original measurement source credited in the case table.
