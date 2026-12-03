# Relative Infinity Project

*Finite models of physical change, tested against measurements.*

The simulator compares Hajduch with general relativity, circuit QED and other standard references on **134 cases drawn from dozens of published studies and data releases**. Both predictions meet the measurement criterion in **78 cases**. The common predictions include the shift of a raised optical clock and the timing of a cavity swap. [Complete measurement table](simulator/measurement-results.md)

**[All 134 measurement cases](simulator/measurement-results.md)** · **[Run the simulator examples](simulator/core.md)** · [Space, change and the speed limit](repo/publication/basics.md) · [How we test](repo/publication/how-we-test.md)

## Research update · 3 December 2026

**Graphene’s visible emission depends on pulse history.** Lui and colleagues measured **18.44%** more emitted energy near 100 fs separation than near 275 fs. At the characterized pulse width, the instantaneous power law gives **0.11%**, with a **1.63%** upper bound over exponents 2 to 3. The authors’ fitted electron–phonon curve gives **20.10%**. The trace has no published pointwise errors. [Measured and calculated curves](foundations/local_dynamics/contact_clock/recoil/driven/absorbing_drive/photothermal/README.md#can-an-instantaneous-rule-predict-the-second-pulse)

Gu and Zhong report that **89.6% ± 4.44 percentage points** of absorbed optical power appeared as heat in a steady test of graphene-coated paper. Using the absorptance read from their optical curves and a heater calibration based on the stated geometry gives **95.33%** from the plotted temperature rise. Keeping the offset from that same heater fit gives **89.44%**. The clock experiment still needs an independent energy measurement of the complete suspended sheet and frame. [Heater and optical calibrations](foundations/local_dynamics/contact_clock/recoil/driven/absorbing_drive/photothermal/README.md#can-a-heater-predict-the-temperature-of-the-illuminated-coating) · [Heat measurement protocol](foundations/local_dynamics/contact_clock/recoil/driven/absorbing_drive/heat.md)

Two graphene sheets give the driven clock a material response calibrated from optical measurements. A later-peaking pulse sends the flash back **$0.173374\,GE/c^5$ earlier than with the drive off**, where $E$ reaches each outer mass. With the same sheets and energy, the flash returns **$0.0275334\,GE/c^5$ later than with the symmetric pulse**. The forecast assumes the sheets retain the absorbed energy and uses the weak field shared with linearized GR. [One-page note](foundations/local_dynamics/contact_clock/recoil/driven/absorbing_drive/Hajduch_Calibrated_Drive.pdf) · [Frozen inputs, control calculation and prediction ranges](foundations/local_dynamics/contact_clock/recoil/driven/absorbing_drive/README.md)

The immediate experimental test is at the sheet. Halfway through illumination, the sheet and frame should hold **13.34%** of the energy the full later pulse deposits there. The symmetric pulse should leave **50%** of its full deposit by the same instant. At its published strength the earlier storage rule would require **18.19 times** the maximum energy available from the passive optical port at that instant. An independent experiment checks the model’s conductance. The clock reading and whole-sheet energy retention await measurement. [Optical energy balance](foundations/local_dynamics/contact_clock/recoil/driven/absorbing_drive/derivation.md#a-passive-drive-rules-out-the-old-rate-law) · [Independent conductance measurement](https://doi.org/10.1103/PhysRevLett.101.196405) [Interrupted-pulse calorimetry protocol](foundations/local_dynamics/contact_clock/recoil/driven/absorbing_drive/heat.md)

A clock sends a flash to a mirror. While the flash is in flight, a drive sends equal light packets toward two masses. With the same empty-clock calibration, the same beams and the same leading impulses, the clock distinguishes two ways energy could move inside the drive. The predicted drive-on minus drive-off readings are **−0.196419** and **−0.197756** in units of $GE/c^5$, where $E$ is the energy launched per side. The first-order predictions remain separated after bounding recoil at $E/(mc^2)=10^{-9}$. Both assume the propagation law of linearized GR. [Two-page research note](foundations/local_dynamics/contact_clock/recoil/driven/Hajduch_Driven_Echo.pdf) · [Clock readings, assumptions and executable calculation](foundations/local_dynamics/contact_clock/recoil/driven/README.md)

**J0651 gives a mixed timing result.** Four early eclipses set the orbital clock. With the radiation strength fixed, eleven held-out journal times fall outside their joint 95% forecast region. Eight observations from the following season, recovered from a published figure, fall inside theirs. Both tests reuse the four early controls. GR and the project’s weak-field model share the point-mass radiation prediction. [Timing data, signed residuals and uncertainties](gravity/compact_binary/j0651/README.md)

A clock on one falling body sends light to a second body and times its return. In a specified weak field, one local law gives both bodies’ recoil and the clock reading. We can bound how much the result changes as we divide space more finely. A separate test with an added mass rules out one proposed nonlinear gravity law. [One clock, two falling bodies — results and runnable calculations](repo/publication/2026-12-03-clock-and-gravity.md)

Fix the rods around the clock in four regular angular sectors and calibrate it when empty. In the signed-angle Regge formulation of discrete GR, a quadratic in the added mass then gives the time-refined reading to within **0.000174** clock units across the tested range. Any straight line misses by at least **0.0015767** somewhere in that range. [A shorter rule for one clock](repo/publication/2026-12-03-clock-and-gravity.md#a-shorter-rule-for-one-clock) · [Formula, assumptions and code](foundations/local_dynamics/free_clock/blocking/README.md)

The Saturn and Cassini cases ask whether an extra pull inferred from Mars helps predict Saturn’s motion. Both models pass the perihelion test. On later Cassini radio ranges their median errors are **60.84 m** with the extra pull and **58.01 m** with zero extra pull. Both miss the project’s **30 m** target. [Saturn, Cassini and the signed measurements](repo/publication/2026-12-03-clock-and-gravity.md#saturn-and-cassini)

## Selected results

The 3 December 2026 replay also records **48 shared gaps**, **6 cases where only the reference passes** and **2 where only Hajduch passes**. Some cases reuse the same measurements to check a different assumption or readout. The verdict applies to the case's stated criterion. [Full table with reference models and measurement sources](simulator/measurement-results.md)

| Measured record | Observation | Hajduch | Standard reference | Case verdict |
| --- | ---: | ---: | --- | --- |
| Graphene optical sheet conductance, μS | 61 ± 6 | 62.13, from suspended-sheet transmission | 60.85, interband sheet conductance | Both pass on the independent samples |
| Three gravitational tugs per turn at Hanford’s fastest wheel setting, pN | 9.15 ± 0.24 | 8.975, two source bytes | 9.06 ± 0.09, published Newtonian multipoles | Both pass on all five three-tug amplitudes |
| Optical clock lifted 33 cm, fractional shift in 10⁻¹⁷ | +4.1 ± 1.6 | +3.5983 | +3.5983, general relativity | Both pass |
| Gravity Probe B joint north–south gyroscope drift, milliarcseconds per year | −6601.8 ± 18.3 | −6608.01 | −6606.1, mission GR prediction | Both pass |
| Cavity swap time at photon occupation 2, ns | 17.8092 | 17.0079 | 17.0079, circuit QED | Both pass the timing test across all 14 higher occupations |
| 2021 neutron Ramsey transition, Hz | 972.81 ± 0.12 | 972.328 | 972.340, quantum mechanics in a Newtonian field | Both have a gap |
| Hydrogen elastic-to-excitation ratio at 100 eV and 60° | 14.8 ± 0.8 | 17.4576 | 15.0, published coupled-channel calculation | Only the reference passes the six-ratio case |

Coverage includes relativistic clock shifts, light bending and orbits, weak gravity and material free fall, atomic spectra and collisions, and coherent exchanges and readouts in quantum systems. The case table gives the errors against data and the direct difference between predictions. In 52 cases the reported predictions coincide point by point. A measurement that matches a shared prediction checks both models together. Distinguishing their mechanisms requires a difference the instrument can resolve given the preparation uncertainties. [Coverage by reference](simulator/core.md#standard-predictions-on-the-same-inputs) · [Results and criteria as CSV](simulator/measurement-results.csv)

## What we want to calculate

Given the state of a region and the influences that reach it, can we predict what a clock or detector there would record, even when we cannot go there to read it? General relativity already calculates local records along specified paths. Hajduch asks whether a finite local law can recover those records and show how much physical information the calculation needs to reach a stated accuracy. [Space, change and the speed limit](repo/publication/basics.md) · [Plain-language introduction](foundations/five_dimensional_model/Hajduch_in_Plain_Words.pdf)

In GR, a clock can send a flash to a mirror and record its return. The elapsed time belongs to that one clock. Its radar distance and a spatial length on a chosen slice are two different procedures. For the mass-loaded clock we assume discrete GR and proper-time matter, then prove how much of the interior geometry the calculation can omit. A common origin for gravity and ticking in Hajduch’s proposed exchanges is still an open question. [Ruler length, radar distance and LIGO’s phase signal](repo/publication/basics.md#space-gives-events-a-place) · [Mathematical assumptions and a change of apparatus](repo/publication/how-we-test.md#what-the-regge-clock-assumes)

## Test-driven research

We start with a physical record or a mathematical counterexample. We specify the observable, preparation, independent calibration and scoring criterion. The simulator runs the candidate rule and the standard reference against the same observations. A miss remains in the suite so the next revision can be checked against it and against earlier results.

The executable rule gives a derivation a precise starting point. Its state, inputs, update and readout can be written as equations, then checked for properties such as conservation and agreement with known limits. The experiments constrain where the rule works. Extending it to new conditions requires a derivation and further tests. The project still seeks one local law for how matter moves and how it produces gravity. [Test method and assumptions](repo/publication/how-we-test.md)

The runnable examples show a finite exchange, an optical-clock match, an open cavity result, the two eclipse forecasts and a graphene conductance measurement. They use the same updates and scoring code as the research replay. [Simulator core and examples](simulator/core.md)

Original release material is under the [Apache License 2.0](https://www.apache.org/licenses/LICENSE-2.0). Cite the Relative Infinity Project study and release you use, along with the original measurement source credited in the case table.
