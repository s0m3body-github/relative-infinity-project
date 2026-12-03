# Does the heat stay in the sheet and frame?

Measure two energies independently. The light entering and leaving the drive tells us how much it deposited. A calorimeter tells us how much the complete sheet and its frame still hold. The clock forecast assumes these energies agree from first illumination until the last event at the sheet that can affect the returning flash. The midpoint measurement can falsify that assumption before a clock is installed. [Frozen pulse shapes](protocol.json) · [Energy and recoil derivation](derivation.md#what-must-stay-inside-the-drive)

## What the two pulses should do

Time starts where the leading light meets each sheet. For the 3 cm example the pulse lasts 25.0173 ps, its midpoint is **12.5087 ps** and the clock requires retention through **65.3230 ps**. The energy scale below is an illustration with **1 pJ transmitted to the corresponding end** in a complete exposure. Both shapes have the same carrier, duration and total transmitted energy. Each row describes one sheet and its frame.

| Exposure | Fraction of full deposited energy at midpoint | Internal energy at midpoint | Full deposited energy |
| --- | ---: | ---: | ---: |
| Symmetric pulse | 1/2 = 50.0000% | 11.7023 fJ | 23.4045 fJ |
| Later-peaking pulse | 1093/8192 = 13.3423% | 3.12270 fJ | 23.4045 fJ |

The fractions follow from integrating the two frozen power profiles. The energies use the nominal graphene conductance and complete retention, to leading order in recoil. On the later pulse, the earlier instantaneous-power rule at its published strength asks for **59.6952 fJ** by midpoint. Even assigning every missing photon to storage, the passive port could supply at most **3.28089 fJ**. The ratio is **18.1948**. An initially energized actuator with a separate supply has a different energy account. [Port bound](derivation.md#a-passive-drive-rules-out-the-old-rate-law) · [Reproduce the targets](heat.py)

## An interrupted exposure measures the midpoint

1. Define the reservoir around the illuminated sheet and its freely moving frame. Count excess energy above the matched dark preparation in electrons, lattice motion and internal strain. Subtract centre-of-mass kinetic energy. Identify heat flow through tethers, electrical leads, re-emission and work across that boundary. A supported chip can first test its own reservoir if the transferred work and heat are measured.
2. Record complete symmetric and later pulses at 633 nm. Measure the incident, transmitted, promptly reflected and sideways-scattered light crossing the assembly boundary, on a common time base referred to the sheet. Light caught by the frame deposits energy inside this boundary. Integrate their signed powers to get the cumulative deposited energy $D(t)$ and the full-pulse dose $D_f$, with the bulk-work correction. Assign delayed emission after absorption to escaping energy and count each outgoing channel once. Use a bare-frame exposure, dark runs and probe-only runs to control direct frame illumination, pickup and probe heating. Measure actual transmission, reflection, power dependence and spectrum on the test assembly.
3. Repeat each exposure with the light cut at its **local midpoint**. Match the complete pulse up to the cut, including its absolute intensity. Leave the second half off. Check the prefix and residual tail at the sample plane with an independent optical reference. Reset between shots, interleave full, interrupted and dark shots, and keep each side's readings. Apply the same procedure with the complete pulse and a later readout covering the retention deadline. Allow for gate jitter when placing that last readout.
4. Calibrate the whole-assembly thermometer in joules with separate electrical heater shots of measured energy $\int VI\,dt$. Vary heating location and duration, verify internal equilibration and measure transfer to the surroundings. Use those controls to bound differences between electrical and optical heating. A late reading can recover an early energy only if the energy added and lost during the delay have independent bounds. A collector integrating everything that ever left the sheet would also count energy that had escaped before the cut. [NIST electrical-substitution calibration and optical heating differences](https://doi.org/10.6028/jres.126.011)

Let $[Y_-,Y_+]$ enclose the calorimetric energy still present at readout. Between the gate and that reading let $I$ bound all energy added, including the optical tail, and $O$ bound all energy lost. Conservation gives

$$Y_- - I \;\le\; U_{\rm gate}\;\le\; Y_+ + O.$$

Compare $U_{\rm gate}$ with $D(t)$ in joules and then divide by the independently measured $D_f$. **Using the final thermometer reading as the denominator would hide steady leakage.** If half of every deposit escaped immediately, both midpoint-to-final thermometer ratios would still be exactly 50% and 13.3423%. Both absolute heat measurements would be low by half.

## Timing, precision and the rest of the clock window

A verified midpoint timing error of ±0.10 ps in the 3 cm example gives **49.01–50.99%** for the symmetric pulse and **12.72–13.99%** for the later pulse, rounded outwards. These bounds evaluate the cumulative profiles at the two gate edges. Pulse distortion, thermal readout and optical calibration have separate errors. An illustrative accuracy target of one percentage point of the full deposited energy is **0.234 fJ per pJ transmitted**. For the optical subtraction alone that corresponds to **0.000229 of the incident energy**. The published transmission accuracy of 0.001 requires a more precise apparatus-specific differential calibration for a one-point absolute retention test. A longer pulse can test slower hardware at its own duration. Transferring its result to a 25 ps pulse requires an independent bound on the time dependence. [Original optical calibration](https://arxiv.org/pdf/0803.3718#page=3)

One full-pulse calorimetric reading can also bound the energy retained **at every earlier instant**. Start in the measured quiet state. If energy can only leave after deposition, the deficit $D(t)-U(t)$ is the accumulated escape. It increases monotonically. If the measured deficit at or after 65.3230 ps is at most 1% of $D_f$, the deficit at every earlier time is at most that same 1%. With the exact design profiles this would put midpoint retention between 49% and 50% for the symmetric pulse and between 12.3423% and 13.3423% for the later one (values rounded). This is a conditional sensitivity example.

For a reservoir that can receive energy back, independently bound the **gross** inward energy, apart from the measured drive, through the last gate by $B$. Include returning heat, work and any heating above the dark preparation. Write $D-U=O(t)-I(t)$ for cumulative outward and inward transfers, each nondecreasing. At every earlier time,

$$-B\;\le\;D(t)-U(t)\;\le\;D_{\rm gate}-U_{\rm gate}+B.$$

The upper bound follows because the outward transfer can only increase, and at most $B$ can enter between the two times. A negative upper bound would contradict the quiet initial state and the stated input budget. With unrestricted return, half the midpoint deposit could leave and re-enter before the last gate. Both terminal meters would agree exactly in that case. The interrupted midpoint exposure resolves that ambiguity if its own post-cut transfers are measured. Bounding heat alone does not determine the gravitational stress or path of anything that escapes.

## Which public measurements can be used

Two published experiments now constrain parts of the energy account. On a graphene coating, independent optics and electrical heating gave a steady heat yield of 89.6% ± 4.44 percentage points. The plotted optical inputs and heater geometry make the inferred yield sensitive to calibration. On a monolayer on mica, changing the separation of two pulses increased visible emission by 18.44% where an instantaneous power law predicts 0.11%. Both results have executable comparisons. [Measured heat, pulse-pair emission and time coverage](photothermal/README.md)

| Published record | What the instrument actually measured |
| --- | --- |
| Suspended monolayer graphene, Hu et al., Fig. 3A | Time-resolved diffraction after a 120 fs, 800 nm pump. The graphene expanded on about 5 ps and contracted with a fitted time of 50 ± 10 ps. Lattice strain can therefore change sign within the proposed window while energy redistributes among vibrations. [Paper and figures](https://pmc.ncbi.nlm.nih.gov/articles/PMC5087000/) |
| Suspended graphene drums, Dolleman et al., Fig. 5 | Motion under modulated laser heating, including a 38 ns thermal response for a 3 μm oxide-supported drum. A time constant for motion on that support cannot establish a heat-loss bound on a different frame. [Measurements and calibration](https://arxiv.org/pdf/1702.06730#page=4) |
| Graphene single-photon bolometer, 1550 nm | The Fig. 1D archive contains 11,977 dark switching currents and 11,982 at 1 fW at the 2 V gate setting (the ninth row of `JJStats` in `K608toK627_JJStats_compiled.mat`). Fig. 1E includes switching times versus optical power. The readout senses the electron system in a cryogenic device. [Experimental paper](https://doi.org/10.1038/s41467-026-70648-0) · [Downloadable data and analysis](https://doi.org/10.5281/zenodo.18497494) |

None of these records supplies independent whole-sheet-and-frame energy for the two specified pulses. The absolute heat and the gravitational clock remain open measurements.

## Reducing a laboratory record

Run the design calculation from the project root. With measured inputs the same module computes the signed residuals.

~~~sh
python3 -S -m unittest simulator.test_drive_heat simulator.test_absorbing_drive
python3 -S -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.heat
python3 -S -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.heat --records build/drive-heat/observations.json
~~~

The optional observations file is a JSON object with the calibrated one-way time `empty_arm_ps` and an array `records`. Supply integers, exact fractions or decimal readings. Each record describes a run or matched block that follows its complete pulse up to the gate.

| Field | Measured input |
| --- | --- |
| `run`, `pulse` | Identify the sheet and run in `run`. Use `symmetric` or `later` for the exposure. |
| `elapsed_ps`, `timing_error_ps` | Local gate delay from first illumination and maximum timing error. Include reference delay and pulse-width calibration in the relative timing uncertainty. |
| `transmitted_full_fJ`, `deposit_full_fJ` | Lower and upper energies from independent optical records of the matched full pulse, at the end port and deposited in this reservoir respectively. |
| `deposit_to_gate_fJ`, `read_fJ` | Lower and upper energies from the drive optics through the gate and the whole-assembly calorimeter at its read time. |
| `post_in_fJ_max`, `post_out_fJ_max` | Nonnegative upper bounds on all added and lost energy between gate and calorimetric readout. |
| `inward_to_gate_fJ_max` | Optional independent upper bound on all inward transfers other than the drive from the quiet start through the gate. Enables the all-earlier-times bound. |

Keep raw traces, calibration records, blanks and joint uncertainties with the run. Construct simultaneous endpoints including shared optical gains, timing, heat capacity, site of heating, recoil and thermal transfer. The code encloses all corners of the reported intervals. For paired statistical contrasts vary each shared calibration once across both runs. At fixed received dose the finite-recoil allowance on the heat fraction is below $1.5\times10^{-14}$ of full deposited energy for the frozen mass range. Include any timing shift due to sheet motion in the measured gate error.

Read the signed residuals in order. **Port forecast minus full optical deposit** checks the absolute material calibration. **Shape minus optical fraction** checks the delivered profile. **Deposit minus stored energy** tests heat retention directly. A strictly positive lower endpoint on that last residual resolves escape or an unaccounted energy channel under the stated uncertainties. A strictly negative upper endpoint calls for an additional energy source or a calibration correction. An interval containing zero reports how much loss the experiment could still have missed. Both the project forecast and ordinary prompt absorption with complete retention give the same heat target. [Score and sign conventions](heat.py) · [Executable counterexamples](../../../../../../simulator/test_drive_heat.py)
