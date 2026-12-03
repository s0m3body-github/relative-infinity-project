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
4. Calibrate the whole-assembly thermometer in joules with separate electrical heater shots of measured energy $\int VI\,dt$. Vary heating location and duration, verify internal equilibration and measure transfer to the surroundings. Use those controls to bound differences between electrical and optical heating. A lower bound on stored energy from a late reading needs an upper bound on energy added in the meantime. An upper bound from that reading also needs an allowance for intervening losses. A collector integrating everything that ever left the sheet would count energy that had already escaped before the cut. [NIST electrical-substitution calibration and optical heating differences](https://doi.org/10.6028/jres.126.011)

Let $[Y_-,Y_+]$ enclose the calorimetric energy still present at readout. Between the gate and that reading let $I$ bound all energy added, including the optical tail, and $O$ bound all energy lost. Conservation gives

$$Y_- - I \;\le\; U_{\rm gate}\;\le\; Y_+ + O.$$

Compare $U_{\rm gate}$ with $D(t)$ in joules and then divide by the independently measured $D_f$. **Using the final thermometer reading as the denominator would hide steady leakage.** If half of every deposit escaped immediately, both midpoint-to-final thermometer ratios would still be exactly 50% and 13.3423%. At 1 pJ transmitted, that leak would leave 5.851 fJ at the symmetric midpoint and 1.561 fJ at the later midpoint. The independent optical denominator would reveal retained fractions of 25% and 6.6711%, respectively.

## Timing, precision and the rest of the clock window

A verified midpoint timing error of ±0.10 ps in the 3 cm example gives **49.01–50.99%** for the symmetric pulse and **12.72–13.99%** for the later pulse, rounded outwards. These bounds evaluate the cumulative profiles at the two gate edges. Pulse distortion, thermal readout and optical calibration have separate errors. An illustrative accuracy target of one percentage point of the full deposited energy is **0.234 fJ per pJ transmitted**. For the optical subtraction alone that corresponds to **0.000229 of the incident energy**. The published transmission accuracy of 0.001 requires a more precise apparatus-specific differential calibration for a one-point absolute retention test. A longer pulse can test slower hardware at its own duration. Transferring its result to a 25 ps pulse requires an independent bound on the time dependence. [Original optical calibration](https://arxiv.org/pdf/0803.3718#page=3)

If half of one percentage point is reserved for midpoint timing, a verified ±0.050 ps suffices for both profiles. The largest displacement from the nominal fraction is 0.492 percentage points for the symmetric pulse and 0.317 for the later pulse, rounded up. Comparing the heat with the *measured* optical deposit at the actual cut also tests retention when timing or pulse distortion changes that deposit. [Cumulative profiles and gate calculation](heat.py)

One full-pulse calorimetric reading can also bound the energy retained **at every earlier instant**. Start in the measured quiet state. If energy can only leave after deposition, the deficit $D(t)-U(t)$ is the accumulated escape. It increases monotonically. If the measured deficit at or after 65.3230 ps is at most 1% of $D_f$, the deficit at every earlier time is at most that same 1%. With the exact design profiles this would put midpoint retention between 49% and 50% for the symmetric pulse and between 12.3423% and 13.3423% for the later one (values rounded). This is a conditional sensitivity example.

For a reservoir that can receive energy back, independently bound the **gross** inward energy, apart from the measured drive, through the last gate by $B$. Include returning heat, work and any heating above the dark preparation. Write $D-U=O(t)-I(t)$ for cumulative outward and inward transfers, each nondecreasing. At every earlier time,

$$-B\;\le\;D(t)-U(t)\;\le\;D_{\rm gate}-U_{\rm gate}+B.$$

The upper bound follows because the outward transfer can only increase, and at most $B$ can enter between the two times. A negative upper bound would contradict the quiet initial state and the stated input budget. With unrestricted return, half the midpoint deposit could leave and re-enter before the last gate. Both terminal meters would agree exactly in that case. The interrupted midpoint exposure resolves that ambiguity if its own post-cut transfers are measured. Bounding heat alone does not determine the gravitational stress or path of anything that escapes.

## Where energy can return

In the frozen 3 cm layout the nearest end absorber is 2.6894 mm from the sheet and the central catcher is 6.0606 mm away. Light that first leaves the sheet at local time zero can return along those paths at **17.942 ps** and **40.432 ps**, respectively. Both miss the 12.509 ps cut. Both can contribute by 65.323 ps. These are earliest arrivals for the ideal distances in vacuum. Use the closest illuminated faces and allow for positioning error and early pulse tails in the apparatus. Light already in flight, a stray beam from the source, probe heating and work through a support have their own timing. [Frozen positions and time origin](derivation.md#inputs-fixed-before-evaluating-the-second-pulse)

In a separate heat experiment, a passive reflecting surface more than **9.792 mm** from the entire active boundary cannot send sheet-originated light back by the nominal deadline. This follows from the round-trip travel time $2d/c$. At 10 mm the earliest such return is 66.713 ps. If the thermometer reads later, extend the return controls through that reading. The frozen clock layout still has its two nearer absorbers.

Collect the returning beams independently of the sheet thermometer. For each path, bound the energy registered in the inward direction by $M$ and calibrate a lower bound $e>0$ on the fraction the monitor would register. The corresponding cap is $M/e$. Calibrate across the spectrum, angles, polarizations and times admitted by the assembly, including repeat passages. Ports that a monitor misses need a separate allowance. If overlapping beams interfere, use their measured joint optical flux or establish isolation independently. Assign each transfer once in the optical deposit and boundary accounts.

Include positive changes in background heating and any reduction in ordinary dark-run cooling. For example, on a thermal link the driven run's total inward flow plus the dark run's total outward flow gives a conservative allowance for apparent inward energy after dark subtraction. A tighter differential allowance needs information about when the two flows occur. Equal integrated *net* flows can conceal energy leaving and returning within one integration bin.

A published 633 nm calibration shows the relevant optical scale. Ten integrating-sphere measurements of the LOCR receiver gave reflectances of 69, 87, 84, 82, 81, 83, 69, 84, 83 and 83 parts per million. Their mean is 80.5 ppm. The report rounds the result to **81 ppm with 3 ppm combined standard uncertainty**. For scale, 81 ppm of 1 pJ is 0.081 fJ, or 0.346% of the nominal sheet deposit. The entire one-percentage-point allowance at that dose is 0.234 fJ. The published receiver used a helium–neon beam and its own cavity geometry. The experiment needs a return measurement of its own outer absorber and centre, with its pulse and collection geometry. [NIST SP 250-62, Tables J.1 and J.2](https://nvlpubs.nist.gov/nistpubs/Legacy/SP/nistspecialpublication250-62.pdf#page=142)

## What a delayed whole-assembly reading can establish

Let $g$ be the gate and $r$ the later heat read. Measure the optical deposit through the gate, with upper endpoint $D_g^+$. Bound the additional drive deposit from $g$ to $r$ by $P$, and **all other inward energy from the quiet start through $r$** by $B_r$. Use $B_g$ for the part that could have arrived by the gate. If the thermometer gives at least $Y_-$ joules at $r$, then for **every** $0\le t\le g$,

$$
-B_g\ \le\ D(t)-U(t)\ \le\ D_g^+ + P - Y_- + B_r .
$$

To see the upper bound, start with the shortfall at readout and add back the inward transfers between $t$ and $r$. Outward transfers over that interval can only reduce the inferred earlier shortfall. The same incoming energy allowance covers both sides of the gate and enters the upper bound once. The lower bound follows from the maximum energy that could have entered by $t$. Divide both signed endpoints by the independently measured full optical deposit. On an interrupted run this covers the matched prefix. On a complete run the earliest possible gate must reach the clock deadline.

**A high late reading can certify retention even with unknown intervening heat loss.** A low late reading is ambiguous. A sheet that loses half its deposit just before the cut and one that loses the same energy just after the cut can give identical late readings. To establish a loss *by* the cut from that low reading, measure or bound the energy lost after it.

An independent outgoing measurement can also establish early loss. Measure both the entire energy collected in one channel and the part accepted by an early time gate. Subtract the largest signal that prompt scatter, background and late arrivals could contribute. If the remaining early escape exceeds the independently bounded energy that could have returned, the whole assembly had a shortfall at the cut. In the worked later-pulse example a signal above 0.41749 fJ would resolve a shortfall exceeding one percentage point of the full dose. A published two-calorimeter experiment supplies a test of the required heater subtraction. [Early escape, numerical example and measured guard trace](guard/README.md)

For a synthetic full-pulse example, take an optical deposit of 23.38–23.42 fJ, a calorimeter reading of 23.32–23.40 fJ near 1 μs, at most 0.005 fJ additional drive deposit and 0.125 fJ other inward energy through readout. A gate at $65.43\pm0.10$ ps covers the deadline. The upper shortfall is $23.42+0.005-23.32+0.125=0.230$ fJ. Throughout the clock window the signed shortfall lies between **−0.535 and +0.984 percentage points** of the full deposit, rounded outwards. These numbers specify instrument performance one could test. Whole-assembly energy for both pulses is still awaiting measurement. [Runnable example with individual return channels](heat-control-example.json)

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
python3 -S -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.heat --records foundations/local_dynamics/contact_clock/recoil/driven/absorbing_drive/heat-control-example.json
python3 -S -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.heat --records foundations/local_dynamics/contact_clock/recoil/driven/absorbing_drive/guard/example.json
python3 -S -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.heat --records build/drive-heat/observations.json
~~~

The optional observations file is a JSON object with the calibrated one-way time `empty_arm_ps` and an array `records`. Supply integers, exact fractions or decimal readings. Each record describes a run or matched block that follows its complete pulse up to the gate.

| Field | Measured input |
| --- | --- |
| `run`, `pulse` | Identify the sheet and run in `run`. Use `symmetric` or `later` for the exposure. |
| `elapsed_ps`, `timing_error_ps` | Local gate delay from first illumination and maximum timing error. Include reference delay and pulse-width calibration in the relative timing uncertainty. |
| `transmitted_full_fJ`, `deposit_full_fJ` | Lower and upper energies from independent optical records of the matched full pulse, at the end port and deposited in this reservoir respectively. |
| `deposit_to_gate_fJ` | Lower and upper drive deposits from the optics through the gate. |
| `read_fJ` | Lower and upper joules from the whole-assembly calorimeter at its read time. For a test with only the timed outgoing detector, omit this field and use `outward_control` with an independent bound on inward energy through the gate. |
| `post_in_fJ_max` | Nonnegative upper bound on all added energy between gate and calorimetric readout, including any drive tail. This or the `read_control` record supplies the lower calorimetric bound on gate energy. An independent outgoing record can bound early escape with this endpoint open. |
| `post_out_fJ_max` | Optional upper bound on energy lost between gate and calorimetric readout. Either this bound or a complete outgoing measurement supplies the upper calorimetric bound on gate energy. The JSON uses `null` for an open endpoint. |
| `inward_to_gate_fJ_max` | Optional independent upper bound on all inward transfers other than the drive from the quiet start through the gate. Enables the all-earlier-times bound. |
| `read_control` | Optional measured control for the entire interval from the quiet start through the last possible calorimetric read. Supply a `read_ps` interval, `monitored_through_ps`, `post_drive_fJ_max`, `other_inward_fJ_max` and a `paths` object keyed by returning channel. |
| `outward_control` | Optional record of disjoint outgoing paths. Its `calibrated_gate_ps` interval covers the possible cut. Each entry in `paths` supplies `total_fJ_max`, `early_fJ_min`, `early_background_fJ_max` and `late_to_early_max` for the same collected energy. |
| `read_ps` | Earliest and latest possible heat read when using an outgoing control to bound late escape. The shared interval in `read_control` also supplies this timing. |

For a complete outgoing cap after the cut, supply a positive `post_collection_min` on every monitored path, a separate `post_other_fJ_max` for all other outward transfers, and `covered_through_ps` in the outgoing control reaching the latest possible heat read. Both time limits refer to crossings at the assembly boundary, with detector delays accounted for. The early bound remains available with partial collection. `outward_control.pre_out_fJ_min` reports the gross early escape. `gate_deficit_fraction` combines the thermometer and outgoing controls with any independent cap on earlier inward energy. A positive lower endpoint establishes an early net shortfall. Incompatible whole-assembly and boundary readings are flagged with `gate_balance_consistent` false when the returned-energy budget rules them out. [Worked input record](guard/example.json)

For each inward path in `read_control` supply `earliest_ps`, a conservative lower bound on its first possible arrival referenced to the leading light at the sheet. Use an arrival at or before zero for a path already active at the start. A path that can reach the assembly by the latest read also needs `registered_fJ_max` and `collection_min`. Each integral must cover the quiet start through the latest read, including the response tail of the monitor. Include pre-existing fields, unmonitored directions, non-optical input and dark corrections in the independently bounded `other_inward_fJ_max`. A separate post-cut input measurement or a tighter gate integral may also be supplied. The reduction uses the tighter applicable bounds.

`stored_fraction` uses the calorimeter and post-gate controls. With a gate input bound, `balance_stored_fraction` applies $U(g)\le D_g^+ + B_g$ and deducts any independently established early escape. Read `earlier_deficit_fraction` for the range of signed shortfalls throughout the matched exposure. `covers_retention_deadline` reports time coverage for a consistent, finite upper shortfall bound. The endpoints of the shortfall interval determine the precision that the run achieved.

Keep raw traces, calibration records, blanks and joint uncertainties with the run. Construct simultaneous endpoints including shared optical gains, timing, heat capacity, site of heating, recoil and thermal transfer. The code encloses all corners of the reported intervals. For paired statistical contrasts vary each shared calibration once across both runs. At fixed received dose the finite-recoil allowance on the heat fraction is below $1.5\times10^{-14}$ of full deposited energy for the frozen mass range. Include any timing shift due to sheet motion in the measured gate error.

Read the signed residuals in order. **Port forecast minus full optical deposit** checks the absolute material calibration. **Shape minus optical fraction** checks the delivered profile. **Deposit minus stored energy** tests heat retention directly. A strictly positive lower endpoint on that last residual resolves escape or an unaccounted energy channel under the stated uncertainties. A strictly negative upper endpoint calls for an additional energy source or a calibration correction. An interval containing zero reports how much loss the experiment could still have missed. Both the project forecast and ordinary prompt absorption with complete retention give the same heat target. [Score and sign conventions](heat.py) · [Executable counterexamples](../../../../../../simulator/test_drive_heat.py)
