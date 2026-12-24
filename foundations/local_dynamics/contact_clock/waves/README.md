# Which way does the returning light shift?

Two equal light paths meet at one clock. Calibrate them while the nearby source is quiet. Send a disturbance from a sheet of moving matter. On one side of a 45° turn the first beam returns later. Turn the instrument a little farther and the other beam returns later. The recorded quantity is the returning phase at the clock. Giving the distant mirrors simultaneous positions plays no part in reading it.

A self-contained source sharpens this example. When a spring turns two balanced bars, conservation lets us read the early and late optical phases from the change in shape. The earlier switch of the moving particles would leave a compact source deformed. [Released material source, proof and laboratory records](redirector/README.md)

Hajduch’s moving material exchange supplies the **direction** of the disturbance. Redirect equal numbers of streams so that more travel east–west and fewer travel north–south. All the mass is still there and the net momentum stays zero. A resting clock has the same first-order response. A moving probe responds differently along the two directions. Assuming the same quadratic rule for light and prompt propagation at the calibrated light speed gives the following signed readings. [Derivation, physical inputs and scope](derivation.md) · [Earlier calibration of a moving clock](../recoil/derivation.md#two-moving-ends)

| First arm | Prompt propagation | One stored return | Direction-independent source coupling |
| --- | ---: | ---: | ---: |
| Along the first source axis | +1 | −7/25 | 0 |
| Just below 45° | +239/28561 | −(7/25) × 239/28561 | 0 |
| Just above 45° | −239/28561 | +(7/25) × 239/28561 | 0 |

All entries use one clock, the same source, an empty one-way arm time and the same normalization calculated from mass, speed and the independently supplied gravitational strength. The source axes, detector rotation and first returning phase define the sign. The calculation works for an eight-pair switch and for the earlier smooth benchmark pulse. The comparison with weak GR gives the same prompt readings. A calculation in coordinates where the mirrors move gives the same total at the clock. [Signed coefficients, physical scales and mirror terms](results/apparatus.json) · [Independent wave and detector benchmark](../../../../gravity/vacuum_wave/README.md#one-interferometer-in-two-coordinate-systems)

**What the steady experiment leaves open.** Give the same material transmission port one internal return path taking one empty arm time. It can store positive energy, return it locally, and have exactly the same steady response as a prompt port. For one explicit rule the phase during the fixed gate reverses. A source monitored just before the port and sampled again before the first internal return would distinguish the two rules. The astronomical network measures the incoming disturbance after propagation. It checks which directions matter at the detector. [Port equations and distinguishing measurement](derivation.md#one-physical-return) · [Public three-detector test](measurement.md)

**What can actually be shortened.** Fix the two source axes, the gate, prompt propagation, and an absolute error of 1/64 of the maximum sustained aligned response. Six bits of source history suffice to answer every possible detector orientation. Five bits fail on 33 realizable preparations. With a delayed channel the early part of the history matters separately. This saving belongs to the specified reading and accuracy. The linear GR benchmark admits the same reduction. [Finite record and counterexample](derivation.md#six-bits-for-one-reading)

**What three real detectors recorded.** At the position fixed by the optical discovery of GW170817, the two transverse components forecast the signed Hanford signal from Livingston and Virgo. Pooling 90–230 Hz nearly cancels the observed signal. Keeping three frequency bands gives a squared discrepancy of 1.33 against a joint 95% threshold of 14.58. Zero response gives 67.05 and the tested transverse breathing response gives 30.86. The angular result is shared by weak GR. A source monitored before its signal propagates is still needed to distinguish the two transmission laws above. [Data, uncertainty and signed readings](measurement.md) · [LIGO–Virgo open strain](https://dcc.ligo.org/LIGO-P1700349/public)

## Reproduction

From the project root run the following. The exact calculations and the simulator fixture use the Python standard library. The strain reduction has its own instructions and source checksums. [Reduction of GW170817](measurement.md)

```sh
python3 -S -m unittest simulator.test_contact_wave
python3 -S -m foundations.local_dynamics.contact_clock.waves.study --out build/contact-wave/apparatus.json
python3 -S -m simulator check --case gw170817-hanford-quadratures --json
```
