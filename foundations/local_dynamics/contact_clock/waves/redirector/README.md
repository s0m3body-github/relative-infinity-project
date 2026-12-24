# What does the clock read when the source turns back?

Put two balanced bars on a common hinge. Twist the spring between them, hold it with an internal latch and let go. The bars turn in opposite directions. A sheet of these pairs sends a weak disturbance toward two mirrors. Light from a single clock makes a round trip along each arm. At reception, compare the phases of the two beams. The empty apparatus fixes the laser frequency and the travel time. The preparation, latch, spring and incoming signals determine everything else in this example. [Apparatus, action and assumptions](derivation.md#the-released-pair)

**At the first two returns, the change in the source’s shape gives the light reading.** Conservation explains this shortcut. The spring and its supports carry stress. Counting that stress together with the moving masses fixes the net disturbance from how the mass distribution changes. Omitting the supports can give a wrong late reading even when every individual particle collision conserves momentum. The earlier switch of eastward motion to northward motion would have to leave a compact source with a changed shape. A mechanism that restores its original shape and motion cannot produce that complete stress history. [Conservation and the counterexample](derivation.md#what-a-closed-source-can-emit)

Choose the one-way light time to equal half a mechanical oscillation. The first clock reading, in calibrated units, is $e=(1+a)/2$, where $a$ is the fraction of the source’s angular displacement left at that half-cycle. The second reading is **$2e(1-e)$**. An independent encoder can supply $a$. Equivalently the first optical reading forecasts the second once the source strength and detector orientation are known. With very weak radiation loss the first reading approaches one and the second approaches zero. An intervening path that stores and returns some of the disturbance instead gives early and late readings approaching −0.60 and +0.64. Both pathways satisfy the same empty calibration and steady response. The second reading distinguishes them. [Readout and normalization](derivation.md#one-clock-two-returns)

| Reading in an aligned apparatus | First return | One arm time later |
| --- | ---: | ---: |
| Direct path | +0.99494610 to +0.99510807 | +0.00973499 to +0.01005891 |
| Path with one return | −0.59706484 to −0.59696766 | +0.63073016 to +0.63102817 |

The table encloses the continuous solution of a declared numerical example with 128 time intervals per arm, a spring frequency times arm time of 22/7 and a radiation damping rate times arm time of 1/50. These values exercise the feedback and finite accuracy. The equations give one energy balance for the rotors, spring and outgoing waves. A local light-path integration and the independent source-shape calculation agree exactly on every tested subdivision. For the half-cycle family, **five bits** of encoder amplitude suffice for both readings at absolute accuracy 1/64 when the other apparatus data are known. Four bits fail over the declared range. The same compression follows in the shared weak sector of GR. [Error and storage proofs](derivation.md#finite-accuracy) · [Exact-arithmetic results](results/clock.json)

![Left, the first two direct and delayed optical returns following release of a spring. Right, measured phase residuals of the separate ETH rotating-bar experiment by distance, rotation and harmonic.](figures/source-and-phases.png)

The dots on the left mark the two clock readings. At right each vertical bar is the declared combined allowance, including reference calibration and a possible 1% parasitic force. The symbols distinguish two and four beam oscillations per shaft turn.

**Two published experiments test related parts of the calculation.** At Virgo a timed rotor and an independent laser push the same mirror. Five higher-frequency observations prefer an additional delay of 5.42 ± 3.77 microseconds statistically, with a shared timing allowance of ±16.8 microseconds. Transferring the delayed pathway specifically to the rotor force would give 40.02 microseconds. At ETH two rotating tungsten bars excite a bending beam. Reversing both shafts reverses the measured phase. The measured magnitudes, however, differ by 4.38° at the same separation. Both the finite calculation and the authors’ three-dimensional reference miss these data under the stated error budget. The two laboratories measured near-field forces. Direct gravitational radiation from a spring release and the two optical returns above remain predictions. [Virgo timing, both signs of the 30 Hz control](../../../../../gravity/rotating_source/virgo_phase/README.md) · [ETH reversal, raw sweeps and chamber motion](../../../../../gravity/rotating_source/rotating_bars/README.md)

Run these commands from the project root.

```sh
python3 -S -m unittest simulator.test_material_redirector
python3 -S -m foundations.local_dynamics.contact_clock.waves.redirector.study --out build/redirector/clock.json
python3 -S -m simulator check --case virgo-rotor-phase --table
python3 -S -m simulator check --case rotating-bars-directional-phase --table
```
