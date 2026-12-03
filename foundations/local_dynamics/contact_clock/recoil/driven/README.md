# A kick while the flash is in flight

Send a flash from a freely falling clock to a mirror. Before the flash reaches the mirror, a nearby drive sends two light packets in opposite directions and kicks two equal masses. Run the same apparatus again with the drive off. What changes on the clock when its flash returns?

**In the weak-field calculation the flash returns earlier.** With packets absorbed by the masses, the change in proper return time is **−0.19641916 times $GE/c^5$**, where $E$ is the energy launched toward each mass. The drive loses energy, the packets carry momentum across the gap, and each mass moves when its packet arrives. Halfway to the ordinary reflection time, the positive-side mass carries 14.485% of its final impulse and the light still carries the other 85.515%. The earliest disturbance from the drive reaches the clock only after the flash has reflected. This is a calculation for a specified weak apparatus. For scale, $GE/c^5$ is about $2.76\times10^{-53}$ seconds per joule. [Preparation, equations and absolute units](derivation.md) · [Printable note](Hajduch_Driven_Echo.pdf)

A follow-up specifies two graphene sheets and uses measured optical transmission to fix how much energy their passive ports can supply. With heat retained in each sheet and its frame, the calculation predicts a second pulse’s clock reading. The midpoint heat tests that material assumption directly. [Measured drive and frozen second-pulse forecast](absorbing_drive/README.md)

| Preparation or law | Change in return time, in units of $GE/c^5$ | What is controlled |
| --- | ---: | --- |
| Drive off | 0 | Same initial source geometry, empty arm and clock |
| Packets absorbed | −0.19641916028 | Each mass picks up momentum $E/c$ and internal energy at leading order |
| Packets reflected and recovered | −0.10690606197 | Same final impulse at this order, with elastic source mirrors of fixed rest mass |
| Packets absorbed, extra coupling of the actuator to tidal curvature | −0.19806682693 | Exactly the first absorption preparation, with a different gravity law |
| Packets absorbed, driven transfer between three energy reservoirs | −0.19775567634 | Same beams and body impulses, specified actuator width and finite signal delay |

An internal response proportional to the two opposing launch forces vanishes whenever the drive is quiet. With the same three reservoirs present, setting that response to zero or giving it a specified finite strength produces disjoint clock intervals for **the same** absorbing apparatus. The finite-width alternative gives **[−0.19777387, −0.19773749]** at the recoil ratio below. The ideal point contact gives a second calculation of the same kind of ambiguity. Even with the law fixed, specifying the final velocities alone loses information about how energy moved in the elastic experiment. [Three reservoirs and the two links](derivation.md#a-resolved-actuator-with-three-reservoirs) · [Point contact and elastic control](derivation.md#two-coasting-equivalent-laws)

For packets absorbed with $E/(mc^2)=10^{-9}$, the first-order-in-gravity coefficient is enclosed in **[−0.19643735, −0.19640097]**. The alternative coupling gives **[−0.19808502, −0.19804864]**. The intervals include finite recoil. Using 128 representative positive packets introduces at most another 0.000000942 in the leading coefficient. Three emission-time moments and the known total energy suffice to evaluate that leading clock reading directly. Computing it that way needs only one logarithm of a rational number. A bound on higher gravitational orders for a material source of specified radius remains open. [Finite recoil and subdivision proofs](bounds.md) · [Exact results](results/driven.json)

**The same source also sends a directional gravitational wave.** Its outgoing energy and the equal, opposite momenta in the two hemispheres follow from the traveling packets' stress. Put a second equal-arm instrument broadside to the kick and keep the full pulse. Changing the first arm from 44.76° to 45.24° gives exactly $+239/28561$ and $-239/28561$ times the aligned phase. Both values are obtained from the emitted wave, with its amplitude fixed by the drive. A description that merges the two orientations must miss one by at least 0.00836805. Both laws for the absorbing drive give these same two readings when the detector integrates over the full pulse. They use the propagation law of linearized GR. [Emitted waveform, flux and phase](derivation.md#radiation-and-the-rotated-detector)

![Left, momentum passes through the light into a mass before the clock receives the disturbance. Centre and right, forecasts for two sets of eclipse observations with a common mass uncertainty.](results/impulse-and-eclipses.png)

The white-dwarf pair J0651 supplies a separate measurement of radiation through orbital energy loss. The first four eclipsing epochs set the clock. Eleven later journal timings fall outside the joint 95% forecast region. Eight subsequent observations through April 2013, recovered from a dissertation figure, fall inside theirs. Both comparisons reuse the four early eclipses. Both Hajduch's weak tensor law and the conventional quadrupole make the same forecast. In the two right panels the observed bars show timing errors, the bands propagate the early clock and masses, and zero means constant orbital period. [Eclipse dates, signed residuals and tidal uncertainties](../../../../../gravity/compact_binary/j0651/README.md)

From the project root, the main calculations run offline with Python 3.12.

```sh
python3 -S -m unittest simulator.test_driven_echo
python3 -S -m foundations.local_dynamics.contact_clock.recoil.driven.study --out build/driven-echo/clock.json
python3 -S -m gravity.compact_binary.j0651.records
```

The eclipse command prints both forecasts and exits with status 1 for the journal discrepancy.

For an independent numerical integration of the original retarded kernels, run `uv run --with numpy --with scipy python -m foundations.local_dynamics.contact_clock.recoil.driven.independent`. It evaluates absorption at three recoil ratios, the elastic source and the finite three-reservoir change.
