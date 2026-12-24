# One shell, one clock and what makes the shell fall

Imagine a hollow shell held up by waves travelling in opposite directions around its rim. A clock at its centre sends a flash to the inner wall and counts until the reflection returns. Fix the wave occupation and the material tension. Let the shell settle under its own gravity. The same choice of local work determines its radius, what it takes to move it, how much gravity it produces and what the central clock reads.

**The pulsar rules out one proposed repair.** In the original field law, what makes a shell pull on other bodies exceeds its total rest energy in common mass units. Could moving the shell supply the missing inertia? If all its exchanges have the same value after a common empty-radar boost, the answer for a closed relaxed body is exact. Its inertia is its total rest energy, including the field and the material holding it together. The missing second-order kinetic term is zero. Under the published timing reduction and the study’s stellar assumptions, this leaves at least **24.85 parts per million** of unequal fall for PSR J0337+1715. Even the least restrictive observed 95% limit is **2.60 ppm**. [Proof and an explicit moving shell](derivation.md#can-motion-supply-the-missing-mass) · [Measured limits and assumptions](observations.md#psr-j03371715)

**A different local work removes the discrepancy.** Keep the clock itself and change what neighbours compare. Charge a link for the ratio of their rates in each direction and average the two costs. The same action then gives exactly equal gravitational and inertial mass for any relaxed assembly covered by the scaling argument, on every finite mesh. In the example the new work changes the shell's gravitational pull at second order. The inertia of the same material has the same expansion to that order in both laws. This choice was made after learning of the pulsar discrepancy. [Two independent equations and the matched-material calculation](derivation.md#which-second-order-coefficient-changed)

Adding a moving test layer by its locally measured energy fixes the radial inertia when coincident layers compose. The resulting late-minus-early pulse contrast is −0.00313957 in empty-clock units per unit drive. The three-station focusing test identifies the nonlinear obstruction to using the same exterior with ordinary vacuum focusing. [Moving layers, directional radiation and data](stress/README.md)

| What the central clock reads | Return time divided by the same empty-gravity reading | Maximum change under any further exterior subdivision |
| --- | ---: | ---: |
| Original absolute-load law | 0.893297150 | 0 on its matched radial network |
| Ratio law, 1 exterior interval | 0.897642353 | 1,363.927 ppm |
| Ratio law, 8 equal intervals | 0.896300372 | 21.947 ppm |
| Ratio law, 37 equal intervals | 0.896279453 | 1.027 ppm |
| Ratio law, 38 equal intervals | 0.896279400 | 0.974 ppm |
| Ratio law, lower bound over all subdivisions | 0.896278426 | |

The uncertainty column is in parts per million of the empty reading, rounded upwards. “Equal” means equal exterior radial resistance. Every split allows the material to settle again. **38 is the first equal partition that guarantees one part per million**. The two laws differ by at least 0.2981% of the empty reading for this synthetic material. This is a finite error certificate for a particular instrument and preparation. An experimental counterpart would need independently characterized material and gravity strong enough to distinguish the readings. [Exact certificate and material parameters](derivation.md#finite-field-material-equilibrium-and-return-count) · [Machine-readable results](results/shell.json)

There is a shorter description if splitting empty space must leave its two end clocks *exactly* equivalent. That extra condition fixes the link work to half the squared logarithm of the clock-rate ratio, times its conductance. One exterior link then suffices for the entire settled shell. Its normalized count is $\sqrt{(1+\sqrt{1-8T})/2}=0.896278426\ldots$ for the same tension $T$. Two bounded square roots give the result to any requested precision. The optical field coincides with the previously studied exponential metric. Exact subdivision independence is a physical modelling choice. [Composition proof, one-link check and finite arithmetic](derivation.md#exact-subdivision-and-a-spherical-ray)

![Maximum further change in the central clock reading versus the number of exterior intervals, and the M87 angular-size distribution with both forecasts marked](results/clock-and-shadow.png)

**The same work makes a separate optical prediction.** At the stated resolution a dark spherical mass has a critical light curve **4.35%–4.63% larger in angular size** than Schwarzschild’s at the same weak orbital mass. Combining public M87 radio and stellar distributions gives a conditional central 95% interval of **−1.03% to +55.43%**. Both predictions fit. The images constrain the emitting plasma as well as gravity. Later bright-ring measurements admit an exact trade between angular size and emission calibration, and the earlier Sgr A* test retains its tension under the VLTI mass prior. [M87 records, earlier mass priors and later images](observations.md) · [EHT multiepoch result](https://doi.org/10.1051/0004-6361/202451296) · [Independent stellar data](https://arxiv.org/abs/2611.05486)

**A pressure kick now resolves the momentum crossing a vacuum cut and the return on the central clock.** Delaying the kick increases the echo under one surface storage law and decreases it under the other. A local strain measurement can distinguish the laws before using the echo. The natural scalar-only radiation law fails two real orbital clocks at fixed static strength. The next physical problem is deriving the outgoing directional stress from the same material and link work. [Driven shell, proof and observations](kick/README.md)

## Reproduce the study

Run from the project root. The shell checks, posterior calculation and measured cases use the standard library. The old pulsar case returns status 1 for the recorded discrepancy.

~~~sh
python3 -S -m unittest simulator.test_moving_shell simulator.test_strong_fall
python3 -S -m gravity.compact_binary.strong_fall.moving_shell.study --out build/moving-shell/shell.json
python3 -S -m simulator check --case j0337-reciprocal-fall --json
python3 -S -m simulator check --case j0337-ratio-exchange --json
python3 -S -m simulator check --case m87-ratio-exchange-shadow --json
~~~

The following command recovers all four radio and stellar curves from the source archive using Poppler's pdftocairo. The released curve table can also be used offline. With Matplotlib installed, add the figure option to the study command as shown.

~~~sh
python3 -m gravity.compact_binary.strong_fall.moving_shell.digitize --archive build/moving-shell --out build/moving-shell/profiles.csv
cmp build/moving-shell/profiles.csv gravity/compact_binary/strong_fall/moving_shell/profiles.csv
python3 -m gravity.compact_binary.strong_fall.moving_shell.study --out build/moving-shell/shell.json --figure build/moving-shell/clock-and-shadow.png
~~~

[Research protocol](protocol.md) · [Shell and optical equations](derivation.md) · [Source data and interpretation](observations.md) · [Earlier lunar and pulsar tests](../README.md)
