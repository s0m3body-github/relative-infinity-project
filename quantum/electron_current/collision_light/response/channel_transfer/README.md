# What returns to the hydrogen atom after a collision?

The following study established the common-angle counterexample. A subsequent two-contact rule recovers that photon and reveals a separate failure on a reserved 50 eV experiment. [Subsequent energy test](../angular_exchange/README.md) · [Original two-standard-deviation widths in Williams’s paper](../angular_exchange/README.md#what-williams-actually-reported)

One electron hits hydrogen. A scattered-electron count tells us how often the atom was excited. The direction of a photon emitted by that atom also probes the relative phases of its excited states. A finite rule with one measured strength now reproduces the three previously missing electron counts. The photon distinguishes two angular channels that this rule treats alike. [Electron measurements](https://doi.org/10.1088/0022-3700/8/10/016) · [Photon experiment](https://doi.org/10.1088/0022-3700/14/7/014) · [Corrected photon analysis](https://doi.org/10.1088/0953-4075/39/20/C01)

## Three readings recovered at 54 eV

The only fitted number in the orbital model comes from 25 absolute excitation measurements at 100 eV. The 54 eV readings and all photon data were excluded from that fit. The choice of the temporary state was informed by earlier failures on these data. All cross sections below are in squared Bohr radii per steradian. The signed residual divides prediction minus observation by the quoted experimental error. [Calibration experiment](https://doi.org/10.1103/PhysRevLett.82.3980) · [Optical reference, Table X](https://doi.org/10.1103/PhysRevA.41.5916)

| Electron angle | Measured | Earlier common gain | Finite orbital return | Signed residual | Optical reference | Reference residual |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 20° | 1.040 ± 0.070 | 0.848268 | 0.976463 | −0.91 | 0.968 | −1.03 |
| 100° | 0.00598 ± 0.00061 | 0.004590 | 0.005375 | −0.99 | 0.00553 | −0.74 |
| 130° | 0.00320 ± 0.00038 | 0.002421 | 0.002829 | −0.98 | 0.00282 | −1.00 |

The 34-orbital prediction passes 25 of the original 37 absolute measurements, including all 24 that the optical reference passes. It passes all six elastic-to-excited ratios under the weighted measurement and each of the three molecular reductions. It retains all 25 reference-passing elastic readings across two campaigns, all 16 reference-passing deuterium Stokes components and all three lifetimes. Williams’s two reductions of the 2s counts and his 2p counts give 33 readings at 54.4 eV. The model passes 33 and the optical reference passes 30. The two reductions share experimental information. The 25 later excitation measurements serve as calibration data. [All scores, including adverse trials](results.json) · [Individual readings and criteria](replay.json) · [Resolved experimental and optical values, Tables VII–VIII](https://mst.elsevierpure.com/ws/portalfiles/portal/41567234/Coupled-Channel%20Optical%20Calculation%20of%20Electron-Hydrogen%20Scatteri.pdf#page=10)

## Which physical assumption fails?

At 54.4 eV the 20° photon yield measures a 2p excitation cross section of **1.04 ± 0.11**. The corrected 30° real coherence is **0.1806 ± 0.0212**. The optical calculation gives **0.861** for the first reading and the published exterior-complex-scaling reference gives **0.2179** for the second. Both enter their two-error bands. The orbital return gives **0.84159** for the first reading and **0.22914** for the second. The latter is +2.29 quoted errors. At 140° the predicted coherence is **0.16136** against **0.1248 ± 0.0352**. [Published optical comparison](https://doi.org/10.1103/PhysRevA.41.5916) · [Corrected correlation and reference](https://doi.org/10.1088/0953-4075/39/20/C01)

On the branch near zero, the 20° count needs a return angle of at least **0.05195 radians** and the 30° photon permits at most **0.00138 radians**. Checking every angle on the full circle also excludes simultaneous agreement, even after widening each band by another 0.0001 in its own units. The proof holds for the reconstructed complex amplitudes of the specified 34-orbital collision. It compares two reported pointwise bands. The photon analyses share apparatus and do not define independent joint probabilities. [Exact rational calculation](certificate.py) · [Band limits and subdivision certificate](results.json)

![The 20 degree excitation and 30 degree coherence as the same return angle varies. Their measured two-error bands select disjoint angles.](return-angle.png)

## What the published angular amplitudes localize

Bray and Stelbovics tabulate the complex 2p amplitudes for both spin channels through total angular momentum J = 4 at 54.4 eV. We imported all 18 entries from each of their 70- and 80-state calculations. Replacing only the phases keeps every channel probability fixed. The 30° coherence then reads 0.22931 and 0.23210. Even allowing half the last printed unit for each real and imaginary component gives lower bounds of **0.22387 and 0.22668**, both above the limit of 0.22300. Allowing the two outgoing 2p branches to exchange probability at fixed total strength in each spin and J sector also leaves both central predictions high. [Primary Table II](https://doi.org/10.1103/PhysRevA.46.6995) · [Tabulated phases and precision](phase54.csv)

Substituting the complete low-wave amplitudes moves the 30° coherence to **0.18824 or 0.18541**, inside its band. It pushes the 20° 2p cross section down to **0.76853 or 0.76614**, below its lower edge of 0.82. Both mixed calculations leave positive unobserved probability in every modified sector. This locates a change that helps the photon and costs too much forward excitation when applied in full. [Signed amplitudes and rounding propagation](phases.py)

For a diagnostic, move a fraction of the complex difference from the orbital prediction toward each published calculation. On the integer-percentage grid, shares **21% through 26%** place both readings inside their bands even after propagating the printed precision. **21%, 22% and 23%** also retain every central reference-passing resolved orbital, corrected photon and Stokes reading for both published matrices. At 24% the 80-state alternative loses the 140° population fraction. The earlier 20% example meets the central readings but its rounding enclosure crosses the 30° edge. These substitutions concern only 54.4 eV. The other energies still use the original one-calibration orbital rule. The shares were inferred after inspecting the measurements and the diagnostic imports standard-theory amplitudes, so it earns no parity credit. An independently predicted change in the amount returned to each low angular channel could now be scored against both instruments. [All substitutions, surviving shares and adverse controls](results.json)

## The finite exchange and its calibration

Within each incident spin and total-angular-momentum sector, let B be the length of the existing outgoing n=2 amplitude vector. Let U be the length of its unobserved complement. With elastic probability P, the archived column supplies U² = 1 − P − B². The trial rotates the pair into (B cos α + U sin α, U cos α − B sin α). Each component keeps its archived complex direction. The outgoing probabilities still sum to one, and the elastic amplitude and exterior Born completion keep their measured-channel normalization. A zero-length subspace has no prepared direction and receives no coherent transfer. The unobserved phase and alignment with the existing excited vector are physical assumptions. This construction specifies the incident 1s preparation. A microscopic material law for those directions remains open. [Finite channels and spin amplitudes](transfer.py) · [Underlying Coulomb and exchange calculation](../../derivation.md)

The local spatial assumption is that passage through the target creates a temporary scalar state and that a second contact samples it. With an incident electron of momentum k, the two contacts supply the squared overlap F(k)². The trial angle at any energy is α₁₀₀ times [F(k)/F(k₁₀₀)]². For a uniform temporary state the spatial weight is the 1s wavefunction. Inside the archived target radius of 28 Bohr, F is the integral of r² exp(−r) sin(kr)/(kr) divided by the integral of r² exp(−r). A short expression for the energy dependence uses F(k) ≈ (1+k²)⁻² in atomic units. Discarding the radial weight beyond 28 Bohr changes the normalized overlap by at most **5.83 × 10⁻¹⁰**. The collision Hamiltonian and target-space approximation require separate error estimates. [Formula, finite cells and alternatives](compact.py)

A finite evaluation is also available. Replace each radial shell by its conditional mean radius using its positive r² exp(−r) mass. The second radial derivative of sin(kr)/(kr) is bounded by k²/3 through its cosine integral. The variance inside a shell of width h is at most h²/4, giving a total error at most k²h²/24 before floating-point roundoff. At 65,536 shells the largest such bound across these energies is **1.12 × 10⁻⁷** in F. The 36-orbital sensitivity with its own 100 eV calibration still misses the 20° and 100° absolute readings and the 140° photon reading. Refining this spatial sum and changing the collision basis test different assumptions. [Finite sums and both target spaces](results.json)

For each of the 25 mixed-beam measurements invert its increasing intensity branch at 100 eV and take the median. This gives **α₁₀₀ = 0.00797260 radians**. The same coefficient gives **0.0635722**, **0.0620896** and **0.000637895** radians at 54, 54.4 and 200 eV. The two contacts, their spatial profile and their phase are assumed. Frozen inputs include the ordinary hydrogen 1s state, Coulomb scattering, electron exchange, spin weights and the 1999 beam normalization. Testing the proposed fifth dimension requires an additional physical prediction. [Single-parameter protocol](orbital-protocol.txt) · [1999 apparatus and density calibration](../sources.md)

Allowing every digitized central ordinate to move by two pixels gives α₁₀₀ between **0.003124 and 0.012877**. The 20° prediction then spans **0.8811–1.0751**, crossing the lower scoring edge of 0.900. The 100° and 130° verdicts survive that sensitivity. The wider range using the plotted error caps is **−0.02753 to +0.05086 radians**. It protects three of the six ratios and none of the three newly recovered absolute readings across the whole range. We propagate the common normalization without an independence assumption. These ranges describe sensitivity, with no assigned confidence level. [Calibration roots](results.json) · [Every propagated interval](replay.json)

## Alternative returns and experimental controls

| 34-orbital mechanism | Summed excitation, out of 37 | Six ratios | Resolved orbital readings, out of 33 | Corrected photon readings, out of 24 |
| --- | ---: | ---: | ---: | ---: |
| Original common gain, median calibration | 21 | 6 | 30 | 21 |
| Common gain, solid-angle-weighted calibration | 21 | 4 | 28 | 21 |
| Constant rotation, solid-angle-weighted calibration | 19 | 4 | 27 | 21 |
| Rotation affine in transit time, two calibrations | 14 | 1 | 32 | 18 |
| Uniform ball with fitted radius, two calibrations | 25 | 6 | 32 | 18 |
| Existing 1s charge density, median calibration | 24 | 6 | 31 | 19 |
| 1s wavefunction to uniform state, median calibration | 25 | 6 | 33 | 19 |
| Published reference for each instrument | 24 | 6 | 30 | 20 |

The transit-time trial fitted the solid-angle sum and the 54.4 eV, 10° 2p count of 7.54 ± 0.71. Its signed 200 eV extrapolation lost all three ratios there. A uniform ball of fitted radius 1.43394 Bohr recovered the ratios and missed one reference-passing 2s reading. The charge-density trial removed this second calibration and reached 0.900414 at 20°. It missed the 10° method-2 2s and 20° 2p readings. Using the orbital instead of the density predicted the 10° 2p calibration candidate itself at **7.10638**. All trials and both 2s reductions are retained. The energy-dependent collision and the high-wave completion are common to these trials. [Initial protocol](protocol.txt) · [Two-anchor ball](compact-protocol.txt) · [Ground-state charge test](density-protocol.txt) · [Measurements and fit sensitivity](results.json)

Frost and Weigold measured the 2s/2p ratio with a theoretical normalization at 10°. At 20°, 100° and 130° the corresponding separated numbers in the 1990 tables sum to 1.040, 0.00597 and 0.00320. Those totals closely reproduce the earlier absolute readings. We retain the inferred ratio as a shape diagnostic and give it no additional absolute score. The Williams data are transcribed with both 2s methods and the single 2p series. The 54 eV summed table and 54.4 eV orbital table are evaluated at their respective published energies. [Frost and Weigold](https://doi.org/10.1103/PhysRevLett.45.247) · [Williams’s discussion of both techniques](https://www.publish.csiro.au/ph/pdf/p98023) · [Transcribed data](orbitals.csv)

## Reproduction

Run from the project root. The study and tests use the Python standard library. The figure uses Matplotlib.

```sh
python3 -S -m unittest simulator.test_collision_transfer simulator.test_collision_response simulator.test_collision_light
python3 -S -m quantum.electron_current.collision_light.response.channel_transfer.study build/hydrogen-channel-transfer/results.json
python3 -S -m simulator check --case hydrogen-orbital-return-excitation --json
python3 -S -m simulator check --case hydrogen-orbital-return-orbitals --json
python3 -S -m simulator check --case hydrogen-orbital-return-correlation --json
```

The measured photon failure exits with status 1. The summed fixture also requires every reading at each energy and records misses for both models. To verify the 198 preceding reports, save the full output of each preparation and run the verifier. Both measurement commands return 1 for the recorded discrepancies. [Full suite and parity commands](../../../../../repo/study-guide.md#running-the-checks) · [Seven registered reports](replay.json)

```sh
out=build/hydrogen-channel-transfer
mkdir -p "$out"
python3 -m unittest discover -s simulator -t . > "$out/unit.log" 2>&1
for prep in ideal stage-survival; do
    python3 -S -m simulator check --preparation "$prep" --json > "$out/check-$prep.json"
    python3 -S -m simulator parity --preparation "$prep" --json > "$out/parity-$prep.json"
done
python3 -S -m quantum.electron_current.collision_light.response.channel_transfer.replay "$out" "$out/replay.json"
```
