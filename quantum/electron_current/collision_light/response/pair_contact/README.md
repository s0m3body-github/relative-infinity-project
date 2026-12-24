# Can one local encounter repair the angular distribution of excited hydrogen?

The subsequent finite-separation test also includes the 28-angle historical repair and 21 measured magnetic population and coherence settings. [One encounter, its energy dependence and its directional limits](../separated_pair/README.md)

The revised 34-orbital atom predicts the amount of light in the later absolute experiment. It still sends too little excitation into specific directions. At 54.4 eV an electron scattered through 10° can leave the atom in its 2p state. The measured forward count requires at least 2.915 per steradian when divided by the largest total allowed by the optical experiment. The entire contact family reaches at most 2.772 per steradian. Multiplying the brightness at every angle by the same number cancels in this ratio. [Williams, Tables 1 and 2](https://doi.org/10.1088/0022-3700/14/7/014) · [James et al., absolute optical calibration](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.55.1069) · [Calculated bounds for all angles](data/repair.json)

## The measured repair and its limits

All predictions below use the same fitted strength. Angular cross sections are in Bohr²/sr and integrated cross sections in Bohr². Williams's quoted widths span two standard deviations. James gives an estimated 10% absolute normalization allowance.

| Measurement at 54.4 eV | Measured | Finite pair contact | Published reference |
| --- | ---: | ---: | ---: |
| Direct integrated 2p, James | 2.130 ± 0.213 | **2.30859** | 2.27193, interpolated Curtin CCC |
| Integrated 2p, Williams | 2.79 ± 0.24 | **2.30859** | 2.8526, Kingston et al. |
| 10° differential 2p | 7.54 ± 0.71 | **6.34072** | 6.97, coupled-channel optical calculation |
| 100° differential 2s + 2p | 0.00601 ± 0.00059 | **0.00419616** | 0.00553, coupled-channel optical calculation |
| 100° ratio 2s/2p | 1.78 ± 0.24 | **1.16936** | 1.73, Kingston et al. |

The old optical case gave 2.37372. The new calculation uses its original training data, criterion, oscillator-strength normalization, 54.4 eV measurement and standard interpolation. Its residual is +8.38%, against +6.66% for the reference. On the primary target the integrated prediction stays within 2.1503–2.3171 across the entire strength range. The same atom with the extra contact switched off gives 2.28441. This experiment therefore supports the revised atom while leaving the extra interaction undetermined. The twelve- and 36-orbital controls give 2.35848 and 2.38158 at the fitted strength, both above the optical allowance. At 200 eV the primary prediction is 1.39791, compared with the preferred optical fit of 1.28491. [Earlier optical protocol](../prompt_light/README.md) · [Optical report and signed calibrations](measurements.py) · [Input sensitivity and integrated curve](data/uncertainty.json)

At 100° the fitted sum is low by 0.001814 Bohr²/sr. The upper bound across all strengths is 0.004294, below the measured lower endpoint of 0.00542. The entire family also misses both original 2s determinations there. The 100° ratio alone admits some negative strengths. The reference columns in the table come from different calculations. At the same angle the optical calculation gives a ratio of 0.00252/0.00301 = 0.837, and Kingston gives a sum of 0.00698. Each misses the other observable's band. [Original count table](../angular_exchange/data/williams1981_counts.csv) · [Kingston values printed by Williams](../material_channels/data/williams1981_ratios.csv) · [Optical calculation, Tables VII and VIII](https://mst.elsevierpure.com/ws/portalfiles/portal/41567234/Coupled-Channel%20Optical%20Calculation%20of%20Electron-Hydrogen%20Scatteri.pdf#page=10)

Even the best 10° shape after an arbitrary positive uniform change in 2p intensity gives at most 6.494 Bohr²/sr if the optical total is respected. The measured lower endpoint is 6.83. The same gain test excludes 30°, 90° and 120°, where the published optical calculation also meets the angular reading, and 20°, where that reference misses. The same optical collision calculation that passes the forward count publishes an integrated 2p value of 0.815π = 2.5604 Bohr². Its own forward shape is 2.722/sr, also below 2.915. Thus the two separate reference successes have yet to demonstrate a single calculation that meets this combined test. [Gain-independent test](repair.py) · [Per-angle enclosures](data/repair.json) · [Bray et al., Table VIII](https://mst.elsevierpure.com/ws/portalfiles/portal/41567234/Coupled-Channel%20Optical%20Calculation%20of%20Electron-Hydrogen%20Scatteri.pdf#page=10)

## What the two experiments demand of the scale

Williams measured the summed electron intensity \(S\), the orbital ratio \(r=s/p\), and the normalized angular shape \(h=p/Q_{2p}\). The identity \(Q_{2p}=S/[(1+r)h]\) gives a necessary interval for the total at each angle. Intersecting the eleven printed intervals gives **2.49304–2.74110 Bohr²**. The lower limit comes from 10° and the upper from 20°. The separately measured Williams total overlaps this interval. The James upper limit of 2.343 falls below it. Holding both ratios fixed within their printed intervals would require at least a 6.02% downward change to the scale of the summed counts to reach the optical interval. Shared calibrations and unspecified covariances limit the statistical interpretation of this interval test. Williams independently raised the absolute normalization as a concern in section 4.2. The later correction to the angular photon correlations concerns a separate observable. [Williams, section 4.2 and corrigendum](https://doi.org/10.1088/0022-3700/14/7/014) · [Eleven input intervals and intersection](data/diagnostics34.json)

## A finite local law

The incoming electron and a bound electron can undergo an extra coherent interaction where their positions coincide. The spatial singlet can occupy that configuration. Antisymmetry gives the triplet zero amplitude there. For each total orbital angular momentum \(J\), build one radial vector for each open excited channel \(c=(a,j)\) from the atomic orbital \(u_a\), its angular momentum \(l_a\), and the projectile momentum \(k_c\). The radial quadrature weights are already in \(u_a\). The equal-direction angular coefficient is

\[
 A_c=\sqrt{\frac{(2l_a+1)(2j+1)}{4\pi(2J+1)}}\,
       \langle l_a0,j0|J0\rangle,\qquad
 v_c(r)=\sqrt{2}\,A_c\,u_a(r)\sqrt{k_c}\,j_j(k_c r).
\]

The finite matrix \(D_{cd}=\sum_r v_c(r)v_d(r)\) is positive semidefinite. Apply \(U_J=\exp(i\pi gD/\Lambda)\) to the raw outgoing singlet and the identity to the triplet and ground channel. The reciprocal extension \(U S U^T\) gives the same column for an incoming ground state. It preserves flux and the symmetry of a reciprocal scattering matrix. The largest eigenvalue on the primary 100 eV target fixes \(\Lambda=0.16924769\) across all energies and targets. This construction assumes free radial projectile waves for the added interaction, its excited-channel projection and \(-1\le g\le1\). The starting collision already uses Coulomb scattering, ordinary spin statistics and known isolated atomic states. [Frozen physical protocol](protocol.md) · [Contact and detector implementation](model.py) · [Construction of the initial atom](../spectral_target/README.md)

Twenty-five counts at 100 eV on the independent helium intensity scale fix \(g=0.345569\). The squared sum of side-specific bar residuals is 10.72294. Phase-derivative and Taylor remainder bounds enclose the minimum between sampled strengths. On the finer grid the objective lies between 10.722917 and 10.722938. Allowing each observed centre to shift by two native pixels, with its bar widths fixed, gives an outer strength interval of 0.1010–0.5450 and an integrated prediction of 2.2928–2.3155. With a full bar of input movement the integral remains within 2.2068–2.3171. These are conservative input boxes. [Khakoo et al., original mixed-beam calibration](https://doi.org/10.1103/PhysRevLett.82.3980) · [Fit and numerical objective](data/fit.json) · [Uncertainty propagation](uncertainty.py)

All 28 reserved 50 eV angular measurements pass on this target for every allowed strength. The original 50 eV protocol also requires an increasing-branch inverse for each of the 25 training counts. Nine central counts lie outside the reachable intensity even before selecting a branch. Its frozen historical gap therefore stays open. At the fitted strength all six original 1987 ratios and their three molecular reductions pass. The third shell retains all 20 readings at 54.4 eV, and covers 12 of 13 angles and all three totals at 19.6 eV. The JPL analyzer keeps the 50 eV success, loses the reciprocal law's 100 eV success at −2.117 plotted bars, and misses at 200 eV. The full angular detector and the strength expansion agree within \(7\times10^{-15}\) Bohr²/sr at the fitted value and the two limits for the checked settings. The largest flux defect across the archived pair-law calculations is \(1.1\times10^{-11}\). The continuum of collision states omitted by the finite targets still lacks a physical error bound. [Signed controls and numerical checks](replay.json) · [Earlier JPL and molecular controls](../spectral_target/README.md)

## An independent experiment at 16.5 eV

Williams used improved electron optics, a helium resonance calibration and coincidence detection of the scattered electron and Lyman-alpha photon. Figure 6 gives eight angles from 10° to 140° with both final orbitals resolved. All model strengths were fixed before this figure was extracted. With one displayed bar, the raw primary atom scores 13/16, the previously calibrated reciprocal law 14/16, the new contact 13/16, and the published Wang calculation 13/16. All four score 16/16 with two displayed bars. The three Wang misses are small, from 1.01 to 1.06 bars. The separately printed Scholz trace reaches 14 of 15 readable points within one bar. Its 10° 2s value cannot be read independently. [Williams, Fig. 6 and experimental method](https://www.publish.csiro.au/ph/pdf/p98023#page=10) · [Native pixel positions, bar ends and both traces](data/williams1998_fig6.csv)

![Signed angular residuals for both orbitals and the two published references](resolved-16.png)

The cleanest adverse finite reading is the 60° 2s minimum. The measured value is 0.00499 with a plotted interval of 0.00299–0.00699 Bohr²/sr. The finite rule gives 0.00167, Wang 0.00286 and the central Scholz trace 0.00308. The finite deficit persists across the three-pixel allowance on the experimental marks. At 100° the small nominal finite 2s miss is sensitive to digitization. The displayed square and triangle centres, both bar tips, bracketing curve positions and the two slightly tilted axes are recorded. The plotted bars are used as supplied. The independent 96-to-112 angular-cut change across all three targets at this energy is below \(2.1\times10^{-10}\) Bohr²/sr for the fitted pair. [Figure reduction](figure.py) · [Detector and angular-cut checks](low_energy.py) · [Per-point residuals and extraction sensitivities](replay.json)

## What a repair must change

Allow an arbitrary complex amplitude \(z\) in one outgoing singlet 2s partial wave. Its change at angle \(\theta\) is \(zP_J(\cos\theta)\). For fixed triplet and 2p intensity, each sum or ratio restricts \(z\) to an annulus in the complex plane. At 100° alone an isotropic change can meet both bands. Across the four reference-passing sums and ten reference-passing ratios, every individual \(J=0,\ldots,112\) is excluded on the raw, reciprocal and pair-contact primary atoms. Each exclusion has either a fixed inconsistent reading at a node or two disjoint annuli. This diagnostic even grants unrestricted amplitude. A physical collision would also have to conserve flux. [Angular feasibility calculation](physics.py) · [Witnesses and exclusions by angular momentum](data/repair.json)

The next collision calculation should predict how 2p strength moves between angles while conserving the integrated signal. An independently specified interaction at finite electron separation can couple more than one angular wave and has a triplet contribution away from coincidence. The 10° forward count and the 100° 2s sum should be scored together. Keep the 60° low-energy minimum and the JPL 100 eV polarization as controls. An independent absolute normalization would also help distinguish a shape error from the disagreement between experimental scales.

## Reproduction

Run from the project root. The standard-library replay uses the archived numerical readouts. Both full measurement and parity commands return 1 when scored discrepancies are present.

~~~sh
python3 -S -m unittest simulator.test_pair_contact simulator.test_spectral_target
python3 -S -m simulator check --case hydrogen-pair-optical-scale --json
python3 -S -m simulator check --case hydrogen-pair-resolved-16 --json
python3 -S -m simulator parity --preparation ideal --json
python3 -S -m simulator parity --preparation stage-survival --json
~~~

For the finite collision, use the NumPy/SciPy environment from the preceding study. The seven higher-energy incident columns use its unchanged settings. The 16.5 eV calculation adds 113 sectors at each of three target sizes. Use one BLAS thread per worker or allow extra memory for concurrent large solves. Both optical predictions and all angular integrations use the same complete collision columns. [Earlier grids, shell choices and reproduction](../spectral_target/README.md)

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=build/hydrogen-collision-response/env/bin/python
package=quantum.electron_current.collision_light.response.pair_contact
baseline=quantum.electron_current.collision_light.response.spectral_target
work=build/hydrogen-pair-contact
"$py" -m "$package.fit"
for n in 12 34; do "$py" -m "$package.solve" "$n" 54.4 19.6 50 54 55 100 200; done
"$py" -m "$package.solve" 36 54.4 19.6
for n in 12 34 36; do
    "$py" -m "$baseline.solve" "$n" 16.5 --directory "$work/collision" --workers 2
done
"$py" -m "$package.low_energy" 12 34 36
"$py" -m "$package.diagnostics"
"$py" -m "$package.uncertainty"
"$py" -m "$package.repair"
~~~

The full audit reads the two measurement and parity JSON files, the test logs and the 16.5 eV incident columns in the work directory. It verifies all 254 preceding reports against the archived hashes and writes the signed control tables. The current suite has 256 registered comparisons. The primary reference passes 162. Hajduch passes 129 directly and has a verified same-protocol successor for 25 more. Eight full cases remain open. [Full replay and input hashes](replay.json) · [Project priority register](../../../../../synthesis/counterexamples/README.md#first-priority-for-research)

~~~sh
for prep in ideal stage-survival; do
    python3 -S -m simulator check --preparation "$prep" --json > "$work/check-$prep.json" || test $? -eq 1
    python3 -S -m simulator parity --preparation "$prep" --json > "$work/parity-$prep.json" || test $? -eq 1
done
python3 -m unittest discover -s simulator -t . > "$work/unit.log" 2>&1
python3 -S -m unittest simulator.test_pair_contact simulator.test_spectral_target \
    simulator.test_material_channels simulator.test_angular_exchange simulator.test_collision_transfer \
    simulator.test_collision_response simulator.test_collision_light simulator.test_orbital_mixing \
    simulator.test_prompt_light > "$work/hydrogen-tests.log" 2>&1
python3 -S -m "$package.replay" --work "$work" --out "$work/replay.json"
~~~
