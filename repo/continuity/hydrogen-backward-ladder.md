# What changes the hydrogen 140° orbital ratio?

The 128 direct checks of the two frozen joint-beam witnesses completed on Brain. At 54.4 eV the printed 140° interval for 2s/2p is 1.92–2.42. Enlarging the 34-orbital target by six g and six h states lowers the calculated ratio with either witness. In the 1,690-checkpoint D1 snapshot all 221 joint-beam fits lay below this interval on the angular extension. Both frozen witnesses still reproduce all 28 readings at 50 eV on each of the four larger targets. These atom representations share the measured data. [Prior snapshot and fixed coefficients](hydrogen-energy-transfer.md) · [34-orbital direct detector](https://scheduler.invalid/api/runs/c2abf7295daf43e59a66d5a4f738ffa7/evidence) · [Angular extension](https://scheduler.invalid/api/runs/dcad171687e04b88a492225d4967cf72/evidence)

| Constant-strength witness at 140° | 2s yield (Bohr²/sr) | 2p yield (Bohr²/sr) | Ratio |
| --- | ---: | ---: | ---: |
| 34 orbitals | 0.004460 | 0.002144 | 2.080 |
| Angular extension | 0.003597 | 0.002573 | 1.398 |

The smaller numerator and larger denominator both matter. The largest signed contribution to each change comes from the fitted J = 1 correction, mainly in the singlet spin channel. Including both spins, this correction accounts for −0.000638 Bohr²/sr in 2s and +0.000349 in 2p. The speed-scaled witness gives the same signs and ordering. The calculation splits the yield difference into the unperturbed amplitude and the fitted J = 0, 1 and 2 corrections. For each channel the signed contribution of a term is the real part of its amplitude change times the conjugate of the sum of the two total amplitudes. Amplitudes include the square root of the outgoing speed factor. Contributions sum to the complete yield change, including interference. This accounting depends on the chosen amplitude decomposition. [Signed contributions and endpoint replays](hydrogen-backward-ladder-runs.json) · [Reproduction](../../rip_queue/backward_yields.py)

## How much can one coefficient do?

Removing just the fitted singlet P correction takes the 34-orbital and extended ratios to 0.381 and 0.339 for the constant-strength witness. Removing just the singlet D correction takes them to 3.646 and 3.169. A continuous change can therefore recover the extended 140° ratio along the D direction in isolation. For the constant-strength witness it first reaches a passing positive change near 0.000250 Hartree, while the combined 34- and 36-orbital controls permit a positive change of only about 0.00000530 Hartree. The negative passing interval is also disjoint from the control interval. [Numerical intervals](hydrogen-backward-ladder-runs.json)

For each energy law, we varied four rank-one singlet P interactions (inner state, outer state, normalized sum and normalized difference) and the singlet D interaction. All other coefficients were frozen. The scan allowed individual matrix coefficients up to 8 Hartree at the reference energy. For a rank-one change, the determinant is linear in its strength. Multiplying each absolute yield by the squared magnitude of this determinant gives a quadratic. We found band crossings numerically, checked the polynomial reconstruction against the production detector and replayed the midpoints of passing intervals. None of the ten one-direction profiles gave an overlapping interval for the extended 140° reading and the 72 original comparisons across the two training targets. Other coordinated changes remain open. [Profile code](../../rip_queue/backward_profile.py)

## Running experiments

**Brain** is solving both 50 and 54.4 eV at seven target sizes. Starting with the archived 34 orbitals, it takes 2, 4 and 6 g states, then retains all six g states and takes 2, 4 and 6 h states. The two witnesses keep their coefficients. Each target includes total collision angular momenta through J = 112. Detector reductions record the unperturbed atom, the complete fit and the results of switching off the singlet P, triplet P or singlet D correction separately. Removing one independent spin correction restores the unperturbed outgoing columns of that spin at that J. The endpoint controls compare all measured rows with the earlier independent direct detectors. The suite contains 254 jobs including two automatic summaries. [54.4 eV summary](https://scheduler.invalid/api/runs/7ce5381b00ee4c3aa7f5439e014349a0) · [50 eV summary](https://scheduler.invalid/api/runs/3d860c91f07740899a266613de17f8eb)

**D2** is running 1,728 restartable searches with constant or speed-scaled strengths and coefficient caps of 2 or 8 Hartree. The joint fit requires the eight Williams readings and all 28 excitation measurements to pass on 34, 36, angular and radial targets simultaneously. Two other selections reserve the entire angular or radial target and freeze their coefficients before scoring that representation. The initial two-beam witnesses came from the 34- and 36-orbital calibrations. All measurements were public when these tests were designed. Each finalist is scored on all 27 previous detector packets. D1 continues the earlier independent three-beam study. [Launch receipts](hydrogen-backward-ladder-runs.json) · [Live dashboard](https://scheduler.invalid/#hosts)

For reproduction, run the two diagnostics from the project root using the pinned numerical environment and the verified satellite inputs.

```sh
python -m rip_queue.backward_yields
python -m rip_queue.backward_profile
python -m unittest rip_queue.test_backward_ladder rip_queue.test_shape_beams
bash ansible/satellite-hydrogen.sh backward-status brain-d2
```

## 10 December results and the absolute backward yields

D2 finished all 1,728 searches. Its best constant-strength fit uses one set of eleven coefficients for the 34-orbital, 36-orbital, angular and radial targets. It passes the eight selected Williams readings at 54.4 eV and all 28 absolute excitation readings at 50 eV on **each** target. The worst of those 144 comparisons has signed residual −0.99784 in units of its applicable experimental width. The four targets repeat the same 36 measurements. With the angular target withheld during fitting, the constant and speed-scaled winners predict 140° ratios of 1.484 and 1.510 on it. The measured interval is 1.92–2.42. [Frozen constant coefficients](../../rip_queue/backward_joint_witness.json) · [Both host summaries, signed inputs and run IDs](hydrogen-absolute-yields-runs.json)

| 54.4 eV comparison | 34 orbitals | 36 orbitals | Angular extension | Radial extension | Experimental interval |
| --- | ---: | ---: | ---: | ---: | ---: |
| 140° 2s/2p | 2.405 | 1.938 | 1.933 | 2.065 | 1.92–2.42 |
| 140° 2s yield | 0.004291 | 0.005036 | 0.003736 | 0.004056 | 0.00131–0.00305 (method 1), 0.00137–0.00311 (method 2) |
| 140° 2p yield | 0.001784 | 0.002599 | 0.001933 | 0.001964 | 0.00075–0.00131 |
| 140° 2p divided by 90° 2p | 0.579 | 0.717 | 0.644 | 0.626 | 0.182–0.437 from the two printed bands |
| Passes among 38 readings whose reference passes | 28 | 25 | 27 | 28 | 38 reference passes |

Absolute yields are in Bohr²/sr. The last ratio of 2p yields tests angular shape using the 90° band of 0.00300–0.00412. Divide the lower 140° endpoint by the upper 90° endpoint, and the upper 140° endpoint by the lower 90° endpoint. This encloses every ratio compatible with both printed intervals, without a covariance assumption or a new confidence-level claim. The tabulated reference gives 0.000957 / 0.00409 = 0.234. A common multiplicative gain cancels. All four fitted targets put too much 2p excitation into the backward direction relative to 90°. The two 2s reductions and the ratio share detector data. [Original protocol and alternate reductions](../../quantum/electron_current/collision_light/response/angular_exchange/README.md)

D1 finished 2,304 searches. Requiring the eight and the 28 readings on the two training targets again succeeds. When the 30 reference-passing 16.5 eV controls are added to that objective, the best worst residuals are 1.337 and 1.242 widths for the constant and speed-scaled laws. These are finite searches. In a separate storage check the 18 additional five-angle shards yielded no training score at or below one. The closest spin-node result was 1.00000027.

Brain’s earlier, frozen D1 constant-strength fit gives a 140° ratio of 2.080 on 34 orbitals. With the first two, four and six g states included, the ratios are 1.438, 1.177 and 1.299. Adding the first two h states gives 1.373. The loss is already present at the first g extension. These are results for the earlier coefficients. [First g-state pair](https://scheduler.invalid/api/runs/78d1efc731b145259ff995c89529d213/evidence) · [First h-state pair](https://scheduler.invalid/api/runs/aa792222d4f241d49e4800d39acc280c/evidence)

Brain accepted 17 direct replays with the D2 coefficients fixed. Each solves the three changed partial waves and uses the archived higher waves through J = 112. The readouts check the complete outgoing open channels against the matrix calculation, report both 2s reductions and preserve every measured row. The additional 16.5, 30 and 100 eV comparisons test energy transfer. D1 is running 576 searches that require both 140° 2s reductions, 2p and the summed yield alongside the prior eight and 28 readings on all four targets. D2 is running 576 searches from the 100 eV calibration, with all 54.4 eV measurements at 140° withheld. Its winners are chosen on the other seven readings and the 28 at 50 eV before the held detector is scored. This is a retrospective test with already published data. [Launch receipts](hydrogen-absolute-yields-runs.json) · [34-orbital direct replay](https://scheduler.invalid/api/runs/e6f9296d27184499820b98ce11fb876e)

The first completed direct replay used the 12-orbital control, which was outside D2's four-target fit. It passes 8/8 selected readings, gives 2.254 for the 140° orbital ratio, and predicts a 2p yield of 0.002369 against the upper endpoint 0.001310. The maximum absolute detector difference between the two numerical methods was 1.46 × 10⁻¹¹ or less. This reproduces the excess backward 2p yield on a fifth representation of the same experiment. [Direct detector evidence](https://scheduler.invalid/api/runs/bba92f9b8632472f995b9fe9dec0d86d/evidence)

## Fitting the absolute yields and withholding the backward angle

D1 completed 576 searches requiring the eight selected Williams readings, four additional absolute entries at 140°, and all 28 excitation readings at 50 eV. D2 completed 576 searches with every 54.4 eV reading at 140° withheld. Both used the same detector manifest and four target representations. The 160 comparisons on D1 repeat 40 measurement entries. The two 2s reductions share observations. The errors and standards follow the original protocols. [Protocols and data](../../quantum/electron_current/collision_light/response/angular_exchange/README.md) · [Search receipts and signed scores](hydrogen-absolute-yields-runs.json)

D1's best speed-scaled candidate initially passed 157/160. Its three misses were the 20° method-2 2s yield on 34 orbitals, the 60° orbital ratio on the angular extension and the 90° 2p yield on the radial extension. They were 1.02830, 1.02655 and 1.02567 printed widths below their central values. We refined the same eleven coefficients within their original ±2 Hartree bounds by minimizing the largest absolute signed residual. Each iteration proposed a step using a linearized detector and accepted it only when the nonlinear maximum improved. All energies use the same coefficient vector multiplied by the square root of the beam energy divided by 54.4 eV. The largest residual after 120 iterations is +0.982588 widths at 100° on 36 orbitals. The constant-strength finalist still misses with a worst residual of 1.54169 widths after the same refinement. These are finite searches. [Frozen speed-scaled coefficients](../../rip_queue/refined_absolute_witness.json)

| Target | 140° 2s yield | 140° 2p yield | 140° 2s/2p | 2p yield at 140° divided by 90° | All reference-passing 54.4 eV rows |
| --- | ---: | ---: | ---: | ---: | ---: |
| 34 orbitals | 0.002173 | 0.001129 | 1.924 | 0.356 | 30/38 |
| 36 orbitals | 0.002360 | 0.001079 | 2.186 | 0.312 | 29/38 |
| Angular extension | 0.002543 | 0.001246 | 2.041 | 0.401 | 30/38 |
| Radial extension | 0.001867 | 0.000928 | 2.011 | 0.308 | 29/38 |

The yields are in Bohr²/sr. All four targets meet both 2s reductions, the 2p band, the 140° summed yield and orbital ratio, and the 28 absolute comparisons at 50 eV. The shared backward-to-sideways 2p bound is 0.182–0.437. Reading the frozen coefficients through the separate full-detector scoring path reproduced every fitted signed width within 7 × 10⁻¹¹. The unfitted 12-orbital control gives a 140° ratio of 1.294 and a 2p yield of 0.001982. At 16.5 eV the two targets retain 23/30 and 21/30 readings whose references pass. The 100 eV 34- and 36-orbital calculations each retain all 23 reference-passing readings.

D2 selected its coefficients from the other seven Williams readings and the 28 at 50 eV on each target, starting from the 100 eV calibration. Scoring every saved finalist whose training residuals stayed inside every band gave 31 qualifiers for constant strength and 28 for speed scaling. Across all four targets their 140° ratios run from 0.104 to 0.581. Every one lies below the 1.92 lower endpoint. This is a retrospective withheld-angle test. It scores the saved finalists and leaves open the behavior of other admissible coefficient sets. The fit demonstrates that the model can realize the backward signal. Predicting which coefficients to use remains a physical question.

The 17 direct replays of the **earlier** four-target constant-strength fit are complete. They reproduce the detector predictions to within 1.3 × 10⁻¹⁰ in absolute detector units and confirm its excess backward yield. The seven-target 54.4 eV ladder used the still earlier two-target fits. For the constant-strength fit its 140° ratios across the sequence were 2.080, 1.438, 1.177, 1.299, 1.373, 1.325 and 1.398. The discrepancy begins with the first two added g orbitals. [Completed seven-target calculation](https://scheduler.invalid/api/runs/7ce5381b00ee4c3aa7f5439e014349a0/evidence)

A separate 17-run series now tests the refined speed-scaled coefficients by solving the S, P and D partial waves directly and reconstructing the detector with the archived higher waves through J = 112. Each replay scores the full same-energy table as well as the selected entries. The next physical discrimination is whether an independently calibrated interaction between spin and orbital channels selects the backward redistribution without using that angle to set its coefficients. [34-orbital direct replay](https://scheduler.invalid/api/runs/740934c1f3fb4c0783285846a76a4c0f) · [Angular extension](https://scheduler.invalid/api/runs/3598d6705f24418c8d78f3bb99095a86) · [All 17 job IDs](hydrogen-absolute-yields-runs.json)

The first refined direct replay finished on the unfitted 12-orbital control. It reproduces the adverse backward ratio of 1.294, passes seven of the twelve selected 54.4 eV readings and agrees with the matrix detector to 4.12 × 10⁻⁹ or better in absolute detector units. [12-orbital direct evidence](https://scheduler.invalid/api/runs/33e60105fec14d5fa47d2011dc33da4f/evidence)

## Can other measurements select the backward redistribution?

Twelve of the seventeen refined direct replays had finished by 02:40 UTC on 10 December. At 54.4 eV the 34-orbital, 36-orbital and radially extended calculations each reproduce all twelve selected measurements. Across the complete set of 38 readings whose standard reference passes, their counts are 30, 29 and 29. [34 orbitals](https://scheduler.invalid/api/runs/740934c1f3fb4c0783285846a76a4c0f/evidence) · [36 orbitals](https://scheduler.invalid/api/runs/e49f4a5034b14c63a0085418fd5447ed/evidence) · [Radial extension](https://scheduler.invalid/api/runs/d5f66f8410b543f4bab67606b19455de/evidence)

The shared queue now fits five alternatives with **every 54.4 eV reading at 140° withheld**. Allow only the singlet P coefficients to change, only triplet P, singlet P and singlet D, every coefficient except singlet P, or all eleven. Frozen spectator coefficients come from the archived 100 eV calibration. Each family is repeated with two target selections, two energy laws, two coefficient limits and four selections of training data. The four selections ask whether the yields at other angles, the polarization and coherence at other angles, their combination with 16.5 eV, or data taken entirely at other energies can determine the backward signal. All include the 50 and 100 eV controls. The 12-orbital calculation is always outside training. [Selection rules and detector](../../rip_queue/withheld_wave.py) · [Detector manifest](../../rip_queue/datasets/hydrogen-detectors.sha256)

All 160 pilot jobs completed. For each training selection the table gives the smallest maximum residual over its 40 configurations, measured in the applicable experimental half-width. A value at or below one is required before crediting a withheld forecast. These are attained scores from a finite search.

| Training selection | Best pilot residual | 140° 2s/2p on 34 orbitals from that pilot |
| --- | ---: | ---: |
| Yields at other angles | 4.528 | [1.192](https://scheduler.invalid/api/runs/acb740638deb49fda979e14d6a0cbb9c/evidence) |
| Polarization and coherence at other angles | 3.311 | [0.651](https://scheduler.invalid/api/runs/828f142d13344b69a9cc027909a09d3c/evidence) |
| Joint selection | 4.486 | [0.801](https://scheduler.invalid/api/runs/9cc1ac9e283f46c1bd7948012592f728/evidence) |
| Other energies only | 1.379 | [1.515](https://scheduler.invalid/api/runs/e2d9b64ff2734e2da894a1285891c044/evidence) |

The measured 140° ratio interval is 1.92–2.42. For each configuration the full-size jobs consider 16,777,216 coefficient proposals per job. The reduction selects its winner using training residuals alone and retains the signed held readings, both 2s reductions, the 2p yield, the sum, the ratio and the counts for the standard reference. The four target representations share the same measurements. This is a retrospective forecast protocol.

Brain runs the replenishment service independently of the laptop. It admits fresh scrambles through 11 December 2026 at 02:34:01 UTC and closes each configuration with a dependent scoring job. The three- and four-coefficient controls close first. The eight- and eleven-coefficient searches receive the remaining budget. The numerical revision is `f8b052e13d2dbc5ff51bb688545c024c16784aba`. The service records its restart state and final summary IDs under `/var/lib/rip/queue/campaigns/withheld-wave-f8b052e13d2dbc5ff51bb688545c024c16784aba` on Brain. [Replenishment and scoring rules](../../rip_queue/submit_withheld_wave.py) · [Live shared queue](https://scheduler.invalid/?view=queue#queue)

## Returning through the first two g orbitals

The first comparison reconstructs the earlier nested-target calculations from 26 completed runs. It keeps the g-extended higher waves through J = 112 in each row. At 54.4 eV the change from 34 orbitals to 34 plus two g orbitals in the three lowest partial waves matters strongly for the older constant-strength fit. Adding the corresponding complex outgoing-column change from 50 eV gives a very different result from solving at 54.4 eV. The low-wave transport is an approximation to visible amplitudes. Both energies contributed to the older coefficient selection. [Archived input hashes, scores and queue IDs](hydrogen-g-return-runs.json)

| Older constant interaction at 54.4 eV | 140° 2s/2p | 140° 2s yield | 140° 2p yield | Same-protocol hydrogen rows passed among the 38 reference passes |
| --- | ---: | ---: | ---: | ---: |
| Native g-extended solution | 1.438 | 0.003675 | 0.002556 | 26 |
| Use 34-orbital low waves | 2.101 | 0.004526 | 0.002154 | 27 |
| Transfer the low-wave change from 50 eV | 2.154 | 0.004584 | 0.002128 | 27 |
| Experimental interval | 1.92–2.42 | 0.00131–0.00305 or 0.00137–0.00311 | 0.00075–0.00131 | |

The yields are in Bohr²/sr. The 50 eV correction lifts the ratio by 0.052 relative to the unchanged low waves. The native correction lowers it by 0.664. The transferred 2p yield exceeds the printed upper endpoint by 62%. This checks how a correction travels between energies and also shows how an acceptable ratio can conceal two excessive yields.

At 140° the native solution minus the 50 eV transfer changes the older constant interaction's 2s yield by −0.00090938 and its 2p yield by +0.00042741 Bohr²/sr. The singlet P wave contributes −0.00068678 and +0.00032456 respectively, about 76% of each signed difference. The speed-scaled interaction gives the same signs and approximately 75% and 74%. For this partition, each sector contributes the real part of its amplitude change times the conjugate of the sum of the two complete endpoint amplitudes, with the original spin and outgoing speed weights. The sectors sum to the complete yield change, including interference. The JSON also retains the independent triplet, S- and D-wave contributions and the 90° control. [All signed terms](hydrogen-g-return-runs.json) · [Interference identity in code](../../rip_queue/backward_yields.py)

A separate readout uses all 27 direct polarimeter entries from the deuterium beam at nine angles. It applies the published geometry and post-collision mapping to the fixed-nucleus electronic prediction and to the digitized 70-state conventional reference. It scores the three signed raw components separately at two quoted errors. This assumes the fixed-nucleus electronic scattering amplitudes transfer to deuterium. At 15° the measured circular component is −0.191 ± 0.044, the native older constant interaction gives −0.288, and the reference gives −0.235. The bare Coulomb calculation passes all 16 raw entries whose reference passes. Both older fitted interactions pass 14. At 25° the conventional reference also misses, so this angle has lower priority for parity. The direct and corrected values share the same counts. [Published polarimeter data](https://mural.maynoothuniversity.ie/id/eprint/9790/1/MC-Direct-Measurement-2004.pdf) · [Raw-detector mapping](../../quantum/electron_current/collision_light/records.py)

The new jobs separate the g-target channels from the other channels in the complex symmetric, outgoing collision equation. Exterior radial nodes have already been eliminated. With retained block A, g block D, coupling B and sources p and q, the retained equation uses A − BD⁻¹Bᵀ and p − BD⁻¹q. The calculation recovers the eliminated wave and verifies every incident or probe solution against an unpartitioned solve. The saved diagnostics include the flux leaving through open g channels in each spin, the norm of the returned source on the retained channels and the outgoing visible amplitudes. These stationary calculations measure no elapsed dwell time.

At 16.5, 30, 50, 54.4 and 100 eV the jobs compare native solutions and several finite approximations. They transfer either the outgoing column change, the change in the projected pair Green matrix, or the changes in that matrix and the entrance and exit factors together. The latter two solve the pair interaction after the transfer. Each approximation uses its own single-energy or linearly interpolated source, chosen in advance. The 54.4 eV run uses 50 eV alone or 50 and 100 eV. Every other target energy excludes 54.4 eV from its donors. All comparisons retain native higher waves at the target energy. Complete flux checks apply to native solves. Transport of selected amplitudes alone supplies no full flux certificate. The tested interactions are the bare Coulomb calculation, the frozen 100 eV calibration and the older constant-strength fit. Only the first two are independent of the Williams 140° calibration. [Calculation and frozen energy choices](../../rip_queue/g_return.py) · [Five-energy summary job](https://scheduler.invalid/api/runs/dc4ad65da6ba45bda9f8ace7259a6487) · [54.4 eV job](https://scheduler.invalid/api/runs/b7e9435b27204534a2d4b2c259ba7ec4)

The shared queue accepted 15 low-wave elimination jobs, 42 additional higher-wave jobs, six detector scores, one comparison across energies and four full measurement and parity replays. The 50 and 54.4 eV higher waves come from previous runs. To reproduce the submission from this checkout, use the numerical Python environment and run the following command. Repeating it reuses the same queue IDs.

```sh
python -m rip_queue.submit_g_return e964a45e8a1154571684ba2686cddb02ed7a77c2
```

The first submission exposed a serialization defect after the low-wave calculations had completed. NumPy integer values reached the evidence writer. The numerical calculation itself had passed its internal checks. The corrected revision converts numerical scalars and arrays at the evidence boundary and was tested with the project regression suite. A fresh 68-job submission uses revision `db8b43fd0e2889edb40d746ace80bd8c31748dad`. Its low-wave jobs and dependent scores are separate from the failed requests.

The prepared follow-up treats the added g orbitals as a temporary memory channel. Its three stationary response functions use the other four beam energies to predict 54.4 eV. D1 and D2 reproduced this experiment separately while Brain was unavailable. [Phase-memory code](../../rip_queue/phase_memory.py) · [Original submission script](../../rip_queue/submit_phase_memory.py)

## 12 December 2026. A forward constraint on every low-wave repair

The strongest obstruction is already present without the backward angle. At 54.4 eV the measured 10° total is **7.92 ± 0.57** Bohr²/sr at the original printed two-standard-deviation width. The optical reference gives 7.408. Even allowing every complex outgoing 2s and 2p amplitude through J = 2 to change independently in each spin, keeping eleven other readings within their bands forces that total **below 7.30**. The result holds separately on 12, 34, 36, 34 plus two g orbitals, the angular extension and the radial extension.

The check uses nominal detector directions, the original Born completion and each target's fixed J = 3–112 waves. It allows arbitrary strength, energy dependence and phase in the changed waves. It even removes flux and reciprocity restrictions on those changes. It assumes the same orbital amplitudes feed the electron and photon detectors. A changed higher-wave calculation or a different detector model would require its own test. The result places no general exclusion on Hajduch's physical proposal.

### How to check the bound

Let S and P be the differential 2s and 2p yields, Q = S + P and P₀ the magnetic-zero part of P. The following table lists nonnegative quantities required for a fit. The same integer multipliers work for all six targets. Ratio cuts are multiplied through by P. A zero P cannot supply the measured ratio.

| Angle | Required nonnegative quantity | Weight |
|---:|---|---:|
| 20° | 0.133 − S, method 2 | 35 |
| 20° | 0.250 P − P₀ | 143 |
| 30° | 0.296 P − S | 4 |
| 40° | P₀ − 0.761 P | 510 |
| 40° | 0.464 P − S | 68 |
| 70° | S − 1.04 P | 163 |
| 80° | 0.0118 − Q | 206 |
| 90° | 1.71 P − S | 41 |
| 100° | Q − 0.00542 | 97 |
| 120° | 0.00195 − P | 282 |
| 120° | 2.28 P − S | 27 |
| 10° | Q − 7.30, weaker than the measured lower edge | 27 |

At each detector the wave is the saved amplitude plus a linear combination of the allowed angular harmonics. The vector of coefficients starts with 1 for the saved amplitude. Each yield is a quadratic form in that vector. The weighted sum is strictly negative for every nonzero vector, contradicting simultaneous nonnegativity. A semidefinite search on the 36-orbital target suggested the weights. A separate verifier reconstructs the count forms with rational arithmetic from the finite detector values, subtracts a row-sum allowance for integer rounding and checks all leading minors of the negated matrix. The sign survives a complex baseline error of at most 10⁻⁵ per spin, direction and detected amplitude. This is a conditional allowance, independent of any claim about convergence to the physical atom. The verifier uses the archived angular columns and speeds as given.

The CCO, Kingston and PECS entries pass their respective controls. They are distinct reference calculations. The eleven inequalities omit both 15° and 140°, including the sensitive 15° reference near the edge of its digitization. The count reductions and ratios share data. No statistical independence or joint confidence level is assumed. The reference protocols are recorded with the [Williams counts and photons](../../quantum/electron_current/collision_light/response/angular_exchange/README.md#what-williams-actually-reported) and [ratio table](../../quantum/electron_current/collision_light/response/material_channels/data/williams1981_ratios.csv).

Allowing J = 3 as well gives a second exclusion on the 34, g-extended, radial and angular targets using the wider 15°–140° control range and a 10⁻⁷ amplitude allowance. Those certificates do use the sensitive population measurement. On the 36-orbital control a free fit through J = 3 works. On the 12-orbital control this test is inconclusive. In 4,480 searches across the original five targets each has a free solution through J = 4 for the 38 reference-passing Williams entries. Adding J = 8 alone to J = 0–2 also works on each. These are separate fits per target. The data do not identify one unique wave.

[Integer verification and angular basis](../../rip_queue/return_bounds.py) · [Free-wave fits](../../rip_queue/angular_reach.py) · [Detector values, signed scores and all certificates](hydrogen-angular-reach.json)

## Testing flux-preserving changes to the higher waves

In the next trial a region exchanges the outgoing excitation with its surroundings through a phase shift. It changes how different angular momenta interfere at the detector. It keeps the probability in each excited exit, spin and J fixed. The proposed reciprocal completion is D S D on the full flux-normalized collision matrix, with diagonal unitary D equal to identity on the incident, elastic and all unmodified exits. This preserves unitarity and transpose symmetry whenever the original matrix has them. For the incident column it multiplies just the excited complex amplitudes by unit phases. The Born subtraction and tail remain fixed. This is a stationary construction. The calculations supply neither a microscopic phase law nor an elapsed time.

For J from 0 to L the fitted phase in each group is a sum of sine terms with arguments nπ(J+1)/(L+2), starting at n = 1. It is zero beyond L. The four-group profile separates spin and final orbital. The six-group profile also separates the two 2p projectile branches. The constant law keeps that profile at every energy. The impact law multiplies J+1 by √(54.4/E) with zero outside its support. The transit version also multiplies phase by the same factor. All energies are in eV. The three broad profiles start from bare Coulomb waves. The separately calibrated 100 eV interaction is retained in the low-wave comparisons.

The 54.4 eV calibration scores 38 of the 69 Williams entries and 16 of the 27 raw polarimeter components for which the corresponding reference passes. The electronic transfer to the deuterium beam is conditional on the fixed-nucleus approximation. Both detector reductions, the signed components and the other readings remain in the replay. The tables count comparisons, including correlated entries and repeated targets. They do not count independent observations.

### What the two end angles tell us

On the g-extended atom alone, a four-group profile with three coefficients per group through J = 40 can match all 54 controls plus the 140° total. This last total lies outside the reference's band and was added as a separate diagnostic. The fit gives Q(10°) = 7.35844 and S/P(140°) = 1.94453. It passes 53/69 Williams entries and 17/27 raw polarimeter entries overall. Applying the same phases to the original 12-, 34- and 36-orbital targets at 50 eV retains only 8 of 28 measurements on each.

Each row below represents 756 searches with the stated angles withheld from both detectors. All measurements were public when the tests were designed.

| Withheld at 54.4 eV | Inside every training band | Also inside every withheld reference-passing band |
|---|---:|---:|
| 10° and 140° | 455 | 0 |
| 10° alone | 450 | 0 |
| 140° alone | 271 | 155 |

All 455 dual holdouts undershoot Q(10°), with a maximum of 7.33717. Of these, 219 recover the 140° ratio. Among the 271 backward-only qualifiers the smallest qualifying profile with least phase norm gives 1.90595, below 1.92. The counts measure the behavior of this search and its choices of starting points. They give no probabilities for the underlying theory.

### One phase profile on more than one beam

D1 and D2 tried 864 fits including 140° and 864 withholding that angle on all targets. At 54.4 eV the fits share one phase profile across the 34-, 36- and g-extended targets. At 50 eV they use the 28 counts each on 34 and 36. The 12-orbital atom and the newly calculated g-extended 50 eV wave are external checks.

Of the 67 qualifying fits without 140°, nine also recover the four reference-passing entries there on all three training targets. The smallest maximum training residual selects a 96-coefficient, six-group constant profile through J = 40. The table gives its direct predictions with all 140° observations withheld, including the separately scored total.

| Target | 2s | 2p | Total | 2s/2p | Reference-passing Williams | Raw polarization | 50 eV |
|---|---:|---:|---:|---:|---:|---:|---:|
| 34 | 0.0019175 | 0.0008301 | 0.0027476 | 2.310 | 38/38 | 16/16 | 28/28 |
| 36 | 0.0018427 | 0.0008680 | 0.0027107 | 2.123 | 38/38 | 16/16 | 28/28 |
| 34 plus two g orbitals | 0.0019485 | 0.0008267 | 0.0027752 | 2.357 | 38/38 | 16/16 | 26/28 |
| 12 control | 0.0018977 | 0.0008719 | 0.0027696 | 2.177 | 36/38 | 16/16 | 20/28 |

On the three calibration targets the profile passes 54/69 Williams entries and 18/27 raw polarimeter entries overall. The 96 coefficients exceed the 78 distinct training entries before shared counts are considered. Many trials approach the same 0.98-width stopping threshold. The ranking is sensitive to small numerical changes. A second search dropped high harmonics or small coefficients and refitted the remaining terms using only the training rows. Of 1,522 reductions, 222 qualify and 41 also pass the reserved reference comparisons on the three targets. A 32-coefficient example selected after scoring gives the three ratios 2.058, 1.964 and 2.028. It misses the separate 140° total on each. The 32-coefficient fit with the best training score misses the held controls.

The more informative check reserves each of 16 beam angles in turn, including all associated photon and electron readings across targets. The 50 eV controls remain in training. Each fold selects one of 16 starts on training score alone. With the 96-coefficient profile all 16 folds qualify, but together they recover only **35/54** reference-passing entries per target, including 23 Williams and 12 raw polarization entries. The bare waves give 34, 35 and 33 on the 34-, 36- and g-extended targets. Across the three, the reserved 140° readings pass 12/12 while the 100° readings pass 1/6 and the 60° readings pass 3/12. The 48-coefficient four-group comparison gives 33, 30 and 33 overall. This is exploratory validation of two families chosen after the first searches.

Adding all 30 reference-passing 16.5 eV controls per main target to training gives 20 qualifiers out of 576 backward holdouts. Four also pass the backward reference checks everywhere in training. In the stronger test with **all 54.4 eV data withheld**, 1,033 of 1,152 fits meet the 16.5 and 50 eV controls. None reproduces the complete 54.4 eV reference-passing set. The winner on those training energies gives ratios 1.359, 1.253 and 1.392 on the 34-, 36- and g-extended targets.

### Transfer to five energies

The following scores use the g-extended waves through J = 112. Each denominator counts measurements whose reference passes. The middle two phase profiles used the 54.4 eV data except for 140°. The last profile used only 16.5 and 50 eV. The g-extended target contributed to profile selection only at 54.4 eV in the middle two fits. These are checks on transfer between numerical targets and on already published measurements.

| Starting interaction or fitted energies in eV | 16.5 | 30 | 50 | 54.4 Williams | 54.4 raw polarimeter | 100 |
|---|---:|---:|---:|---:|---:|---:|
| Bare Coulomb | 27/30 | 12/12 | 28/28 | 17/38 | 16/16 | 23/23 |
| 50 and 54.4 | 18/30 | 10/12 | 26/28 | 38/38 | 16/16 | 14/23 |
| 16.5, 50 and 54.4 | 30/30 | 7/12 | 28/28 | 38/38 | 16/16 | 17/23 |
| 16.5 and 50 | 30/30 | 12/12 | 28/28 | 14/38 | 13/16 | 23/23 |

The three-energy winner has 96 coefficients in the six-group impact law through J = 32. It passes 266 training comparisons. The withheld ratios at 140° are 2.271, 2.131 and 2.316 on 34, 36 and the g extension. On the last target it passes 51/69 Williams entries overall. The 12-orbital control retains only 22/30 at 16.5, 21/28 at 50 and 34/38 at 54.4. The gain at 54.4 comes with losses on the 30 and 100 eV beams. Conversely the final row retains every priority comparison at the other four energies while missing most of the Williams controls. None of these profiles qualifies as a common law.

## What the two extra orbitals can return

D1 and D2 recovered the five-energy solutions with the 100 eV calibration held fixed. The native g-extended calculation gives S/P = 1.482 at 140° and 54.4 eV. Transporting the 50 eV change in the projected Green matrix gives 1.490. Transporting the entrance and exit factors along with it gives 1.484. All three pass 17/38. The difference is much larger for the older constant interaction. Transport of its visible columns gives 2.154, the projected matrix alone gives 1.760, and including the entrance and exit factors gives 1.436, close to the native 1.438. A plausible approximation to the actual return can therefore spoil an apparent agreement.

The phase test multiplies the interpolated change in the low outgoing columns by a complex factor z. At 54.4 eV the donors have weights 0.912 at 50 eV and 0.088 at 100 eV. This beam is also excluded from the donors used in training. For x = √(54.4/E) − 1 the three factors are ρ exp(iφ), ρ exp(i(φ + sx)) and ρ/(1 + isx). The last is a stationary response ansatz. These data establish no causal time history. The search now includes exactly one zero control per family and the unchanged unit factor. Worker partitions are disjoint.

| Factor on the fixed 100 eV interaction | Trials | Best training score | S/P at 140° | Williams | Raw polarimeter |
|---|---:|---:|---:|---:|---:|
| Fixed phase | 991 | 81/93 | 1.503 | 16/38 | 16/16 |
| Transit phase | 2,449 | 81/93 | 1.497 | 17/38 | 16/16 |
| Single pole | 137 | 81/93 | 1.497 | 17/38 | 16/16 |

Training minimizes the largest absolute signed residual in the appropriate upper or lower width. All 3,577 fail at least one training comparison. For example, the transit winner gives 0.03606 for 2s at 16.5 eV and 140°, against 0.05502 with a lower edge of 0.04497, a residual of −1.8863 widths. The reference gives 0.05099. Repeating all trials on the older constant fit gives no qualifier either. Its three winners give ratios between 2.125 and 2.172, exceed both absolute yields, pass 27/38 and retain 14/16 raw components. The old interaction had already used backward data.

With the fixed 100 eV calibration, the full disk |z| ≤ 1.5 fails even if the factor at 54.4 is chosen freely. Each yield has the form a + 2 Re(bz) + d |z|². Optimizing over phase and then radius gives Q(10°) ≤ 6.603211, S(140°) ≤ 0.00123726 and P(140°) ≥ 0.00081258 in Bohr²/sr. The ratio is at most 1.523. These are numerical bounds on this interpolated direction. The integer proof above applies to arbitrary changes of the three lowest waves.

### Changing the interaction itself

We also kept the frozen 100 eV real symmetric interaction and added eleven coefficients times a shared function equal to zero at 100 and one at 50. The four starting coordinates were speed, inverse speed, energy and (√(E/100) − 1)/(√(E/100) + 1). D1 and D2 tested 134,217,728 proposals in 1,024 seeded batches, with coefficient caps of 2 or 8 and four choices of adjustable channels. The best starting residual was 1.03390 widths. Each batch winner was refined twice, once in its original coordinate and once allowing the power p in ((E/100)ᵖ − 1)/(0.5ᵖ − 1) to vary from −1 to 2.5 with its logarithmic limit at zero.

Six refinements pass all 140 comparisons at 16.5, 30 and 50 eV on 34 and 36. A separate detector solution verifies these scores. The smallest maximum residual is 0.91811 widths at p ≈ −0.9501. The optimizer did not certify convergence there. The 100 eV controls remain at 18/23 and 19/23. All six miss the reserved 54.4 eV backward ratio on both targets, giving 0.676–1.401 against 1.92–2.42.

The next discriminating calculation should derive a shared higher-wave response from the incoming energy and the centrifugal barrier, with a reciprocal coupling to the outgoing channels. Freeze its range and sign using independent inputs, score signed polarization and absolute yields together, and rotate the withheld energy through all five beams. The 30 and 100 eV losses must count even if 140° improves. Keep the unmodified waves and a finite detector acceptance calculation as separate controls.

## Reproducing the D1 and D2 calculations

The December 12 rerun used resource-limited services in the RIP slice while Brain was unavailable. The 36 D1 and 35 D2 wave blocks are separate from the older queue submissions. They comprise 15 low-wave solves and 56 higher-wave blocks. The replay verifies 26 archived inputs, including 14 higher-wave blocks at 54.4 eV. The largest elimination discrepancy was 2.12 × 10⁻¹³ or less, native flux defect below 8.97 × 10⁻¹² and difference from independently saved low columns below 1.29 × 10⁻⁹. These check numerical consistency within the stated truncation.

[Signed predictions, beam controls and wave hashes](hydrogen-phase-tests.json) · [Wave replay](../../rip_queue/replay_g_return.py) · [Reciprocal interaction search](../../rip_queue/anchored_exchange.py) · [Phase profiles](../../rip_queue/phase_transfer.py) · [Independent detector scoring](../../rip_queue/transfer_replay.py)

Both machines retain an identical `/var/lib/rip/g-return-99cf797/d12-replay.tar.gz` with SHA-256 `7be0a5dec13635841d42336a37e5707c74c615f38288e3cbda0915e5f6edb884`. It includes the source snapshot, additional analysis modules, detector inputs, wave evidence and 22 search logs. From the project root the following tests use the checked-in records alone. Use the numerical Python environment with NumPy, SciPy and CVXOPT.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Bm unittest rip_queue.test_return_bounds rip_queue.test_phase_memory rip_queue.test_exit_phase rip_queue.test_anchored_exchange
```

For a separate replay, start in an empty directory under the project build tree with `bundle` set to the absolute archive path. The first extraction restores the source revision. The second adds the new modules and evidence. The outputs go under `build/brain-compute/g-return/d12` relative to the replay directory.

```sh
tar -xOf "$bundle" build/brain-compute/g-return/d12/source.tgz | tar -xz
tar -xzf "$bundle"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -Bm rip_queue.angular_replay
python -Bm rip_queue.transfer_replay
python -Bm rip_queue.replay_g_return --profiles
python -Bm rip_queue.phase_receipt
```

In the archive checks both hosts passed the 26 tests with NumPy 1.26.4, SciPy 1.16.3 and CVXOPT 1.3.3. D1 regenerated the angular record and verified all six common bounds and four additional J ≤ 3 bounds. D2 regenerated the transfer and five-energy records. Compared with the checked-in files, the largest absolute numerical differences were 2.49 × 10⁻¹¹ and 1.97 × 10⁻¹⁰ respectively. The integer weights, classifications and pass counts agree exactly. Different floating-point reductions can change the hashes of regenerated JSON.
