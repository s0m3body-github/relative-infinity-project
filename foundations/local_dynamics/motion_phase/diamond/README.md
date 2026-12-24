# How much state does a returning spin need?

For the signed spin and the comparison of distinct preparation routes, see [what a spin carries from one pulse to the next](orientation/README.md).

A diamond spin can leave its starting state along either of two electronic paths. In a measurement of 25 doubled pulse durations, the first pulse’s transition fraction alone gave a forecast error of **0.371 RMS**. The spin-1 calculation using the first half of the driven scan and a separate Ramsey sequence gave **0.041 RMS**. Setting one frequency offset to zero permits a closed evolution with **five real state variables per nitrogen orientation**. Its error was **0.041** on the same readings. Both spin calculations missed the absolute populations at the precision of the published 400 scans. The identical frozen forecasts met the counting criterion on the 83 further acquisitions. [Experiment, section VIII and appendix H](https://arxiv.org/abs/1705.10897) · [Authors’ data and analysis](https://github.com/ihincks/nv-meas-code/tree/cc1dc7c7bb1f05b1e04558ea8993567652160c35)

Deliberately shifting the microwave carrier reveals which part of this closure survives. At finite offsets the two electronic paths acquire an additional relative phase. On the prior calibration a quadratic correction predicts the driven population to within 0.0025 at a 0.5 MHz offset over 800 ns. Independent diamond measurements test frequency reflection, free phase accumulated at three carrier settings, and an eight-pulse temperature sequence. [Detuned evolution and experimental limits](detuning/README.md)

## Preparation and independent readings

Hincks, Granade and Cory drove a nitrogen-vacancy centre in diamond near 2.87 GHz in the ambient magnetic field. The initial electronic state is optically prepared near spin projection 0. Either of the two outer electronic states produces the dark response. The authors model imperfect polarization with a common mixed background, which cancels in the referenced signal under their preparation and readout assumptions. Bright and dark reference preparations supply recorded photon totals B and D alongside the experimental signal S at each setting. The observed probability of leaving the bright state is X = (B−S)/(B−D). Fluctuations can move an estimate outside the physical interval. The references have their own counting uncertainty. [Experimental readout model](https://doi.org/10.1088/1367-2630/aa9c9f)

We followed the analysis notebook’s first 400 available files in sorted order for each sequence. Two Rabi file numbers, 369 and 398, are absent. The first 400 end at 402. Files 403 through 485 supply the 83-scan replication. The notes file lists an intended average count of 350 for Rabi. The notebook and the archived files identify the acquisitions actually used. This is a second set of acquisitions on the same centre. The earlier rubidium work supplied site-resolved readings but lacked a comparably direct second reference in its camera sequence. [Archive metadata](https://github.com/ihincks/nv-meas-code/blob/cc1dc7c7bb1f05b1e04558ea8993567652160c35/data/rabi-ramsey-data1/notes.txt) · [Rubidium study](../doubling/README.md)

Rabi durations were 8, 16, …, 800 ns. We reserved every signal after 400 ns. Inputs at 208, 216, …, 400 ns gave 25 exact doubles at 416, 432, …, 800 ns. The independent Ramsey pulse sequence used two 44 ns microwave tips with 200 intervening waits from 10 ns to 2 µs. It probes phase evolution between tips and uses its own optical reference counts. Each forecast of the replication used the calibration and first-pulse inputs from the published set. We read the replication’s own references to score its measured populations. This is a retrospective split of a publicly available experiment. [Scoring protocol](protocol.md)

## Held-out results

| Forecast | Free physical parameters | First 400 RMS | Additional 83 RMS |
| --- | ---: | ---: | ---: |
| Measured first fraction, 4X(1−X) | 0 | 0.3711 | 0.3812 |
| Constant 0.5 | 0 | 0.2430 | 0.2371 |
| Constant equal to the early mean | 1 empirical mean | 0.2289 | 0.2314 |
| Spin-1 from Ramsey alone | 5 | 0.0505 | 0.0579 |
| Spin-1 from Ramsey and early drive | 5 | 0.0408 | 0.0494 |
| Zero common detuning, five real coordinates | 4 | 0.0412 | 0.0495 |
| Zero dephasing, free common detuning | 4 | 0.0746 | 0.0794 |
| Zero dephasing and zero common detuning | 3 | 0.0454 | 0.0447 |
| Single nitrogen frequency | 4 | 0.1545 | 0.1629 |

![Optically referenced diamond transitions and two frozen forecasts on the original and additional acquisitions](forecasts.png)

The six times with the highest full-spin predictions exceeded the six lowest by **0.594 ± 0.015** in observed transition fraction. The frozen selection gave **0.600 ± 0.030** in the replication. The single-fraction rule gave contrasts of **0.178 ± 0.012** and **0.169 ± 0.036** under its own ordering. Its RMS error exceeds the full-spin error by 0.330 ± 0.012 and 0.332 ± 0.010. The five-real-coordinate restriction increased RMS error by **0.00038 ± 0.00034** and **0.00018 ± 0.00044**. Those are paired differences with acquisition-block jackknife standard errors. At 800 ns the original measured fraction was 0.542 and the reduced forecast was 0.542. At 416 ns they were 0.816 and 0.734. The latter illustrates the remaining error. [All 50 paired readings and forecasts](forecasts.csv)

The scalar rule is the resonant two-state result shared by both theories. Here it serves as a proposed reduction of a spin with two accessible exit states. Clipping the input probability to [0,1] gave scalar RMS 0.360 and 0.371. Multiplying estimates from disjoint odd and even scans to reduce self-product noise gave 0.372 and 0.382. Retaining full spin dynamics through all 50 late durations gave errors of 0.0394 and 0.0559. For the zero-detuning reduction those became 0.0396 and 0.0561.

The paper's readout model gives approximate variance [S+(1−X)²B+X²D]/(B−D)² for a ratio of the three Poisson totals. The 25 target uncertainties range from 0.022 to 0.029 for the published set and 0.046 to 0.066 for the replication. With first-order calibration covariance included, the full and reduced models give χ² of **65.11 and 65.90** for 25 targets in the first set. The 95% threshold is 37.65. The replication gives **20.88 and 20.96**. The primary full-model nominal tail probability is 0.000020. These values assume independent counting channels and settings conditional on the rates. They omit unmeasured duration-dependent changes in the optics, microwave field or preparation. The jackknife independently removed consecutive acquisition blocks and refitted the calibration to assess scan variability. The two scans were treated as independent acquisition series. Their shared apparatus can introduce further correlated offsets. [Analysis](study.py) · [Acquisition and calibration checks](robustness.py)

## Why five real coordinates close

The rotating-frame spin Hamiltonian in frequency units is H/h = ΩSx + zSz + δSz². Each preparation has z = b + nA with n = −1, 0 or +1. The nitrogen projection remains fixed during a pulse. We average probabilities over the three equally populated projections. The open evolution has the paper’s axial dephasing term with coefficient 2πγ in inverse microseconds. Zero common detuning places the drive at the electronic zero-field splitting. Each nitrogen projection still experiences its own axial field. The full model uses arbitrary real common detuning δ. The calibration used the published parameter ranges, independent starts ranked on the training data, and weighted least squares on the referenced counts. It gave (Ω,b,|δ|,A,γ) = (5.56636, 1.43244, 0.15353, 2.16952, 0.04395), in the source code’s MHz convention. Setting δ to zero and refitting gave (5.56795, 1.43272, 0, 2.16901, 0.04355). The source neglects dephasing during the two short Ramsey tips and includes it during the free wait and the driven Rabi pulse. [Hamiltonian, Eq. 80](https://arxiv.org/pdf/1705.10897) · [Authors’ implementation](https://github.com/ihincks/nv-meas-code/blob/cc1dc7c7bb1f05b1e04558ea8993567652160c35/src/models.py)

Write B = (|+⟩+|−⟩)/√2 and D = (|+⟩−|−⟩)/√2. In the basis (|0⟩, iB, D), at δ=0 the coherent generator is a **real antisymmetric** matrix K. Its 01 entry is 2πΩ and its 12 entry is −2πz. Let J denote the same axial rotation with 12 entry −1 and zero drive. A real symmetric density matrix R satisfies

    dR/dt = [K,R] + πγ [J,[J,R]].

The right hand side is real symmetric and has zero trace. Preparation in |0⟩ starts inside that space. Trace fixes one diagonal entry, leaving five independent real coordinates per nitrogen projection throughout the pulse and Ramsey wait. Their initial values and four controls determine every subsequent return fraction, including a change from drive to wait. Eight real coordinates would describe a general trace-one three-level density matrix. For arbitrary common detuning, δSz² introduces an imaginary phase into this real basis. The population response is even in δ for these preparations and pulses. A spin rotation by π about y reverses Sx and Sz while preserving Sz² and the initial projector. Complex conjugation then relates evolution at δ and −δ. This explains the weak first-order sensitivity near resonance. The exact restriction applies at δ=0. [Five-coordinate propagator](reduced.py) · [Independent full-spin check](test_model.py)

There is an exact sense in which these five coordinates are necessary. Subtract 1/3 from the bright-state survival and consider autonomous linear evolution with a linear population readout at fixed drive. At the four rounded calibration values in the simulator, form a matrix whose (i,j) entry is the (i+j)th derivative of that population at time zero. Measure time in units that remove the common 2π. For a d-dimensional linear realization with generator G, the entries factor as (cᵀGⁱ)(Gʲv), so the rank cannot exceed d. The 5 × 5 determinants for the individual nitrogen projections are 189, 785 and 196 modulo the prime 1009. The 15 × 15 determinant for their equal mixture is 80 modulo 1009. All denominators are invertible modulo this prime, so each rational determinant is nonzero. The upper and lower bounds coincide at **five per projection and fifteen for the combined signal**. This is minimality for exact linear reproduction of the calibrated model’s whole continuous-time curve. A lower-order approximation may suffice for measurements of finite precision. The data do not determine fifteen independent experimental parameters. [Exact rank calculation](order.py)

Dropping axial dephasing as well gives a deceptively accurate short-time Rabi prediction. The longer Ramsey waits expose the cost. In a retrospective transfer check we fitted only the first 200 acquisitions of each sequence, using the same short Rabi window, and forecast all 200 wait durations in the second 200 Ramsey acquisitions. The full, zero-detuning, zero-detuning/no-dephasing and single-nitrogen models gave RMS **0.0362, 0.0363, 0.0910 and 0.1281**. The main calibration χ² was 410.0 for the full model and 416.2 for zero detuning on 250 readings. These data allow a useful approximation for the specified observable and precision. They leave the physical value of δ open to an independent measurement.

## The information in the first half of a return

For real symmetric H, a real axial dephasing operator and the initial projector P = |0⟩⟨0|, the adjoint channel applied to P is the complex conjugate of the forward channel applied to P. This follows by complex conjugating the generator, which reverses its Hamiltonian commutator and preserves its self-adjoint dephasing term. Two identical successive evolutions therefore give survival Tr(ρ ρ*) for the conditional first-half state ρ in the original spin basis. The transition fraction is exactly

    1 − Tr(ρ²) + 4 Σ(i<j) [Im ρij]².

For a pure state the purity term vanishes from the transition fraction because Tr(ρ²)=1. The imaginary off-diagonal entries retain the interference between paths. Calculate the expression separately for each fixed nitrogen projection and then average. Pooling the three density matrices before taking the overlap gave RMS 0.197 and 0.206. The conditional calculation agreed with direct second-half propagation to 10⁻¹⁰ at all 25 doubles. The first-half states here come from the calibrated dynamics. The archive measures bright-state population and supplies no independent tomography of those states. [First-half reconstruction](overlap.py)

## Finite calculation and physical scope

The standard-library replay advances the five coordinates using rational arithmetic. It uses the two independent diagonal entries of R−I/3 and the three off-diagonals. Each 8 ns step applies a Taylor polynomial to the linear generator and rounds each coordinate to a dyadic grid. If z bounds the Frobenius operator norm of the step and z/(k+2) ≤ 1/2, the tail beyond degree k is at most 2z^(k+1)/(k+1)!. A norm bound before multiplication by 2π and the duration is 2(|Ω|+|b|+|A|+γ). The exact step contracts the Frobenius norm because coherent rotation is skew and axial dephasing is negative semidefinite. The rational π enclosure and the half-grid rounding error are propagated at each step. Reconstructing the third diagonal gives a total state-rounding error below 4/grid. Starting from a traceless state of norm below one, the accumulated error stays below 1/4 by construction, so two bounds its working norm. Increasing the grid precision shrinks the rounding and angular errors, and increasing the polynomial degree shrinks the tail at any fixed finite step. For these rounded calibration values every 8–800 ns population interval has width below 10⁻⁸. The certificate concerns arithmetic error for the specified inputs. Physical calibration and model error are much larger. [Rational calculation](finite.py) · [Exact special cases](../../../../simulator/test_diamond_returns.py)

Hajduch can use this as a finite, closed description of a driven subsystem conditional on four measured controls, a spin-1 magnetic interaction, the initial optical preparation and the resonant symmetry. Standard quantum mechanics has the same reduction. The measurement distinguishes how much state this forecast needs and leaves the origin of the couplings and the residual in the precise scan open.

## Reproduction

Run from the project root. The measured scan arrays are bundled in [counts.npz](counts.npz). The full fit uses NumPy and SciPy. The optional figure uses Matplotlib. The simulator’s reference is frozen from the full spin-1 calibration. The finite side is recalculated from four decimal inputs on each replay. Both sides retain signed residuals against each observation and their direct difference.

```sh
OPENBLAS_NUM_THREADS=1 python3 -m foundations.local_dynamics.motion_phase.diamond.study
OPENBLAS_NUM_THREADS=1 python3 -m foundations.local_dynamics.motion_phase.diamond.robustness
python3 -m foundations.local_dynamics.motion_phase.diamond.figure
python3 -m unittest foundations.local_dynamics.motion_phase.diamond.test_model
python3 -S -m foundations.local_dynamics.motion_phase.diamond.order
python3 -S -m unittest simulator.test_diamond_returns
python3 -S -m simulator check --case diamond-returns-published --table
python3 -S -m simulator check --case diamond-returns-additional --table
```

The published case exits 1 on the documented gap. The scripts write under `build/pulse-references/`. The fit compares 1,024 seeded starting candidates and locally optimizes the 12 best for each model, using only training data. No guarantee of a global optimum is assumed. The block jackknife starts near the selected calibration. To rebuild the measured arrays use the pinned archive below. The source repository carries the GNU General Public License v3. [Bundled source license](data-LICENSE) · [Source revision and license](https://github.com/ihincks/nv-meas-code/blob/cc1dc7c7bb1f05b1e04558ea8993567652160c35/LICENSE)

```sh
mkdir -p build/pulse-references
curl -fL https://codeload.github.com/ihincks/nv-meas-code/zip/cc1dc7c7bb1f05b1e04558ea8993567652160c35 -o build/pulse-references/nv.zip
python3 -m foundations.local_dynamics.motion_phase.diamond.extract build/pulse-references/nv.zip --out build/pulse-references/counts.npz
```
