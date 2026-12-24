# What happens to the microwave pulse that drives a qubit?

Treat the controller as a finite incoming pulse. The excitation exchange then predicts both the outgoing energy and the qubit state. At 32 published rotation settings the RMS errors are 0.176 photons for all runs, 0.644 for ground-selected runs and 2.469 for excited-selected runs. The last curve misses the preselected one-photon engineering target. An independent circuit-QED calculation has the same discrepancy. An outgoing pulse that ignores the qubit readout cannot reproduce the separation between the two measured curves. [Illustrated report](Hajduch_Drive_Energy.pdf) · [Measurement protocol and criterion](protocol.md) · [Stevens et al., paper and supplement](https://arxiv.org/pdf/2109.09648)

The [time-resolved follow-up](traces/README.md) tests whether the same detector rule transfers to 639 held-out flux readouts. It also compares 14 measurements in an independent thermal-preparation campaign. Pages 3–4 of the illustrated report cover both results.

## What was measured

The same observations test whether one oscillator can represent the entire reflected pulse. At six of nine held-out drives even an arbitrary common output shape misses the time-resolved criterion. A traveling-field calculation gives the photon number outside the incident shape and the interference responsible for much of the time-dependent signal. [Pulse-mode comparison](pulse_mode/README.md)

Stevens and colleagues reflected a 400 ns resonant pulse from a superconducting qubit, measured the amplified field quadratures, and read the qubit dispersively after a 20 ns wait. An interleaved off-resonant calibration determined the incident pulse and gain. Their Fig. 3b plots the outgoing mean photon number minus the **unconditional** mean incident photon number at each rotation angle. The same subtraction applies after selecting a ground or excited readout. Each photon corresponds to h × 4.81 GHz, approximately 3.19 × 10⁻²⁴ J. A conditional difference larger than one photon can arise because the readout selects runs with a different distribution of incident photon numbers. An individual resonant qubit excitation still requires one quantum.

The numerical observations are the centers of all 96 filled vector markers in Fig. 3b of the authors' arXiv v2 PDF, page 3. The coordinates are calibrated against the 0 and 6π horizontal ticks and the 0 and −15 photon vertical ticks. SVG vector rounding has resolution about 0.001 photon and 0.0002π in the extracted coordinates. The marker width is a drawing choice. No individual measurement errors, covariance or raw shots for these points accompany this panel. The unconditioned and selected outcomes share acquisitions. Each branch is scored separately. The two selected curves were reserved before computing any residuals. No parameters were fitted to any of the 96 points. [Measured centers](measurements.csv) · [Extraction](extract.py) · [Published article](https://doi.org/10.1103/PhysRevLett.129.110601)

## Common physical inputs

| Quantity | Value used | Origin and use |
| --- | --- | --- |
| Rotation and duration | Plotted θ in radians, 0.400 µs | Treat θ as the integrated Rabi rotation. Normalize the Gaussian-edged square envelope to that area. |
| Gaussian edge | w = 0.010 µs | Supplement Eq. S3. Keep the two 2w edges and the plateau. The authors report deviations in the early pulse shape. |
| Observed line coupling | Γa = 2π × 0.020 µs⁻¹ | Independent reflection spectroscopy in supplement VI. Sets the incident amplitude through Ω = 2√Γa α. |
| Population relaxation and pure dephasing | T₁ = 5.5 ± 0.3 µs, Tφ = 2.4 µs | T₁ describes total relaxation including the observed line. |
| Initial excited probability | 0.088 ± 0.002 | Main-text two-state initialization. Supplement VII reports thermal fractions 0.892, 0.088 and 0.020 on g, e and f. Eq. S16 uses 0.088/0.980 for the two-state bath fraction. Leakage into f is unresolved by this model. |
| Ground and excited selection | Fg = 0.985 ± 0.015, Fe = 0.867 ± 0.028 | Main-text effect operators at the end of the drive, including Eq. S21. The two accepted subsets exclude ambiguous shots, so their effects need not add to the identity. |

The pulse is coherent and resonant. A fixed phase convention makes the exchange amplitudes real. The measured finite pulse energy uses the local input and output port between the beginning and end of the drive. The idealized pulse envelope, bath description, readout, and preparation are shared physical assumptions of the two calculations. [Apparatus inputs](apparatus.py)

## Deriving the energy record from the finite exchange

Divide the measured duration into m numerical intervals of length δ. Each interval admits a fresh coherent pulse bin with mean μ = Ω²δ/(4Γa) and number amplitudes uₙ proportional to exp(−μ/2)μⁿᐟ²/√n!. Each qubit–bin pair with n excitations rotates by amplitude angle √(Γaδ)√n. The simulator derives √n by adding indistinguishable one-excitation transfers into a saturable emitter. Here the same rung rule and rational unit-circle rotation act on each bin. Rephasing the excited state places the sine terms on opposite real off-diagonals. With cₙ and sₙ the cosine and sine, projection onto j outgoing photons gives the following matrix acting on (g,e).

    Kⱼ = [ cⱼ uⱼ          −sⱼ uⱼ₋₁       ]
         [ sⱼ₊₁ uⱼ₊₁       cⱼ₊₁ uⱼ      ]

Put u₋₁ = 0. The full block transfers only between |g,n⟩ and |e,n−1⟩. Thus each elementary event conserves qubit plus line excitation. Define the qubit map Tρ = Σ KⱼρKⱼ† and the outgoing excess-count map Mρ = Σ(j−μ)KⱼρKⱼ†. Start Z at zero. For each fresh bin propagate ρ′ = Tρ and Z′ = TZ + Mρ. The energy record selected by a terminal effect E is Tr(EZ)/Tr(Eρ) in photons. Both records are marginals of one joint evolution. The subtraction by the incident mean occurs inside M. For an unobserved input number it would be incorrect to subtract the mean of a separately post-selected incoming pulse.

The observed line already supplies a spontaneous downward rate Γa. The remaining bath has an upward rate pth/T₁ and a downward rate (1−pth)/T₁−Γa. A thermal relaxation and dephasing step of half-duration brackets each bin. These are independently calibrated environmental channels. The calculated energy taken from this bath closes the mean balance, Δn_line + Δp_e = net qubit excitation received from the residual bath. The tests verify this equality and the conditional bookkeeping separately. The method explains the reflected energy of a resonant drive. Work required by the external generator to create the pulse or switch a material coupling lies beyond the chosen boundary. [Finite implementation](finite.py) · [Existing exchange derivation](../../../simulator/README.md#what-fixes-the-photon-number-dependence) · [Energy-balance tests](../../../simulator/test_drive_energy.py)

## Independent standard prediction

The reference solves the driven two-level Lindblad equation from supplement IX with ordinary fourth-order Runge–Kutta. To compute the count moment, advance Ż = LZ + Bρ along with ρ̇ = Lρ. In this phase convention the excess flux insertion is

    Bρ = Γa σ₋ρσ₊ − (Ω/2)(σ₋ρ + ρσ₊).

Multiplying its propagated contribution by the terminal effect reproduces the time integral of the paper's Eq. 6, including the spontaneous emission term. The finite implementation counts explicit outgoing photons and has no input–output flux formula. The standard implementation has no photon cutoff or finite bond rotations. Both use the same physical parameters and selection effects. [Standard solver](reference.py)

| Fig. 3b branch | Finite RMS error | Standard RMS error | Authors’ drawn curve RMS error |
| --- | ---: | ---: | ---: |
| All runs | 0.176 | 0.176 | 0.176 |
| Ground readout | 0.644 | 0.644 | 0.526 |
| Excited readout | 2.469 | 2.468 | 1.197 |

All entries are in photons. The authors’ drawn curves are interpolated only for a secondary comparison. The scored predictions use the equations and apparatus inputs. At 5.71614π the excited-selected value is −13.345 photons. The finite prediction is −6.121 and the authors’ line gives approximately −9.776. Even the paper's own plotted response leaves a substantial residual at this setting. A statistical exclusion would require the experimental sampling and systematic uncertainties. [Every prediction and residual](comparisons.csv) · [Authors’ curves, kept separate from observations](authors_curves.csv)

A model assigning the same pulse energy to both selected outcomes has a lower bound on its pooled, equally weighted two-curve RMSE even if allowed an arbitrary function of drive angle. At each setting its best value is the midpoint of the two observations. The resulting error is half the RMS of their difference, **3.924 photons**. Explicit finite exchange reduces the corresponding pooled error to **1.804 photons**. This comparison isolates the information in the pulse–qubit correlation. The same improvement is available from circuit QED.

## What limits the comparison?

**Numerical resolution.** Increasing the finite pulse subdivision from 256 to 512 and then 1024 bins changes any listed prediction by at most 0.004051 and 0.001333 photons, respectively. Changing the standard RK4 solver from 512 to 1024 steps changes the results by at most 0.000107 photons. With both at 1024 steps the largest difference between the independent methods is 0.001049 photons. These are checked refinement differences for the measured settings. A uniform time-step error bound for arbitrary pulse shapes remains open.

For each bin the input is cut off at K = ceil(μ + 16√(μ+1) + 32) and normalized. Keep every emissive output up to K+1. The omitted input probability satisfies P(n>K) ≤ p(K+1)/(1−μ/(K+2)), from the successive Poisson weight ratio. The omitted incident first moment equals μP(n≥K). For θ ≤ 6π and at least 256 steps, the pulse-area integral exceeds the 0.360 µs plateau, giving μ < 9 and K ≥ 48. Dropping the exponential in the Poisson weight gives the conservative per-bin bounds 9⁴⁹/[49!(1−9/50)] < 1.15 × 10⁻¹⁶ for omitted probability and 9⁴⁹/[48!(1−9/49)] < 5.66 × 10⁻¹⁵ photons for the omitted first moment. These bound incident truncation only. The project computes each doublet rotation on a rational unit circle and then evaluates the pulse weights and moment arithmetic in double precision. Numerical resolution, errors in the assumed apparatus and experimental scatter have different meanings.

**Readout sensitivity.** Varying the reported excited-state fidelity alone by its quoted uncertainty moves the standard excited-branch RMS from 2.231 to 2.687 photons. We also tested T₁, Fg and the thermal population one at a time. These sensitivities do not constitute a joint confidence interval. The experiment rejects roughly 40% of outcomes. The main-text calculation inserts the reported fidelities as diagonal effects. Supplement VIII also gives acceptance probabilities conditional on the starting state, with correct-label acceptances 0.696 and 0.605 and wrong-label acceptances below 10⁻⁷. These are different conditional probabilities. [Calibration variations](calibration_sensitivity.csv) · [Supplement, Eqs. S12–S21](https://arxiv.org/pdf/2109.09648)

As an exploratory check after scoring, use those acceptance probabilities, set the tiny cross-acceptances to zero and propagate the qubit for the documented 20 ns dark wait. The scalar acceptance for a given label cancels in its conditional mean. This input-only variant gives ground/excited errors of 0.522 and **1.115 photons**. It still misses the excited-branch target. The improvement identifies a practical reason to check how the third state, selection, pulse shape and integration windows were handled. The cause of the residual is unresolved. The primary verdict retains the main-text convention. [Sensitivity calculation](analyse.py)

**Implication for Hajduch.** A separate outcome-dependent pulse energy rule can be removed. The same exchange amplitudes predict where the excitation goes and how selecting the final qubit state changes the observed pulse energy. Coherent input, probability readout, bath dynamics, and conversion of a transmission-line interval into a coupling remain assumptions. Both finite and standard theories realize this dynamical connection. The experiment tests controller backaction on the electromagnetic field. It does not weigh that field or determine its active gravitational coefficient.

## Reproduction

Run from the project root. The primary comparison and unit tests use Python's standard library.

```sh
python3 -S -m quantum.energy_exchange.drive_energy.analyse
python3 -S -m simulator check --case drive-field-energy --json
python3 -S -m unittest simulator.test_drive_energy
python3 -S -m unittest discover -s simulator -t .
```

The measured case returns exit status 1 while a branch exceeds the documented criterion. To regenerate the measured CSV and the separate author-curve file, download the [authors' PDF](https://arxiv.org/pdf/2109.09648) and run `python3 -m quantum.energy_exchange.drive_energy.extract build/drive-energy/stevens.pdf` with Poppler's pdftocairo installed. The extractor verifies SHA-256 9586796d70261054c34ea8419b435c4f7ed9d84c45fd2279871a6fe66b3c49df. In a Matplotlib environment run `python3 -m quantum.energy_exchange.drive_energy.figure` and then `typst compile quantum/energy_exchange/drive_energy/paper.typ quantum/energy_exchange/drive_energy/Hajduch_Drive_Energy.pdf` to rebuild the illustrated report.
