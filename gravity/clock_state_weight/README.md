# What does a clock excitation weigh?

Two Earth-gravity experiments followed the ground-state hyperfine transition of rubidium-87. In one, atoms prepared on opposite sides of that transition fell in a laboratory. In the other, orbiting rubidium clocks sampled changing gravitational potential. A finite energy balance connects their observables if excitation energy contributes to inertia and stationary transport conserves energy. The measured transition energy is only **3.49 × 10⁻¹⁶** of the rest energy of one atom. This explains why the satellite clocks can constrain a change in this transition far more tightly than direct free fall of the two states. [Illustrated paper](Hajduch_Clock_State_Weight.pdf) · [Offline data and calculations](Hajduch_Clock_State_Weight_Data.zip)

## Four events fix the difference in work

Use two stationary locations L and H with redshift factors f_L and f_H relative to a single stationary reference. The weak terrestrial field has f ≈ 1 + Φ/c², where Φ increases upward. A common rescaling of both f’s changes the reference energy unit and cancels from the dimensionless ratios. No simultaneous reading of remote clocks is required. On an edge a prepared atom is transported slowly between the endpoints. At a node the excitation is prepared or read by a resonant local reference. In a clock comparison the recorded quantity is the relative phase accumulated from preparation to readout against the local oscillator. SI frequency is used to put that phase difference on an energy scale.

Let E_g and E_e be the local total rest energies of the lower and upper states, D = E_e − E_g = hν the measured positive gap, and V_s = f E_s the energy assigned to a stationary state by the common reference. These are mechanical and spectroscopic assumptions. Assume state-preserving ideal transport, conservative work and local inertial mass E_s/c². Define W_s = V_s(H) − V_s(L), the work supplied for lifting the atom in state s. Exciting it below, transporting it, de-exciting it above and returning it in the ground state gives the exact endpoint identity

    W_e − W_g = f_H D_H − f_L D_L.

Each interior energy cancels even when an edge is subdivided. The same fixed local gap already implies different lifting *work* in GR because the upper atom has greater inertia. The observable for a fall experiment is the acceleration after dividing force by the corresponding inertial mass. The connection between redshift and free fall under energy conservation is established physics. This calculation gives its finite form for the project. [Nordtvedt, conservation argument](https://doi.org/10.1103/PhysRevD.11.245) · [Roura, Appendix G](https://doi.org/10.1088/2058-9565/ad9e2e)

### When can all states fall identically?

For each state set R_s = V_s(H)/V_s(L), and R_D = f_H D_H/(f_L D_L). Then exactly

    R_e − R_g = [D_L/E_e(L)] (R_D − R_g).

Equality of normalized work for the two states is equivalent to D_H/D_L = E_g(H)/E_g(L). More generally, if this equality of normalized work is postulated for every supported state on an edge, then every local energy at H equals the corresponding energy at L times one common factor. All local ratios of gaps are then constant on that edge. Conversely, a changed ratio of two gaps requires a different normalized work for at least one state somewhere, within this conservative model. Equal free-fall accelerations at every point along a smooth static path imply the finite statement by constancy of each state-energy ratio. A single finite-precision null test constrains only the prepared states and field that it probes.

### What rubidium contributes to the derivation

In the weak-field, zero-bias idealization, the ⁸⁷Rb electronic ground state has I = 3/2 and J = 1/2. Rotational invariance within this spin manifold permits a scalar term and a spin interaction. In the two m_F = 0 product states the matrix of I·J in units of ℏ² has diagonal −1/4 and off-diagonal 1. Its eigenvalues are −5/4 for F = 1 and +3/4 for F = 2. Write H(f) = C(f) 1 + A(f) I·J in these units. The gap is 2A, while E_g = C − 5A/4 and E_e = C + 3A/4. The measured transition fixes A at a reference setting. Spin symmetry leaves both the field response of A and the scalar rest energy C free. A common local process count with constant local C and A gives ordinary redshift and zero differential acceleration. Assigning field dependence only to the upper state would additionally require C(f) − 5A(f)/4 to be constant. This relation identifies precisely what a microscopic rule of the computational and gravitational-potential components would have to explain. Magnetic sublevels, bias shifts and thermal or dissipative perturbations enter actual instruments. [Measured hyperfine states and bias controls](https://doi.org/10.1088/0256-307X/37/4/043701) · [BIPM rubidium transition](https://www.bipm.org/documents/20126/288515266/87Rb_6.835GHz_2025/011eeef3-7afe-166f-8962-5003978dd25e)

## What can be inferred about acceleration?

Write b_s = d ln E_s/d ln f, k = d ln D/d ln f and r = D/E_e. At local release, neglecting velocity, the downward acceleration is a_s = a_ref (1 + b_s), where a_ref is associated with the static redshift gradient. Differentiating the energy difference gives b_e − b_g = r(k − b_g). Eliminating the reference acceleration gives the measured lower-minus-upper convention, with B = (k − b_g)/(1 + b_g),

    η₁₋₂ = 2(a_g−a_e)/(a_g+a_e) = −2rB/(2+rB).
    B = −2η₁₋₂/[r(2+η₁₋₂)].

This inversion assumes a nonzero ground-state acceleration and positive mean acceleration. A free-fall measurement determines the *relative* response B. A clock redshift against a known potential probes k, subject to the reference, motion and transfer model. Identifying them uses the extra assumption that the ground state and the bodies defining the Earth potential follow the baseline mechanics.

### Measurement records

| Observable | Published measurement or calibration | Use |
| --- | --- | --- |
| Earth free fall of ⁸⁷Rb in F = 1 versus F = 2, both m_F = 0 | η₁₋₂ = (0.9 ± 2.7) × 10⁻¹⁰ | Independent terrestrial acceleration test. |
| Eccentric GPS Block IIF rubidium clocks | α_fit = (0.23 ± 1.34) × 10⁻³, combined | Published deviation of the fitted orbital clock correction, with thermal, magnetic and orbit systematics. |
| Rubidium recoil h/m | 4.59135925890(65) × 10⁻⁹ m²/s | Independent inertial calibration. |
| Rubidium hyperfine frequency ν | 6 834 682 610.9043129 Hz, relative standard uncertainty 3.4 × 10⁻¹⁶ | 2025 CCTF adjustment of measured frequencies. |

Zhang et al. alternated the internal state while using the same Bragg beams. Their 29 mG budget gives an uncorrected −1.2 and a quadratic Zeeman bias of −2.1, in units of 10⁻¹⁰. Subtracting the bias yields +0.9. Combining the four tabulated uncertainties in quadrature gives 2.6554, which rounds to the published 2.7. The bias correction is essential to the sign. [Zhang et al., Eq. 1 and Table 1](https://doi.org/10.1088/0256-307X/37/4/043701)

Fathollahi et al. used 15-minute GFZ clock and orbit products for three GPS clocks, totaling 6,640 clock-days. Their analysis corrected or modeled motion, orbital perturbations, temperature and magnetic sensitivity. They report residual systematics and a lack of satellite laser ranging for the radial orbit correction. We use their combined result and reproduce their individual entries as provenance. The individual rows and the combined row describe overlapping data. The measurements here are published summaries. This study reconstructs the laboratory budget and propagates the measured inputs. It does not refit GNSS epochs or atom interferometer shots. [Fathollahi et al., Eqs. 2–4 and Tables 1–2](https://doi.org/10.1016/j.heliyon.2023.e13178)

With c fixed by the SI, r ≃ (h/m)ν/c². The ambiguity of the hyperfine state used for the recoil mass changes r at relative order r. The code encloses both conventions at the given inputs. No nuclear binding-energy sensitivity or retired solar parameter enters the calculation. [Morel et al., rubidium recoil](https://doi.org/10.1038/s41586-020-2964-7) · [BIPM rubidium frequency](https://www.bipm.org/documents/20126/288515266/87Rb_6.835GHz_2025/011eeef3-7afe-166f-8962-5003978dd25e)

### Sensitivity and its limits

The terrestrial η interval at ±1.96 published standard errors is [−4.392, +6.192] × 10⁻¹⁰. Inverting it with the mass fraction gives **−1.77 × 10⁶ < B < +1.26 × 10⁶** under the stated assumptions. A unit-sized response of the transition relative to the ground state gives |η| ≈ 3.49 × 10⁻¹⁶. The laboratory's one-standard-error resolution is about 773,000 times larger. This comparison uses a unit response as a sensitivity scale.

To transfer the clock result to the laboratory, take b_g = 0 in the adopted Earth reference, a constant k from orbit to the surface, conventional motion and photon propagation, and a rubidium clock readout that tracks the hyperfine gap. Using the paper's stationary definition (Eq. 2) directly gives |k| up to about 0.00286 from the larger absolute endpoint of the nominal Gaussian interval. Then |η| is at most about 1.0 × 10⁻¹⁸. Their actual estimator (Eqs. 3–4) normalizes clock residuals by the **combined** potential and speed modulation. On a Kepler orbit of fixed semimajor axis a, v²/2 = GM/r_orbit − GM/(2a), so Δ(Φ − v²/2) = 2ΔΦ. When only the potential term is anomalous, a leading small-eccentricity conversion gives |k| ≈ 2|α_fit| and the corresponding scale is **2.0 × 10⁻¹⁸**. Both estimates use the published coefficient, with the same uncertainties. Neither is an orbit refit or a confidence bound for an arbitrary field law. Finite eccentricity, the nominal circular reference, orbital estimators and field-dependent reference bodies can change the transfer. The second scale is still over 100 million times below the laboratory's quoted standard uncertainty. No detection follows from translating a clock constraint.

The finite common-rate model and GR both give k = 0 and η = 0 for these anomalous observables. The two measurements are consistent with both. The remaining physical question is which local interaction sets A(f) and C(f), with a reference energy defined across sites. Postulating k from the null results would only return a fitted parameter.

## Next derivation for rubidium and cesium

**Completed follow-up.** The finite pair-spin cancellation, counterexample, transport work and reanalysis of the 24 measured fountain points are available in the [Rb/Cs study](../../clocks/rb_cs_hyperfine/README.md). The original question is recorded below.

Use two local hyperfine clocks to ask whether gravitational potential changes their relative counts. In the zero-bias ground manifold the spin interaction gives gaps of 2A_Rb and 4A_Cs, where each A is an energy. For R = ν_Rb/ν_Cs the exact finite comparison between field settings 1 and 2 is

    R₂/R₁ = [A_Rb(2) A_Cs(1)] / [A_Rb(1) A_Cs(2)].

A common multiplier for all local updates cancels. Measured zero-field gaps can calibrate the two energies at one setting. They leave their response at the other setting undetermined. The next derivation should identify the physical input available to each atom, show invariance when only the potential reference is relabeled, and compute both A responses using the same finite rule. If a physical fifth field supplies that input, specify how the source and boundary set its value at each site. Apply the same rule to the state-independent rest energies to obtain the transport work. [Atomic ground-state hyperfine structure](https://steck.us/alkalidata/index.html)

Guéna et al. measured the annual Rb/Cs fractional semiamplitude as (0.18 ± 1.71) × 10⁻¹⁶ with phase fixed at perihelion. Their solar potential is positive GM☉/r. Use this published result as a retrospective comparison, with no response coefficient chosen from its residual. Deriving unity for the finite double ratio would establish the GR-compatible common response for this observable. If the existing postulates admit different double ratios at the same calibration, exhibit the undetermined interaction explicitly. [Guéna et al., Fig. 3 and Eq. 4](https://arxiv.org/pdf/1205.4235)

## Data and reproduction

- [Laboratory uncertainty budget](fall_budget.csv) transcribes Zhang et al., Table 1. Values and uncertainties are in units of 10⁻¹⁰.
- [Satellite measurements](gps_clocks.csv) transcribe the selected clocks in Fathollahi et al., Tables 1–2, including the different powers of ten used in the uncertainty columns.
- [Calibration inputs and source identifiers](calibrations.csv) distinguish standard uncertainties from the defined speed of light.
- [Results](results.csv) give outward-rounded lower and upper endpoints. The excitation-fraction interval uses a rectangular input range of one quoted standard uncertainty per calibration. Gaussian intervals use the reported central value ±1.96 standard errors. Only the numerical rounding is certified at the supplied inputs.
- [Transport calculation](transport.py) checks spin eigenvalues, edge reversal, subdivision, and the endpoint and acceleration identities. Test nodes are rational algebra checks. They have no status as measured locations.

From the project root, or the root of the extracted study archive, run

```sh
python3 -m gravity.clock_state_weight.transport --output build/state-weight/results
cmp gravity/clock_state_weight/results.csv build/state-weight/results/results.csv
typst compile --root . gravity/clock_state_weight/paper.typ build/state-weight/paper.pdf
```

The calculation uses the Python standard library and the project's rational square-root and output routines. The root enclosure uses finite integer arithmetic. The existing [solar decision](../../discarded/solar_bulk_electromagnetic/README.md) records the separate Be–Al test.
