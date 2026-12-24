# Does the energy in an exchange need its own gravitational coefficient?

A capacitor linking two oscillators also stores part of the energy they exchange. Resolving that component gives a counterexample and a conditional uniqueness result. In a closed linear pair, two local, conserved source laws give identical electrical motion and opposite signs for a gravitational mass difference. Retaining the qubit’s nonlinear restoring force eliminates the second law within a specified class of responses. Requiring linear cells to compose on an open path also eliminates it. Either argument leaves one ordinary energy coefficient. The measured cavity oscillations fix an exchange frequency. The gravitational calculation below uses that frequency as an input. [Illustrated paper, pages 6–7](../Hajduch_Exchange_and_Gravity.pdf) · [Exact fixtures](fixtures.json) · [Published measurement replay](measured_residuals.csv)

## The local state and the two sides of a cut

Take a small rigid circuit at rest. The reference process is a local oscillator and the endpoints are two of its phase readings. Use calibrated elapsed seconds τ in the circuit rest frame. Relative to its ground conductor, node i has magnetic flux coordinate φᵢ in webers and voltage uᵢ = dφᵢ/dτ in volts. Each node has ground capacitance Cᵢ in farads and stored potential Vᵢ(φᵢ) in joules. For an inductor, Vᵢ = kᵢφᵢ²/2 with kᵢ = 1/Lᵢ in inverse henries. One capacitor K connects the nodes. The flat-space action per second is

    L₀ = ½ C₁u₁² + ½ C₂u₂² + ½ K(u₁−u₂)² − V₁ − V₂.
    M = [[C₁+K, −K], [−K, C₂+K]],    q = M u,    M du/dτ = −∇V.
    H = ½ uᵀ M u + V = ½ qᵀ M⁻¹ q + V.

The qᵢ are conjugate charges in coulombs. Controls are fixed and loss and radiation are neglected over this interval. This lumped description applies when propagation across a component is negligible over a cycle. A transmon’s Josephson energy gives a nonlinear V₁, while the resonator mode is taken as harmonic. This is a physical model of a circuit element and a mode. The published device also contains a tuning coil, a cavity geometry, and a readout chain. [Koch et al., circuit and qubit Hamiltonian](https://doi.org/10.1103/PhysRevA.76.042319) · [Valadares et al., apparatus and controls](https://doi.org/10.1038/s41467-024-50201-7)

Write I = K d(u₁−u₂)/dτ in amperes, positive from 1 toward 2. The node equations give three signed powers in watts,

    dE₁/dτ = −u₁ I,     dE₂/dτ = u₂ I,     dEₖ/dτ = (u₁−u₂) I,
    Eᵢ = ½ Cᵢuᵢ² + Vᵢ,                       Eₖ = ½ K(u₁−u₂)².

For a cut assigning half of the capacitor energy to each side, the left outward power is (u₁+u₂)I/2. The right outward power has the opposite sign. Equally valid choices of where to cut the capacitor move its stored energy between the two ledgers. An exact midpoint step of the linear circuit gives left and right outward transfers of −756/129805 and +756/129805 in the fixture energy unit. The capacitor discharges into both nodes in that interval. Both terminal powers and the change in storage are computed separately. If an external control η changes V, the controller must deliver the additional power (∂V/∂η)dη/dτ. The closed calculation applies to the free exchange between switches.

## How a weak gravitational field enters

The [symmetric capacitor study](../tidal_coupler/README.md) resolves the vacuum gap in a prescribed axial tide. It derives the shift of the mode beat against a central clock and gives two support responses with opposite shifts at the same nominal geometry.

In a static chart with coordinate seconds t, write Nᵢ = 1 + Φᵢ/c², with Newtonian potential increasing upward. Hold the circuit at rest and ignore field gradients across each component. A possible physical rule is to evaluate each component action over its own proper interval. Using coordinate voltages dφ/dt gives kinetic terms Tᵢ/Nᵢ, a link term Tₖ/Nₖ and potential terms −NᵢVᵢ. At zero applied field, −∂L/∂Nᵢ equals Eᵢ, and −∂L/∂Nₖ equals Eₖ. At fixed conjugate charge the corresponding Hamiltonian derivatives have the same positive sign as those energies. For a uniform perturbation the energy-valued source Q is H. Restoring the existing reciprocal Newtonian field equation gives a mass Q/c², and lifting a state through ΔΦ changes its energy by Q ΔΦ/c² to first order. Rest energies of the apparatus add a common offset here. The variation gives a stationary weak monopole and passive work. Support stresses, a relativistic moving circuit and a generally covariant field equation require more dynamics. [Parent action and field conventions](../README.md)

Can flat circuit dynamics force the choice Q = H? Consider a physically local alternative on two identical *linear* nodes of ground capacitance C and stiffness k. Write d = φ₁−φ₂ and w = u₁−u₂. It follows directly from the node equations that dw/dτ = −ωₐ² d, with ωₐ² = k/(C+2K). Extra weight on the capacitor energy alone changes as the capacitor charges. Requiring a conserved completion of the form Eₖ + α d² fixes α = Kωₐ²/2. Thus

    B = ½ K [w² + ωₐ² d²],      Qλ = H + λB.

B uses only variables at the ends of the physical capacitor, vanishes with K and has units of energy. It is a candidate *gravitational response*. Its second term is distinct from stored electric energy. Adding −λ(Nₖ−1)B to the action realizes it to first order. This changes the weak source and its reciprocal response while leaving every field-free circuit trajectory intact. λ = 0 and λ = 1 give definite alternatives after the two disconnected nodes have ordinary normalization. The condition that a weak source be conserved for every isolated flat preparation is itself a physical assumption. Energy conservation alone does not impose it on every possible gravitational theory.

## One excitation and two different gravitational answers

Compare two stationary preparations within the resonant one-excitation description, (|e,0⟩ ± |g,1⟩)/√2. Both have the same probability ½ of finding the excitation on each side. Their energy differs through the interaction. The sign convention below is symmetric minus antisymmetric. A closed swap from |e,0⟩ conserves the monopole throughout its evolution for either candidate.

The linear circuit permits an independent check of the two-level approximation. Let ωₛ² = k/C, r = ωₐ/ωₛ and s = 1−r². Use orthonormal sum and difference coordinates. The Hamiltonian is Hₛ + Hₐ and B = sHₐ. An extra symmetric quantum has energy ℏωₛ, an extra antisymmetric quantum has energy ℏrωₛ. In the *bare one-excitation projection* P, constructed with the two uncoupled site impedances, the odd mode instead has incremental energy ℏωₛ(1+r²)/2. Its kinetic and potential variances have the bare oscillator values. This gives the following source gaps in units of ℏωₛ for an illustrative K/C = 39/722, or r = 19/20.

| Stationary preparation compared | ΔQ for H | ΔQ for H+B |
| --- | ---: | ---: |
| Exact linear normal modes, one extra quantum | 1−r = 1/20 | 1−r−sr = −341/8000 |
| Equal-population qubit–resonator doublet in P | s/2 = 39/800 | −sr²/2 = −14079/320000 |

Only the projected row assigns exactly one *bare local* excitation to each preparation. The exact harmonic odd mode is squeezed in the bare basis. The projection changes the ordinary gap by ℏωₛ(1−r)²/2. Weak coupling and low occupation motivate the projection. Using a nonlinear transmon calls for its own level spectrum. The numbers in this table are algebraic fixtures.

The same projected Hamiltonian gives an energy readout on the two sides. With X the bare-state exchange and Z the left-minus-right occupation, PHP = constant + jX, with j = ℏωₛs/4. Direct projection of the physical energies gives P(E₁−E₂)P = D Z with D = ℏωₛ(1+r²)/2. PEₖP commutes with PHP by exchange symmetry. For a swap seeded on the left, the left-to-right transfer, counting half-link storage, is D[1−cos(2jτ/ℏ)]/2. It reaches D joules at the first full transfer. Occupation data can resolve this oscillation’s frequency. They do not directly report the two terminal powers.

## Why the nonlinearity matters

Consider uniform-field sources Q = ½ uᵀA u + W(φ), with constant real symmetric A and a twice differentiable W. A has capacitance units, and W is an energy. This class describes an instantaneous change of linear capacitances plus an arbitrary stored potential under a weak field. The extra law above belongs to it. Allow W to depend on both nodes. No support assumption about matrix elements in the dressed or projected basis is needed.

1. Conservation for **every** closed preparation gives ∇W = R∇V with R = A M⁻¹. This follows by collecting the coefficient of the arbitrary velocity in dQ/dτ. The equivalent quantum calculation in canonical variables gives the same condition on a common smooth domain. The commutator of a constant quadratic momentum operator with a function of flux is the symmetrized first derivative. The coefficient of the first-order differential operator must vanish.
2. The two mixed derivatives of W agree. For V = V₁(φ₁)+k₂φ₂²/2 this gives R₁₂ k₂ = R₂₁ V₁″(φ₁). A qubit with two accessible values of curvature and a cavity with k₂ > 0 force R₂₁ = R₁₂ = 0. A Josephson potential −Eⱼ cos(φ₁/φ*) has the required varying curvature on any open interval around its minimum. The conservation requirement ranges over the underlying circuit states before projection to two levels.
3. A = RM is symmetric. Because M₁₂ = −K ≠ 0, both diagonal entries of R must equal one number b. Hence **Q = a + bH** on the connected domain. Energy differences remove a. This proof allows W to be nonlinear; b still requires an ordinary gravitational reference and a rule transferring that normalization to this system.

For an exact witness, add φ₁⁴/4 to the equal unit-node potentials. At φ₁ = u₁ = 1 and φ₂ = u₂ = 0 the formerly conserved B changes at −39/800 fixture energy units per time unit. The positive quartic is a convenient arithmetic example. The curvature proof also applies to the Josephson potential with its physical sign. A quantum source containing higher powers of charge, state-dependent capacitance or extra physical degrees of freedom lies outside this argument. Arbitrary spectral functions of the quantum Hamiltonian are easy conserved examples when the response class is unrestricted.

## Joining linear regions gives a second check

Take an open line of at least three linear nodes with positive shunt capacitances, positive stiffnesses V = diag(kᵢ) (here V denotes the stiffness matrix), and nonzero capacitance on each adjacent bond. Suppose each physical site or adjacent capacitor can contribute an instantaneous quadratic response involving its own terminals. Then Q = (uᵀA u + φᵀDφ)/2 with symmetric tridiagonal A and D, up to a constant. This assumes locality at the circuit terminals and a response even under time reversal in an unbiased circuit. The inverse capacitance in the canonical Hamiltonian may be dense.

Conservation for all states requires D = AM⁻¹V, or A = DV⁻¹M. For a node pair separated by two bonds, 0 = Aᵢ,ᵢ₊₂ = Dᵢ,ᵢ₊₁ Mᵢ₊₁,ᵢ₊₂/kᵢ₊₁. Applying the equation from both ends makes every bond entry of D zero, including both boundary bonds on three nodes. Symmetry of A now requires Dᵢᵢ/kᵢ to have one common value on the connected line. Again Q = a+bH. Exact elimination on two disconnected linear pairs gives four independent quadratic charges. Any nonzero joining capacitance in the four-node line leaves one. This counts quadratic terms and excludes state-independent offsets.

To transfer an **absolute** slope, the same local constitutive rule must recover each subsystem’s response as an arbitrarily weak link to a calibrated reference is removed. Continuity and recovery let the target inherit the reference’s slope with its own internal coupling held fixed. An arbitrary circuit-wide rescaling could otherwise survive. With b = 1 the two stationary states differ by ΔE/c² in predicted mass. With reciprocal coupling, a co-located target/reference frequency ratio has fractional change (ΔQ/ΔE − bᵣₑ𝒻) ΔΦ/c² between potentials, at this order. The common slope cancels. The derivation fixes the integrated monopole. Local energy-density redistributions with compensating boundary terms can still change a response to a field gradient.

## Numerical control and experimental record

The closed linear midpoint update solves the even and odd normal modes exactly for the chosen finite step. For a step h one mode advances by 2 arctan(ωh/2). The inequality 0 ≤ x−arctan x ≤ x³/3 follows by integrating x²/(1+x²). Over a fixed proper duration T split into m steps, the absolute error in the **relative phase** of the two voltage modes is at most T³(ωₛ³+ωₐ³)/(12m²) radians. At Tωₛ = 20 and m = 512 the bound is 4953/1048576 radians, below 0.005 rad. This certificate covers the undriven harmonic circuit. The source classification and projected energy gaps use exact algebra. Model error from truncating the matter states and uncertainty in measured frequencies have separate origins.

The project’s fit to the Valadares resonant swap record gives F = 13.259519 ± 0.020960 MHz (block standard error). If the fitted population frequency resolves the dressed energy gap hF and b = 1, the predicted mass difference is **(9.776 ± 0.015) × 10⁻⁴⁴ kg**. The error shown propagates the frequency fit only. The experiment measured qubit populations and cavity tomography. It supplies neither an active-mass measurement nor a constraint on λ from weighing the pair. The illustrative capacitance ratio above was never fitted to that apparatus. [Original experiment](https://doi.org/10.1038/s41467-024-50201-7) · [Archived inputs and frequency extraction](../../../quantum/energy_exchange/detuning/README.md)

All 12 measurement cases were replayed for both theories. Each has seven passes and five gaps in both preparation configurations. All metrics and pointwise residuals matched their pre-study snapshots. The CSV gives the 801 ideal-preparation records plus two rows for the alternative preparation of the same two-photon data, including units, published source, signed residual for each model and standard-theory family. A blank `observed_se` denotes an unavailable pointwise standard error. The case-specific verdict uses the original criterion. The five gaps concern two-photon yield, the 2021 neutron Ramsey transition, the moved tungsten source phase, the outgoing drive energy and the reflected-power traces. These are test outcomes under the archived apparatus assumptions. They provide no new likelihood for the gravitational law. [Signed residuals](measured_residuals.csv) · [Criteria and comparison table](../../../simulator/README.md)

From the project root, run

```sh
python3 -S -m gravity.quantum_exchange.coupler.study
python3 -S -m unittest simulator.test_circuit_source
python3 -S -m gravity.quantum_exchange.coupler.replay
python3 -S -m unittest discover -s simulator -t .
python3 -S -m unittest -v simulator.measurement_tests
typst compile --root . gravity/quantum_exchange/paper.typ gravity/quantum_exchange/Hajduch_Exchange_and_Gravity.pdf
```

The study prints the [exact rational fixtures](fixtures.json). Units can be restored by choosing C, k and a flux φ₀. The time unit is √(C/k), the voltage unit φ₀√(k/C) and the energy unit kφ₀². The replay regenerates the signed CSV. The measurement command reports the five open cases as failures.

## What this changes for Hajduch

Within this component model, an independent gravitational coefficient for coherent exchange energy would require additional structure. Keeping the qubit’s nonlinearity or requiring local linear cells to join already ties that coefficient to the rest of the circuit energy. This recovers the standard weak-field result once the common scale is fixed. It leaves the underlying computational budget, Lorentz-covariant stress, spatial propagation, and high-density evolution open. There is already a limit on what the archived tuning record can tell us about the controller. Adding a state-independent energy g(η) to the driven matter Hamiltonian leaves every population and relative phase unchanged. Yet the inferred work on an open tuning stroke shifts by g(ηfinal)−g(ηinitial). The unknown contribution cancels over a return to the same setting or in a difference between two preparations on the same control schedule. This makes differential switching work a concrete next observable. It requires the measured control waveform and the difference in the expectations of ∂H/∂η *during the stroke*. Final swap populations alone do not provide that history. [Pulse control and calibration record](../../../quantum/energy_exchange/detuning/README.md)
