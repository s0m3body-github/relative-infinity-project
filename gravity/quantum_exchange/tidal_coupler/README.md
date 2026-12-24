# What must a capacitor remember in a tidal field?

At the central clock, two identical oscillators exchange energy through a pair of small vacuum capacitors. Place the capacitors symmetrically, one on either side of the clock. A cut through either vacuum gap leaves the predicted exchange frequency invariant. Moving the capacitors closer to the clock while preserving their flat capacitance changes that frequency in a tide. Even at fixed nominal positions, the stiffness of the plate supports can change the sign of the shift.

The result concerns the **passive frequency response to a prescribed external field**. It extends the project's uniform-field coupler calculation. The one-dimensional electrostatic field in each gap supplies an independent way to evaluate the local proper-time circuit rule. Both descriptions use ordinary metric coupling. [Uniform-field circuit and source assumptions](../coupler/README.md)

## Measurement and reference

Valadares and colleagues tuned a superconducting qubit into resonance with a cavity and recorded the qubit population versus pulse duration. The project's fit to the nominal resonant trace gives a swap frequency of **13.259519 ± 0.020960 MHz** (acquisition-block standard error). The detuning controls and two thermal cycles matter for that inference. This is evidence for an electrical exchange timescale. The campaign supplies neither a tidal modulation nor the plate compliance used below. [Original experiment](https://arxiv.org/abs/2312.14665) · [Archived data, fits and controls](../../../quantum/energy_exchange/detuning/README.md)

For an independent field scale, the Florence group measured a vertical gradient of **(−3.11 ± 0.01) × 10⁻⁶ s⁻²** using its atom gradiometer after unloading the tungsten cylinders. With height increasing upward, use the sign of the derivative of the downward gravitational acceleration magnitude. The illustrative apparatus below takes this value as an external input. The two campaigns measured the gravitational gradient and the electrical exchange in separate apparatuses. [Florence apparatus study, §4(f)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4173270/)

Use central proper time t and axial proper distance x in the instantaneous rest frame of a nonrotating, freely falling center. The input Γ = ∂²Φ/∂x² is constant over the device and record. Neighboring free test bodies have relative acceleration −Γx. On the axis the weak lapse relative to the center is N(x) = 1 + Γx²/(2c²), through quadratic spatial order and linear field order. External supports hold the components at the specified positions. Ground capacitances, inductors and an ideal point reference oscillator are concentrated at the center. Prepare both electrical normal modes with known relative phase at a local trigger. Read the beat phase after M cycles of that same reference. In cycles the record is M(ν₊−ν₋)/νref. A repeat at zero tide defines the shift. The geometry is reflection symmetric. A support acceleration of the center adds ax/c² to N and cancels out of the parallel capacitance to first order.

## Resolving the vacuum gap and moving the cut

Each capacitor has two equal flat plates of proper area A with axial separation s. Their gap centers are at ±d, with s/2 < d. For the rigid calculation hold A, s and d fixed. Work in the quasistatic limit with ideal leads, negligible lead storage, negligible retardation, negligible fringing, and a constant-area one-dimensional electric flux tube in each gap. The hierarchy s ≪ √A ≪ d and dimensions small compared with a mode wavelength motivate this idealization. Transverse geometry, tidal strain of the central components, self-gravity and fringing would need a three-dimensional device model for an apparatus-level prediction. In particular the finite-gap term below is exact for the flux tube.

With charge q, Gauss's law gives a local field q/(ε₀A). The central-clock voltage drop is the line integral of N times that local field. Define the electrical length I = ∫N(x) dx between the plates. The voltage is qI/(ε₀A) and the central-clock energy stored is q²I/(2ε₀A). The same result follows by summing the proper vacuum energy of each slice weighted by its lapse. With a plate-free boundary anywhere inside the gap, Gauss's law enforces the same displacement flux on either side. The two electrical lengths, voltage drops and stored energies add exactly. During a quasistatic charge change, the internal boundary power Vcut dq/dt enters the two regions with opposite signs. Shift the boundary again and the external terminal record is identical.

For either rigid gap in the pure tide,

    I = s [1 + Γ (d² + s²/12)/(2c²)].

Write m₂ = d² + s²/12 and G₂ = m₂/(2c²), in seconds squared. At zero field the combined parallel capacitance is K₀ = 2ε₀A/s. The two gaps in parallel give the central-clock capacitance K = K₀/(1 + ΓG₂). This expression is exact in the prescribed quadratic-lapse circuit. For pointlike gaps it also follows by adding the two local circuit terms (K₀/2)(u₁−u₂)²/(2N) in the parent action. The ordinary proper-time coupling supplies a common uniform-lapse response here. The parent's separate uniqueness proofs require a nonlinear element or a connected path and a restricted source class. A spatial tide also probes the second moment m₂.

## From capacitance to one clock reading

Let each central node have ground capacitance C and inverse inductance k. The capacitance matrix has diagonal C+K and off-diagonal −K, while the stiffness matrix is k times the identity. Equal voltages leave the coupler uncharged. Opposite voltages see the effective capacitance C+2K. Thus the even and odd mode angular frequencies obey

    ω₊² = k/C,       ω₋² = k/(C+2K).

Let r = ω₋(0)/ω₊, with 0 < r < 1, and νb = (ω₊−ω₋)/(2π). At fixed central reference frequency the fractional change in νb equals the fractional change in the recorded beat cycles. If f = K/K₀, the full circuit result is

    D = [νb(Γ)−νb(0)]/νb(0) = [r − 1/√(1 + (r⁻²−1) f)]/(1−r).

Differentiating at f = 1 gives ∂D/∂f = r(1+r)/2. Positive Γ and rigid plates reduce K, raise the odd frequency and reduce the beat. The even frequency and ideal central reference are fixed by construction. Quantizing these two linear normal modes gives the same frequency difference for a superposition of one even and one odd quantum.

## Which information is necessary?

**Two rigid layouts.** Give both layouts the same flat electrical components, plate areas, gaps, symmetry and clock. Put one pair at ±d and the other at ±d/2, choosing d > s so both fit. Their flat terminal actions and their uniform-lapse responses coincide. Their slopes ∂D/∂Γ differ by −[r(1+r)/2] 3d²/(8c²). Both obey the preceding internal-cut identities. Thus the electrical calibration, shared uniform gravitational coefficient and consistency across cuts together leave a tidal response undetermined. Within this rigid family the single number m₂ suffices for the specified beat record and quadratic field. A constant field and a term linear in height cannot distinguish these layouts at first order.

**Two support responses at one layout.** Keep the same zero-field plate dimensions. Allow only the relative axial plate separation to relax, fixing the centers and transverse area. Give that relative coordinate a restoring acceleration −Ω²(s′−s), with positive Ω². Static force balance against −Γs′ gives s′ = s/(1+χΓ), where χ = 1/Ω², in seconds squared. The demonstration assumes a field established adiabatically, small strain, negligible electrical backaction on the supports, and a stable positive denominator. A rigid spacer corresponds to χ = 0. The capacitance expression follows by integrating across the actual gap s′ and dividing by the flat calibration. To first order,

    ∂D/∂Γ = [r(1+r)/2] [χ − (d² + s²/12)/(2c²)].

Thus two models with χ = 0 and χ = 2G₂ have exactly opposite slopes despite the same flat electrical spectrum, nominal geometry and uniform-lapse response. Each admits energy-conserving quasistatic electrical evolution at fixed field. This counterexample uses an ordinary mechanical degree of freedom. Its stiffness could be calibrated independently by applying a differential force. Elastic contributions to frequency shifts also occur in a relativistic calculation of an optical cavity with a supporting rod. [Rätzel and colleagues](https://arxiv.org/abs/1711.11320)

For this observable, at fixed r and flat clock calibration, equality of **χ − G₂** is necessary and sufficient for equal linear tidal predictions in this family. Thus one number characterizes what the local region must communicate for this protocol. A probe of mechanical ringing, higher spatial field derivatives or the gravitational field sourced by the device asks for different information.

## Magnitude and finite precision

Use the parent circuit's illustrative r = 19/20, hence K₀/C = 39/722, and choose d = 1 cm and s = 0.1 mm. With C = 10 pF the implied plate area is approximately 3.05 mm² per gap in the ideal vacuum formula. Choose ν₊ = νref = 20 MHz, making the flat beat 1 MHz. These are design values. The measured Valadares swap is reported above with its own calibration. At the Florence gradient, the one-dimensional model gives the following rounded results.

| Capacitor centers | Support | Fractional beat shift D | Uncertainty from quoted gradient alone, linear propagation |
| --- | --- | ---: | ---: |
| ±1 cm | Rigid | +1.60258 × 10⁻²⁷ | 5.15 × 10⁻³⁰ |
| ±0.5 cm | Rigid | +4.00656 × 10⁻²⁸ | 1.29 × 10⁻³⁰ |
| ±1 cm | χ = 2G₂ | −1.60258 × 10⁻²⁷ | 5.15 × 10⁻³⁰ |

The first row amounts to an excess of 1.60 × 10⁻²¹ beat cycles in 20 million central reference cycles. A rule returning one answer for both rigid layouts must miss at least one of their model predictions by half their separation, about 6.01 × 10⁻²⁸ in fractional beat frequency. This bounds the error from discarding the layout for this specified protocol. It gives neither the probability of detecting the difference nor an accuracy estimate for a real instrument.

Run `python3 -S -m gravity.quantum_exchange.tidal_coupler.response` from the project root. The [calculation](response.py) integrates polynomial gaps in rational arithmetic and compares a whole gap with three unequal pieces. To bound D to any positive rational absolute tolerance ε it encloses the positive square root on an integer grid of scale at least 1/[ε(1−r)]. One integer square root then suffices, and subtraction in reversed endpoint order gives an interval of width at most ε. At the tabulated settings the program checks width ≤ 10⁻⁴⁸ and the agreement of the linear prediction with that interval to 10⁻⁴⁶. The enclosure applies to the specified circuit equations. The terrestrial gradient uncertainty, support response and three-dimensional field approximation have different origins.

The next empirical input for this comparison would be the variation of the device's effective capacitance under calibrated differential loading, including the leads, shunts and supports. The two-mode electrical fit alone permits both signs. The field calculation here establishes a conditional passive response. Extending it to an active gravitational source would require the stresses and energy of the complete supported device and a reciprocal field law.

The [measured-response study](../measured_response/README.md) tests the transfer of a mechanical calibration against a microwave membrane, gravitationally coupled beams and a capacitive Earth-tide gravimeter. The membrane data expose a polarity-dependent residual, and the beam record separates a successful amplitude prediction from a persistent phase discrepancy.
