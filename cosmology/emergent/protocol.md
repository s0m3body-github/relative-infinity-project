# Emergent Cosmology 1 · A material clock and a light path

24 December 2026 · [Earlier wave law](../../synthesis/consolidation/returns/pattern/derivation.md) · [Clock and light comparison](../../synthesis/consolidation/world/expansion/standards/README.md) · [Hidden Phase](../../repo/publication/drafts/hidden-phase/README.md)

This is a separate, exploratory one-dimensional calculation. Keep the results on preparation information in Hidden Phase independent of this extension. No expansion history, Hubble rate or tabulated variation of coefficients enters the update. The new scalar, its potential and initial energy are hypotheses.

## Frozen calibration

Use two copies of the opposite-direction massive Thirring field, both in the positive-frequency rest family. For fixed speed c, mass coefficient m and interaction g, rescale the unit profile to √(m/g) times the unit solution at mx/c, mt. Write α for its shape angle. Integrating gives

    Q = 4cα/g              E = 4cm sin(α)/g
    ω = ∂E/∂Q = m cos(α)   inverse decay length = m sin(α)/c.

For an operational width use W = Q/ρ(0), with ρ = |u|² + |v|². The peak is 4m(1−cos α)/g and Wω/c = α cos α/(1−cos α). The exponential tail length gives cot α instead. A common evolving g/c generally moves two unequal charges by different fractional amounts in frequency. With fixed Q, d ln ω = d ln m − α tan α d ln(g/c). Test this frozen benchmark against evolution. The [constant-coefficient stability result](https://arxiv.org/abs/1312.1019) does not establish stability with a dynamical scalar or on a grid.

## One autonomous rule

Each site has two pairs of complex amplitudes and a real scalar φ with velocity π. Each step uses the same fixed number of nearest-neighbour channels and the same sequence of rotations. A sector has R = |u|², L = |v|², B = 2 Re(u* v). Signals and the two matter ports advance at unit characteristic speed. Add

    m = 1 + φ,    g = 1 + ηφ
    φ̇ = π,        π̇ = (1/4) φₓₓ − Ω²φ − κ Σ(B − ηRL).
    Ω = π_math/192,      κ = susceptibility × Ω².

The angular frequency Ω is a property of the scalar potential. Choosing its initial position away from its minimum supplies stored work and a time scale. It does not choose a sign of time or require a rising scale factor. The earlier energy density p_u−p_v + mB−gRL gains (π² + φₓ²/4 + Ω²φ²)/(2κ) once for the common scalar. Its local work cancels that of matter by the field equation. Record the mean longitudinal scalar stress with a minus in front of the potential term. This is only the scalar contribution in one spatial dimension. Neither a three-dimensional gravitational source nor a Friedmann acceleration equation has been introduced.

The grid uses exact half rotations of nonlinear phase and mass, matching half kicks to scalar momentum, a scalar leapfrog step and exact one-site streaming. Each force uses an invariant of the corresponding rotation. Undo in reverse with negative duration. Each field charge is preserved by construction. Monitor the total energy on every twelfth unit of time with the earlier sixth-order matter derivative and nearest-neighbour scalar gradient. Discretization need not conserve that continuous-time energy exactly. The baseline pins φ = π = 0 and omits the scalar. The main trials evolve both sectors reciprocally. No feedback is taken from a measured clock into the update.

## Preparations and events

Use identical stations separated by 48 units on a periodic network, simulated as one repeating period. This is the symmetric sector of a finite ring with multiple copies. Initial centres are at rest. Each calculation has a fixed number of sites and operations per step. The amplitudes are continuous variables evaluated in floating point. A finite-state cellular law, bit-reversible hardware and a physical upper bound on the number of operations are separate issues.

Use charges Q/4 = (0.60, 0.85) or (0.35, 0.60), and a supplementary (π/6, 0.85) comparison. The actual initial shape uses the centre value of g and the same charges up to tail truncation. For the gradient the initial wave is a preparation, not a local equilibrium. Use 24, 48, 96 cells per unit length. The main example has the first pair, φ = −0.1, π = 0, η = 0 and susceptibility 0.5. Compare the opposite sign, φ = 0, and −0.1 cos(2πx/48). Check η = 1 against η = 0 and susceptibilities 0.05, 0.5, 2. Compare the two angles in the same field. Preserve the unexcited control even if it gives the opposite sign.

Sample at quarters of a model time unit until 240. The model time is used for integration, not as the observer's clock. At the centre, an ideal coherent tap compares the phase of u+v with the delayed phase on an extra freely streaming channel. A one-way path is 48 units, a reflected path 96. This is the limit of vanishing measurement loading and an ideal prompt reflector. It imposes a nondispersive signal law, and does not assume that a massive solitary wave itself propagates at unit group speed. A density detector alone cannot provide this record. For identical stations, the measured phase at reception follows from the translated solution at that time. A shift register and a delayed phase comparison give the same reading.

* Emit when clock one reaches cycles N and N+1. Count its receiver cycles between arrivals. Separately compare the instantaneous local line at arrival with the delayed line emitted at cycle N+1/2. Their agreement requires slow variation during a cycle.
* Read the round trip in half the emitter cycles. Compare D at N = 0, 2, 4 and again for the last three such offsets allowing a complete echo. Report [D(4) − 2D(2) + D(0)] / [4D(2)]. This finite curvature measures acceleration of radar readings in material time. It is not instantaneous cosmic acceleration.
* Record how many cycles clock two makes during one cycle of clock one. Retain the largest signed fractional departure from the first interval. Compare matter widths, the frozen-profile overlaps, edge fractions and scalar stress with the same initial conditions.

## Numerical decisions

Keep every result. Flag charge drift above 10⁻⁹, departure from the positive branch, nonmonotone phase or a missing echo. Report energy error, boundary contamination, rate and shape discrepancies even when the update passes. Treat overlaps below 0.99 or charge fraction beyond one third of a period above 0.01 as localization warnings. Re-estimate the event readings at half the sample frequency. Count simultaneous evidence for early line redshift, interval stretch, growing radar distance and positive curvature only when each signed departure on the fine mesh exceeds four times its last mesh change plus four times its sampling change and 10⁻⁹. These are numerical screens, not confidence intervals. Make no empirical parity claim from a numerical pass. The artificial clocks have no atomic transition assignments.
