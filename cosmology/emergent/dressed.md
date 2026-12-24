# Prepare a stationary scalar field with the matter

[Undressed releases](universality.md) · [Clock and force factors](universal.md) · [Momentum account](exchange.md)

The earlier reciprocal experiment starts with a free-space wave and no scalar field from its own source. Each wave starts emitting as soon as the experiment begins. Does the difference survive for matter that is already in equilibrium with its own field? Keep the same evolution law. Alter the initial data and retain both results.

## Static preparation before any time evolution

Use a periodic ring of length 128 with length 256 as an image control. Place a stationary wave in one sector with charge 4a for a of 0.60 or 0.85. Also solve for both at the same centre with distinct frequencies. Use a constant external offset b in m = 1+b+h and g = 1+η(b+h). It is a virtual probe of the matter terms. Only h enters the free scalar energy. For time evolution always set b to zero. Write \(u=e^{-i\omega t}(A+iB)\) and \(v=e^{-i\omega t}(A-iB)\) for each occupied sector. Substitution gives

    A' = −(m + g D + ω) B,     B' = (ω + g D − m) A,     D = A²+B²,
    q' = 2D,                  S = Σ[2(A²−B²)−ηD²],
    c_s² h'' = Ω² h + κ S.

On the half domain [0,L/2], set B = 0 and h' = 0 at both endpoints. Integrate q from 0 to 2a for each sector. Reflect A and h evenly, B oddly. Solve for every ω with the frozen solution as the initial guess. Report collocation error and charge. Failure to find this branch remains a reported outcome. This tests one symmetry class and is no proof of stability or uniqueness.

On a stationary branch, the derivative of the total energy at fixed charges obeys \(dE/db=\int S\,dx\). The implicit derivative vanishes by constrained stationarity. Compare the symmetric derivative with the source integral. Also differentiate the individual log frequencies and their ratio in the co-located solution. Pair a background increment of 0.002 with tolerance 10⁻⁷, then 0.001 with 10⁻⁹. Report both. This measures a response to an external perturbation, separate from a changing cosmological background.

## Dynamical test at the original calibration

Add the [same two signed gradients](universal.md) to h, vanishing field velocity and no initial boost. Match the incident profile on |x| ≤ 64 on both domains and continue by zero. Run to 24 time units. Also evolve the stationary solution on its own for 24 time units to check numerical drift. Keep each original matter observable, the response normalized with total initial rest energy as an additional diagnostic, and the original undressed comparison. The field speed is 1/2. Boost invariance of the combined object is unproved. An energy denominator need not equal inertial mass.

Decompose into the free incident solution f and the sourced field h as before, allowing nonzero h initially. In a stationary interval [−r,r] put

    p_h = −h_t h_x / κ,       T_h = (h_t² + c_s² h_x² − Ω² h²)/(2κ).

Then ∂ₜp_h + ∂ₓT_h = S h_x. Add all the matter momentum and the field momentum inside the interval. Its rate of change is the incident force on the matter minus the integral of S h_x outside and minus the outward stress difference. Keep the exterior term even if the wave tails seem small. Integrate with Simpson quadrature, at r = 8, 16, 24 and on the whole ring. Distinguish the fixed surfaces from material trajectories. The measured motions here are density and energy centroid shifts.

Use all three spacings, both primary charges, the two nonzero slopes and a zero-slope control. The wider ring and response coefficients 0.05 and 1 supplement the original 0.5. Vary η over the earlier five choices at the original density, and keep η = 0,1 for the other controls. Flag solver failures, profile charge error over 10⁻⁶, loss of a monotone quiet carrier, or a static derivative discrepancy exceeding 10⁻⁴. Retain the grid changes. A difference smaller than four times its last refinement remains unresolved. There is no fitted transition frequency, gravitational mass or universal-acceleration claim.
