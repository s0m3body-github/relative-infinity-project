# Rotation of a planar material pattern and its field

23 December 2026 · [Protocol](protocol.md) · [Local field check](local.md) · [Which rotation?](pairing.md)

## Two material coordinates

Use the [held source and retarded return](../derivation.md) in the box frame, G = c = 1. Take orthonormal vectors u, v perpendicular to a prescribed unit normal N with u × v = N. The source tensor patterns are

    X = (u uᵀ − v vᵀ)/√2
    Y = (u vᵀ + v uᵀ)/√2.

The symmetric trace-free perturbation is q₁ X + q₂ Y times a fixed spatial profile. The sense of the rotation is that of u towards v. Physical rotation by θ turns the tensor coefficients by 2θ. Each coordinate has the same calibrated spring MΩ² and inertia M. This is a deformation of a body with a stationary centre. No mass follows an assumed circular orbit. For a product profile, rotating only the tensor keeps the cubic envelope fixed.

For each pattern store its diagonal components at vertices and each off-diagonal component halfway along both corresponding axes. In each shifted direction the positive transfer has weights (1,1)/2. The signed control has (−1,9,9,−1)/16. Refer Fourier phases to the actual component sites. Their squared amplitude factors are Fᵢ = 1 − pᵢ/4 and Fᵢ = (1 − pᵢ/4)(1 + pᵢ/8)² respectively, where pᵢ = 4 sin²(kᵢh/2). No shift on an offset array gives a different physical centre. A pure single component can hide that displacement in its squared transform.

## Which planes are degenerate?

Let λ = Σ gᵢ² for the common gradient and bᵢ = gᵢ²/λ for a nonzero wave vector. Average over its independent sign changes and permutations. Sign symmetry eliminates interference between diagonal and off-diagonal patterns and between distinct off-diagonal entries. Permutation symmetry leaves a common weight D for the trace-free diagonal subspace and O for the off-diagonal subspace. The contraction in the [original derivation](../derivation.md) gives

    D = (1 + Σ bᵢ²)/4
    O = Σ (bₖ + bᵢ bⱼ) Fᵢ Fⱼ / 3

where the second sum has three cyclic terms. Define Hₐᵦ = Σᵢ Xₐ,ᵢᵢ Xᵦ,ᵢᵢ with X₁ = X and X₂ = Y. The weight matrix in the plane is

    2π × multiplicity × |f̂|² × [ O I + (D − O) H ].

The same eigenvectors work for every group. The two eigenvalues of H are (1,0) for [001], (3/4,0) for [110] and (1/3,1/3) for [111]. These are exact geometric statements. A group of axial wave vectors gives D = 1/2, O = 1/3, so equality cannot be assumed separately in every group.

**Only the body diagonals give H proportional to the identity.** To see this, put zᵢ = (uᵢ + i vᵢ)². Orthogonality gives Σ zᵢ = 0. Equality of diagonal norms and zero diagonal overlap are exactly Σ zᵢ² = 0. The polynomial with these three roots then has zero coefficients on its quadratic and linear terms. The roots have equal modulus. Since |zᵢ| = 1 − Nᵢ², all three Nᵢ² must be 1/3. Conversely three equal nonzero moduli with zero sum imply the three phases are spaced by 120°, so the sum of squares vanishes. This result is for the common-centre, cubic-symmetric response. It does not impose a preferred orientation on stars.

## Work and signed torque

At each group k use the two independent driven field amplitudes wₖ and the diagonal matrix Gₖ of positive square roots of the weight eigenvalues. Omit the zero mode after including its static inertia. With Δ the second time difference and step δ, the calibrated motion satisfies

    M (Δq + Ω²q) = Σ Gₖ Δwₖ + I 1[t=0]/δ
    Δwₖ + λₖ wₖ = Gₖ Δq.

The held state has q⁻ = q and w⁻ = w = 0. The applied impulse I is zero or ±MΩ times a positive quarter turn of q in coefficient space. Write v = (q⁺ − q)/δ and sₖ = (wₖ⁺ − wₖ)/δ. At the forward half step the conserved doubled energy is

    2E = M (v·v + Ω² q·q⁺) + Σ (sₖ·sₖ + λₖ wₖ·wₖ⁺ − 2v·Gₖsₖ).

Across the launch its increment is I·v, since the incoming velocity is zero. Let x ∧ y = x₁ y₂ − x₂ y₁. The generator of simultaneous phase rotation of these paired amplitudes has charge

    J = q ∧ (Mv − Σ Gₖsₖ) + Σ wₖ ∧ (sₖ − Gₖv).

The factor of two for a physical tensor rotation cancels when dividing 2J by 2MΩ. The initial jump is q ∧ I. Subtract the charges at consecutive half steps and apply the equations of motion. At the next undriven tick the change is

    δ Σ (Gₖ,₁₁ − Gₖ,₂₂)(v₁ sₖ,₂ + v₂ sₖ,₁).

This is a balance identity even when the change is nonzero. The model has no dynamical lattice orientation to absorb a reaction. The material contribution q ∧ v / Ω can be read independently of any identification between field amplitudes.

The [computation](turn.py) uses the retarded sine recurrence K₀ = 0, K₁ = 1 and Kⱼ₊₁ = (2 − δ²λ) Kⱼ − Kⱼ₋₁ before summing the weights. The two diagonal histories need G₁₁² and G₂₂². The mixed history needs G₁₁ G₂₂. A separate end-point Wronskian uses the odd extension of the mixed kernel on the correlation of the two acceleration histories. Phase reversal is exact for a launch along a principal tensor. At a tilted bearing even release from rest can produce a signed material rotation.

## The local measurement

For the [ten-component propagation](local.py), form S from the two tensor patterns and set B = div S, A = div B with the original staggered differences. These are matrices from two coordinates to the sites and components. The Fourier sums for the stiffness and inertia subtractions are

    C₀ = 2π Σ A† A / (2λ)
    C₁ = 2π [Σ (A† A / (2λ²) − 2 B† B / λ) − I₂].

Here A and B in the sums are Fourier amplitudes and the sums omit λ = 0. The last identity matrix is the uniform stress contribution. Obtain λ from the static field of a lattice impulse. Form the contact matrix C = 2π n³ Sᵀ S in real space with each off-diagonal component counted twice. Solve for the instantaneous acceleration using M I₂ − C − C₁. Keep both off-diagonal entries. During propagation use only finite spatial shifts in the field and the adjoint source force. The velocity wave is staggered half a step behind the density. The stress return includes the current acceleration. Compare the signed moment of this force with the change in mechanical rotation before consulting the reduced prediction.

## A test of the field generator

For exact spatial dispersion in a cube, several cubic groups j can have the same frequency. Write dⱼ, oⱼ for the full positive weights of the [001] principal components. The mixed weight for pairing separately within groups is Σ √(dⱼ oⱼ). The mixed weight for pairing the two normalized patterns across a complete frequency shell is √(Σ dⱼ Σ oⱼ). The first cannot exceed the second by Cauchy–Schwarz. The inequality is strict unless the weight distributions are proportional. In the cube, [300] and [221] first share the squared radius 9. Both readings have exactly the same diagonal weights. Changing the mixed weight therefore has no effect on the source motion or energy.

In unbounded space the spherical source transforms covariantly under simultaneous rotation of directions and tensor components. On each frequency sphere the two patterns have equal norm and transform as the original pair. For isotropic directions, ⟨Σ bᵢ²⟩ = 3/5 and ⟨D⟩ = ⟨O⟩ = 2/5. Pairing independently within cubic groups instead gives ⟨√(DO)⟩ < 2/5. It fails to rotate the directions through a continuum of angles. This gives a falsifiable discrepancy even without a mesh. [The control](pairing.py) uses the analytic spherical amplitude 945 j₄(kR)/(kR)⁴, obtained by integrating the compact polynomial against the radial sinc, with value one at zero. Its radial weight is k² dk / π. The finite cube uses 2π/L³ per wave vector.

The unbounded, isotropic control has a known rotation on the excited subspace. The periodic box still has a preferred orientation. Different frequencies on the 62-link mesh must not be silently grouped into equal-frequency shells. Converting its diagnostic charge into a physical angular momentum would require a spatial rotation generator, a local flux and a specified boundary or material reaction.
