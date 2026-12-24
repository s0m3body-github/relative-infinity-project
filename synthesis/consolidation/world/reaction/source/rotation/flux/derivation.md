# From the forces on the links to the angular momentum across a surface

23 December 2026 · [Protocol](protocol.md) · [Earlier tensor return](../../derivation.md) · [Two-coordinate hold and launch](../derivation.md)

## State at release

In the rest frame of the unit periodic box, each field site keeps two samples of a real amplitude. Use G = c = 1, common time step δ, pitch h = 1/n and the inherited positive operator L. Let Δ denote a centred second time difference and let a plus or minus superscript denote the next or previous sample. The compact deformation q is measured in the two principal tensor coordinates. Write v = (q⁺ − q)/δ and x ∧ y = x₁ y₂ − x₂ y₁. The material generator is Rq = (−q₂,q₁). A unit rotation of q corresponds to half that angle in physical space. Divide angular readings by MΩ and doubled energies by MΩ². This gives one unit of total angular impulse for the prescribed positive kick.

The field U contains the density channel X, momentum channels Y and stress channels Z in the order 00, 0x, 0y, 0z, xx, yy, zz, xy, xz, yz. The Y sample belongs half a tick earlier than X and Z. Define the signed inner product with weights

    β = (1/2, −2, −2, −2, 1, 1, 1, 2, 2, 2)
    ⟨U,V⟩ = 2π n³ Σ_sites Σ_c β_c U_c V_c.

These are the signed trace-reversed work weights for the trace-free stress preparation. In particular a separate channel need not have positive energy. The two columns of S are the actual sampled tensor patterns, B = div S and A = div B, with the original staggered differences. Use the complete field, including the stationary solution X = L⁻¹Aq₀ with zero mean at the hold. Initially Y and Z vanish, q⁻ = q₀, and there is no incoming wave. Then

    (Δ + L)U = F = (A q, −B v⁻, S Δq)
    (a,b,d) = 2π n³ (AᵀX/2, −2BᵀY, Sᵀ diag(1,1,1,2,2,2) Z)
    M(Δq + Ω²q) = C₁ Δq − C₀ q + a + (b⁺ − b)/δ + Δd + I 1[j=0]/δ.

The initial scalar return is C₀ q₀. This restores the stationary background to the [earlier perturbation calculation](../local.py) without changing the motion. The static matrices C₀ and C₁, including the uniform stress inertia, use the same calibration as before. Solve the term in Δd containing Δq on the left with the instantaneous contact matrix. The direct calculation advances this equation on every tick. The spectral trajectory is consulted afterwards. This material mode still represents one extended body with imposed spatial profile and a fixed centre.

## Which rotation on a lattice?

For every nonzero displacement d of the 62-link stencil let w_d be the signed Laplacian coefficient, positive for these off-centre links. The propagation and first-moment operators are

    L U(x) = h⁻² Σ_d w_d [U(x) − U(x+h d)]
    D_i U(x) = (2h)⁻¹ Σ_d w_d d_i U(x+h d).

In an unwrapped neighbourhood [L,x_i] = −2D_i. All translations commute. The generator for a pattern turning actively about unit normal N is

    G = G_orb + G_component
    G_orb = −(N × x)·D / 2.

Thus [L,G_orb] vanishes in the interior, since the antisymmetric cross product contracts two commuting D operators. This identity does not require isotropic dispersion. The position includes each channel’s half-site offset. Use the mean of the two chart positions on a link. In the interior this changes nothing because (N × d)·d = 0. Across the periodic seam the endpoint mean makes G skew when the link is traversed in reverse. A one-ended prescription failed the arbitrary-field test. The cut and all evaluations needed by the commutator stay inside the unwrapped chart. No global continuous symmetry is being assigned to the torus.

Let K act on a vector as N × vector. The component part of G acts as zero on X, KY/2 on Y and (KZ − ZK)/2 on the symmetric stress. To compare entries at different locations use the two-point average or the signed four-point interpolation in each shifted direction, with the transpose for the reverse map. This operator commutes with L and is skew in the signed product. The earlier unshifted stress preparation is retained as a physical displacement control. The measuring instrument always uses the actual component sites.

## Field storage and outgoing links

Let V consist of sites inside a centred cube, tested at the physical location of each component. Use the following quantities at the forward half step with W = (U⁺ − U)/δ.

    J_f = [⟨GU,U⁺⟩_V − ⟨U,GU⁺⟩_V] / (2δ)
    E_f = ⟨W,W⟩_V + [⟨U,LU⁺⟩_V + ⟨U⁺,LU⟩_V]/2.

E_f is the doubled field energy in this convention. For each crossing link take x inside, y = x+h d outside, counting this orientation once. Include long and diagonal links even if they skip sites. Set

    Φ(V,H) = π n³ h⁻² Σ_cross c β_c w_d [U_c(x) H_c(y) − H_c(x) U_c(y)].

The angular current uses H = GU. The doubled energy current uses H = (U⁺ − U⁻)/δ. Positive flux points out. In the formula the sum is over crossing links and channels. The same instrument separates the component contribution by using G_component alone. These currents use the bilinear boundary term of the wave equation. Local energy and angular momentum assignments can depend on that convention.

Subtract consecutive half steps and use the field equation. Interior link pairs cancel. Since [L,G] vanishes on the measured sites, the angular equation reduces to

    (J_f − J_f⁻)/δ + Φ(V,GU) = ⟨GU,F⟩.

Here the cube contains both F and GF, allowing the two source terms of the skew product to combine. The doubled energy equation has right side ⟨W+W⁻,F⟩. The two cubes therefore have identical sources. The difference of their outgoing amounts equals the decrease of the corresponding storage in the intervening region, with the outer flux taken first. The code checks this separately for energy, total rotation and component rotation.

## The torque that would require a recipient

A material reading alone omits the derivative coupling to Y and Z. Put d' = (d⁺ − d)/δ and use

    J_m = M q ∧ v
    J_int = v ∧ d − q ∧ (C₁ v + b⁺ + d')
    E_m = M (v·v + Ω² q·q⁺)
    E_int = q·C₀q⁺ − v·C₁v − q⁺·a − q·a⁺ − v·(b⁺ − b) − 2v·d'.

For example, the material term q ∧ (b⁺ − b)/δ combines with v⁻ ∧ b to give the difference of q ∧ b⁺. The stress terms q ∧ Δd − Δq ∧ d give the difference of q ∧ d' − v ∧ d. The same summation by parts gives E_int. The energy sum E_m + E_int + E_f plus accumulated energy flux changes only by the kick work I·v at launch.

Define the rotated emission F_R = (A Rq, −B Rv⁻, S RΔq). The two remaining terms in the angular equation have distinct origins.

    T_source = ⟨U, F_R − GF⟩
             = q ∧ a − v⁻ ∧ b + Δq ∧ d + ⟨GU,F⟩
    T_static = −q ∧ (C₀q) − v⁻ ∧ (C₁v⁻)
    (J − J⁻)/δ + Φ(V,GU) = q ∧ I 1[j=0]/δ + T_source + T_static
    J = J_m + J_int + J_f.

The first term checks whether rotating the field source through space gives the emission from rotated tensor coefficients. The second keeps the anisotropic part of the static subtractions. A cubic product envelope fixed in space can itself exert an orientation constraint. The stored quantity labelled torque in the evidence is the cumulative signed angular impulse from both terms in units of MΩ. The numerical balance error subtracts this contribution. Conservation without external reaction instead requires it to vanish. The finite rule has no dynamical lattice orientation to absorb an opposite torque.

## Independent calculation at the source

Use [the compact response](response.py) to measure T_source without using the flux. For each of A, B and S construct the two emission columns E, their position rotation and both component rotations in a compact chart with a zero halo. Translate all arrays by the same amount before Fourier transformation. Their common phase cancels. At each group of sign changes and permutations form

    2π Re Σ_k E(k)† β [E(k)R − (G E)(k)].

The signed source histories multiplying these columns are q, −v⁻ and Δq. The scalar field includes the initial static solution and the later drive q − q₀. Apply the sine recurrence of the [two-coordinate release](../derivation.md) before summing distinct frequencies. Contract the delayed first argument with the current source for each channel. Include the zero-frequency wave in this full field calculation. The static inverse omits its null mode. The response independently checks the coefficient of acceleration against the earlier grouped weights. It uses no source trajectory inferred from a torque measurement.

The [refinement](refinement.md) changes the orbital generator to (1 + 4b h² L)G_orb with b = α + 1/24. This cancels the leading radial error in the momentum symbol at fixed small wave vector. The coefficient is fixed by the links, before inspecting any torque improvement. It does not impose exact rotation covariance on the material. The higher-resolution calculation evaluates the integrated source discrepancy only. Its alternative orbital generator has a longer support than the original cut instrument.
