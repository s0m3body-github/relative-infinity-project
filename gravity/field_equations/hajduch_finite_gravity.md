# Hajduch — a finite Einstein candidate

**Hajduch** is this project's name for a proposed finite, event-based law of gravity. A clock counts changes on its own path. A light pulse or a meeting connects records at different places. The mathematical question is whether one rule for finite loops of these events predicts the readings that we attribute to curved spacetime.

A finite four-dimensional cell network gives a candidate field equation, a nonlinear sourced example and a pulsar measurement for testing radiation. The cell geometry and the reference equation come from Regge calculus. The particular choice of finite curvature response below is a project hypothesis. Its agreement with full general relativity and its derivation from the proposed computational and gravitational components remain open. [Regge, *General relativity without coordinates*](https://doi.org/10.1007/BF02733251)

## 1. Physical records and field variables

Choose a finite, oriented collection of events and join them into Lorentzian four-simplices, each specified by five events and ten signed squared intervals. Adjacent cells agree on the six intervals of a shared tetrahedron. Write qₑ for a signed squared interval in length units squared, with signature (−,+,+,+). Require a Lorentzian Gram matrix in each cell, consistent causal orientation, and regular, non-null triangles and faces for the equations below. For a vertex chosen as origin the Gram entries are (q₀ᵢ + q₀ⱼ − qᵢⱼ)/2. These data determine lengths, areas, volumes and the change of local frame across each face. A finite patch needs specified boundary data and a matter model.

On a timelike path made of inertial segments of the cells, an ideal clock with local light length ℓ₀ per calibrated cycle records

    ΔC = Σₑ √(−qₑ)/ℓ₀.

A light path follows connected, future-directed zero-interval segments through the cells. Two paths that reunite permit a difference of their clock counts, regardless of either clock's initial zero. In the author's five-component description the three spatial components specify local directions, the computational component supplies the reference process, and relative gravitational potential can be read from stationary clock comparisons. In a changing field a single potential value does not determine the directional intervals around an event. Treating those intervals as dynamical link data is an explicit extension. The four-simplex organizes event relations and introduces no universal clock index. Explaining those link data from the five components alone is a further physical question.

## 2. The field equation

Carry a local frame once around a triangle h through its incident cells. The mismatch on return, its holonomy, acts in the two-dimensional plane normal to the triangle. Use the Lorentzian Regge sign for the deficit δₕ in the gravitational action, so a missing spatial wedge around a timelike triangle has positive δₕ. For a rotation choose the branch continuously connected to the flat loop with |δₕ| < π/2. A spacelike triangle on a causally regular loop has a signed boost rapidity. Fix the orientation of the normal-plane generator consistently when extracting the sign. [Lorentzian angles and action conventions](https://arxiv.org/abs/1908.10022) · [Lorentzian hinge geometry](https://doi.org/10.1088/1361-6382/ad37e9)

Let Aₕ be the proper area of the triangle, Vσ the proper four-volume of cell σ, Λ the cosmological constant, and Sₘ the matter action. **For every interior edge e the proposed Hajduch balance is**

$$
\boxed{
\sum_{h\supset e}\frac{\partial A_h}{\partial q_e}\,K_h
-\Lambda\sum_{\sigma\supset e}\frac{\partial V_\sigma}{\partial q_e}
=-\frac{8\pi G}{c^3}\frac{\partial S_{\rm m}}{\partial q_e}
}
\qquad
K_h=
\begin{cases}
\sin\delta_h & \text{rotation},\\
\sinh\delta_h & \text{boost}.
\end{cases}
$$

The derivatives denote local geometric weights obtained by varying just one interval while holding the others fixed. There is a finite algebraic expression for each weight. For a triangle or four-simplex of dimension k, let G be its Gram matrix and W = √|det G|/k! its proper volume. Form Bₑ from the coefficients of qₑ in the entries of G. Then ∂W/∂qₑ = W tr(G⁻¹Bₑ)/2. For rational intervals the trace is rational and only the volume needs a square-root enclosure. The right-hand side says how matter loads that edge. A point particle of mass m on a timelike segment contributes −mc√(−qₑ) to Sₘ. For a particle crossing cell interiors, extremize the sum of the segment actions over interior crossing positions with endpoints fixed. This specifies test motion in the assigned geometry. Compatibility between general matter evolution and all the gravitational balances is an outstanding constraint.

A regular two-variable subdivision now tests whether these equations can be the derivatives of a common action. At fixed boundary the sine/boost area-weighted equations have unequal cross derivatives, even after including the matter and volume terms. In the class of independent hinge functions this condition selects the signed deficit and rapidity near the tested branch. The current equation remains a phenomenological comparator. The clock readout also changes substantially on refinement. [Exact obstruction, scope and both subdivisions](../../foundations/local_dynamics/free_clock/field.md)

**Why this finite response?** For an oriented normal-plane transport matrix H the generator coefficient in (H−H⁻¹)/2 is sin δ for a rotation and sinh δ for a boost. Adjacent changes of frame can be composed before reading that coefficient. Their rational half-angle or half-rapidity parameters give exact rational products. The program assembles an edge residual from such compatible transports and geometric weights. General intervals may require outward-rounded algebraic enclosures. A rotation matrix alone cannot count complete revolutions; the small-deficit branch and causal gluing are part of the domain. [Implementation](hajduch.py)

**The discrete Einstein reference.** Replacing Kₕ with δₕ gives the Regge edge equation. It follows by varying the gravitational action (c³/8πG)(Σ Aₕδₕ − ΛΣ Vσ) plus Sₘ and the appropriate boundary term for fixed boundary geometry. The simplex Schläfli identity cancels the angle variations in that reference action. The proposed Hajduch equation directly postulates the loop response. Varying an action made by substituting sin δ or sinh δ inside Aₕδₕ would produce extra angle-variation terms. A conserved variational completion of the Hajduch response has yet to be established. [Regge](https://doi.org/10.1007/BF02733251) · [Hartle and Sorkin on boundary terms](https://web.physics.ucsb.edu/~quniverse/papers/boundary_terms_regge84-wSorkin.pdf)

**What can already be bounded.** On the same geometry with |δₕ| ≤ d < 1, each mismatch |Kₕ−δₕ| is at most d³/[6(1−d²)]. For rotations this follows from the cubic sine remainder and for boosts from the positive hyperbolic-sine series. Thus the change in one edge residual is at most that bound times Σₕ |∂Aₕ/∂qₑ| over its incident triangles. This is a local, fixed-geometry certificate. Converting it to errors on solved intervals, pulse arrivals or clock counts requires stability of the coupled system and control under refinement.

One consequence concerns weak fields. Start from a regular flat mesh and perturb its squared intervals smoothly by an amplitude ε, keeping its connectivity and causal types fixed. Each deficit is then O(ε), and the area weights stay bounded. The Hajduch and Regge residuals agree through second order in ε for the same matter law. In particular their linearized equations on that mesh coincide. An independent prediction for the energy carried by a wave still requires a flux law and a connection to measured detector or timing records.

## 3. A nonlinear calculation with a material source

Glue four four-simplices around one timelike interior edge. Its two tips and any three of four surrounding spatial vertices define one cell. Hold fixed the squared interval b from either tip to each outer vertex and the squared length L² between outer vertices. The only free squared interval is q < 0. Put a point mass with gravitational length μ = Gm/c² on this edge and take Λ = 0. This is a finite boundary-value example. Its input numbers are mathematical checks.

Each of the four interior triangles has area A = √(−qs)/2 with s = b−q/4. Projecting the edges first off the timelike edge and then off the radial direction in the triangle gives the dihedral cosine z = (s−L²/2)/(2s−L²/2). Three cells meet at each such triangle, so δ = 2π−3 arccos z. The full edge balance reduces to

    μ = [(b−q/2)/(4π√s)] K,
    K_Hajduch = √(1−z²)(1−4z²),       K_Regge = δ.

On 3L²/8 ≤ s < L²/2, z rises from −1/2 toward zero and δ rises from zero toward π/2. With 0 < b < 3L²/8 the prefactor increases with s. Exclude b = L²/4 and b = L²/3 to keep the fixed tip triangles and tetrahedra non-null. Each law then has a unique root for a source between zero and its endpoint value. The code uses a conservative common source bound. Two interior probes per iteration allow exact-rational root bracketing even if one probe hits the root. Once a sign is certified the bracket contracts by at least one third. Increasing square-root and angle precision resolves at least one of the two signs after finitely many operations.

With b = 5/2 and L² = 8, vacuum gives q = −2 exactly under both laws. With μ = 0.05 the Regge solve gives q ≈ −2.389527147 and the Hajduch solve gives q ≈ −2.396071975. Each certified bracket is narrower than 10⁻⁸ in squared-length units. The original demonstration used b = 2, L² = 8. Its reduced interior equation could be evaluated, but the Gram determinant of a tip triangle, L²(b−L²/4), vanished. The corrected example satisfies the regularity assumptions. Its two roots remain distinct on the fixed complex. [Reproduce the solve](hajduch.py) · [Result of a midpoint refinement](../static_fields/hajduch_spherical_vacuum.md#what-happens-when-an-edge-of-the-four-dimensional-solution-is-split)

## 4. A necessary revision in the spherical sector

The [finite radial action and midpoint refinement test](../static_fields/hajduch_spherical_vacuum.md) now give a static shell solution and an explicit new edge equation on bisecting the four-cell example in §3. The static solution assumes the spherical reduction of Einstein gravity. The midpoint test uses the four-dimensional candidate directly.

The original model uses u = m/r, with m = GM/c² here, and the same s = 1+u+u²/2 for a spatial ruler and a clock cost. At physical radius R = rs, the static spherical metric gives the invariant enclosed mass length M_enc = R[1−(dR/dℓ)²]/2, with radial proper length element dℓ = s dr. In empty Schwarzschild space this quantity must equal m on every shell. The original rule instead gives the exact result

    M_enc/m = 1 + u/(2+2u+u²).

At r = 2m and 4m this gives 15/13 and 45/41 respectively. The discrepancy is geometric and persists at any arithmetic precision. It explains why exact Einstein recovery requires revisiting the original single-factor rule. Its earlier clock, echo and orbit predictions still belong to that original model. [Spherical mass definition](https://doi.org/10.1103/PhysRev.136.B571) · [Original predictions](../static_fields/finite_gravity_candidate.md)

For the **exact Schwarzschild reference branch**, keep the finite radial flux giving u and assign the spatial scale S = (1+u/2)² and stationary clock factor f = (1−u/2)/(1+u/2) for 0 ≤ u < 2. Then R = rS, dR/dℓ = f and R(1−f²)/2 = m identically. Even the finite secant between distinct shells i and j has the exact value ΔR/Δr = 1−uᵢuⱼ/4. Thus rational inputs give rational stationary frequency ratios fᵢ/fⱼ on every mesh. These responses encode the known Schwarzschild exterior in isotropic coordinates. Deriving them from a sequence of solved Hajduch cells would establish a stronger correspondence. [Schwarzschild exterior](https://relativite.obspm.fr/blackholes/bholes.pdf) · [Rational shell checks](hajduch.py)

The [Mercury curvature calculation](../orbits/mercury/field.md) now extracts the leading local spherical vacuum equations from all 15 unrestricted edge directions on two meshes. It solves the five additional edge responses on Ricci-flat input. The [range reconstruction](../orbits/mercury/README.md) uses the resulting smooth exterior with conventional planetary perturbations. Global finite-cell convergence over the orbit remains open.

## 5. A measured radiation target

PSR B1913+16 is a binary in which radio pulse arrival records reveal shortening of the orbital period P. The measurement below is the timing team's fit corrected for relative Galactic acceleration. For this benchmark adopt Einstein's leading quadrupole radiation strength and balance the energy carried outward against the binary's orbital binding energy. The orbit is an adiabatically evolving Newtonian ellipse for the leading radiation calculation, with masses inferred from relativistic timing. This additional correspondence assumption supplies the radiation normalization; the nonlinear cell experiment in §3 does not derive it. [Peters and Mathews](https://doi.org/10.1103/PhysRev.131.435) · [Weisberg and Huang, Tables 2 and 3 and Eqs. 15 and 22](https://arxiv.org/pdf/1606.02744)

The orbital average has a finite evaluation. For true anomaly φ set x = cos φ. Weighting the instantaneous quadrupole power by the dwell interval on the orbit gives the polynomial

    (1+ex)² [12(1+2ex+e²) − 11e²(1−x²)] / 12.

Its angular mean is exact at six equally spaced phases because its highest harmonic is four. The six x values are 1, 1/2, −1/2, −1, −1/2, 1/2. The mean is B = 1 + 73e²/24 + 37e⁴/96. With masses in solar units and T☉ = GM☉/c³ in the timing paper's units, energy balance gives

    dP/dt = −(192π/5)(2πT☉/P)^(5/3) m₁m₂/(m₁+m₂)^(1/3) B/(1−e²)^(7/2).

The reporting variable is a dimensionless period change per unit elapsed timing reference. Observers recorded arrivals locally and used a barycentric timing model to infer it. The formula uses that model's time convention. The calculation raises the magnitude to the sixth power, bounds π by rational arctangents, and brackets a single sixth root with integers. At fixed physical inputs it terminates at any positive rational target width. The example requests 10⁻¹⁹ in dP/dt. [Executable arithmetic](../radiation/hajduch_binary.py)

| PSR B1913+16 quantity | dP/dt in 10⁻¹² seconds per second |
| --- | ---: |
| Published timing fit | −2.423 ± 0.001 |
| Published Galactic correction subtracted from that fit | −0.025 ± 0.004 |
| Published intrinsic orbital decay | −2.398 ± 0.004 |
| Finite leading-quadrupole calculation at rounded inputs | −2.402102 |

The inputs are P = 0.322997448918 days, e = 0.6171340, T☉ = 4.925490947 μs and masses 1.438 and 1.390. The authors obtained the masses using GR relations for periastron advance and the combined redshift and time-dilation timing parameter, independently of the orbital decay parameter for this comparison. The residual is +1.03 quoted observational standard errors using the displayed central values. Rounding the mass inputs matters at the last displayed digits. The finite arithmetic interval excludes input, Galactic and model uncertainties. This reproduces the scale of a measured radiative effect conditional on the GR timing and radiation assumptions. A prediction specific to Hajduch would require computing the radiation and arrival records from the finite field equations with an uncertainty small enough to distinguish them. [Published measurement and method](https://arxiv.org/abs/1606.02744)

The [radiating binary derivation](../compact_binary/README.md) now fixes the leading tensor-wave normalization from the finite field symbol and universal matter coupling on both shorter-step meshes. With an explicitly conserved weak binding stress and retarded conditions, it obtains the reaction, luminosity and one local clock record. A direct finite-cell evolution, pulsar arrival-time model and error bound remain open.

## 6. What decides the general claim

1. **Matter and conservation.** Derive a compatible matter exchange law and the discrete constraints, or exhibit an admissible finite complex and conserved source for which the proposed balances conflict. That would rule out this closure as written.
2. **Refinement and observable records.** Solve a family of complexes for the same mass and boundary observations. Track a pulse ratio and a clock-count difference as loop areas shrink. Bound the effects of cell shape, allowed refinements and initial data. The spherical mass identity in §4 supplies a coordinate-independent diagnostic.
3. **Radiation from the cells.** Compute the two directional wave responses, outgoing energy and binary orbital decay with the normalization fixed by the same matter coupling used in the static problem. Compare with measured timing or strain and propagate the nuisance-parameter uncertainties. This would connect the general candidate to the measurement in §5.

The [local tidal benchmark](../../foundations/local_dynamics/README.md) gives an explicit directional target for item 3. It specifies the composite loop transport for two transverse arms, a one-clock encounter, and the information lost by integrating two oppositely ordered tides. Its curvature is prescribed. The [vacuum wave study](../vacuum_wave/README.md) solves interior edge perturbations from a past slab, obtains the two signed transverse responses and certifies short-wave instabilities. The [spatial cell calculation](../spatial_cell_test/README.md) determines the body diagonal from the boundary before variation and proves bounded linear evolution for every nonconstant mode on an 8³ box at the tested shorter step. Stability under refinement, physical slicing and field–matter exchange remain open.

## 7. How the earlier results fit together

| Question | Result on record |
| --- | --- |
| What does “finite” buy us? | The critical-magnet calculation bounds an equilibrium threshold probability for a specified rational Curie–Weiss proxy. It illustrates the distinction between arithmetic precision and an observer's chance of detecting an event. Independent review of the general magnet bound remains open. [Relative Infinity, §§4 and 10](../../foundations/finite_math/relative_infinity_research_notes.md) |
| What is the computational component? | Two local processes can compare counts between a pair of events. The baseline specifies a bound on quantum transitions achievable for stated energy data. Identifying a common physical resource behind clocks, motion and gravity requires an independent measurement. [Process Budget Theory, §§4 and 9](../../foundations/process_budget/process_budget_theory_baseline_v1_2.md) |
| Can opposed clocks find absolute rest? | Equal wire-triggered counts follow in every coasting laboratory under special relativity. A specified dependence on the laboratory's motion would give a different test. The archived NPL/PTB comparison yielded an interval containing zero for the tested directional signal. [Wire protocol](../../synthesis/relativity/five_component_relativity_evidence.md#proposed-clock-launches-with-equal-wires) · [Archive and fit](../../synthesis/relativity/five_component_relativity_evidence.md#independent-fit-to-the-npl-and-ptb-ytterbium-clocks) |
| Which gravitational effects have measurements? | The evidence record covers raised clocks, S2 redshift and orbital precession, and the Gravity Probe B gyroscope drift. It records which local laws and measured inputs each comparison uses. Reproducing those results with one solved Hajduch geometry remains open. [Clock and orbit evidence](../../synthesis/relativity/five_component_relativity_evidence.md) · [Free fall and rotation](../static_fields/finite_gravity_candidate.md) |
| Must a collapsing universe bounce? | A specified density law produces a turning point in the closed, homogeneous dust example. Its local reference process counts forward through the reversal. The critical density, the inevitability of cosmic recollapse and an observable signature have yet to be derived from the general equation. [Cosmological example and assumptions](../../foundations/five_dimensional_model/five_dimensional_process_model.md#a-mathematical-example) |

To reproduce the new calculations from the project directory, run `python3 -m gravity.field_equations.hajduch` for the edge and spherical-shell checks and `python3 -m gravity.radiation.hajduch_binary` for the pulsar comparison. Both use the Python standard library and exact rational bounds.
