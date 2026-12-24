# Can the same finite law give the mass and the clock readings?

The first Hajduch model used one factor for a spatial ruler and the reciprocal rate of a stationary clock. It can match a small measured clock shift while assigning different enclosed masses to two spheres in the same vacuum. Here a finite radial action fixes the shell mass and clock ratio together. It implements the static spherical reduction of Einstein gravity. A separate midpoint calculation below tests the project's proposed four-dimensional curvature equation directly. The two calculations make different claims.

## Why changing a coefficient cannot save the single-factor rule

Use isotropic radius r, normalized so a distant ruler has unit scale, and set x = m/(2r), with mass length m = GM/c². In this radial convention the exact Schwarzschild spatial scale is S = (1+x)² and the stationary clock rate is f = (1−x)/(1+x). Their product is 1−x². Any common-factor rule S = s, f = 1/s instead gives fS = 1 at every radius, for every possible function s. A constant change of clock or length units cannot remove the radial variation. Thus even a polynomial of arbitrarily high degree in the common factor cannot recover both responses on an exterior interval with m > 0. This argument uses the same isotropic coordinate and the same normalization on both sides. In the original example the invariant mass discrepancy also survives a coordinate change. [Original calculation](../field_equations/hajduch_finite_gravity.md#4-a-necessary-revision-in-the-spherical-sector)

## One action for the exterior of a static spherical source

Assume vacuum between the shells, zero cosmological constant, zero rotation, a static source, and identical stationary ideal clocks. Label finitely many ordered spheres by **areal radius** R, their circumference divided by 2π. Place the inner sphere outside the material source and require R₀ > 2m. Define D as the local outward change of areal radius per proper radial length, on the positive exterior branch. It is a local ruler response; a secant across a thick shell in general gives a different number. Define f as the stationary clock rate in a common, arbitrary normalization. The operational observable is fᵢ/fⱼ, the frequency received at j relative to the emitter's proper frequency at i, measured by identical calibrated processes. A pulse train spanning N emitter cycles spans N fⱼ/fᵢ receiver cycles. Initial clock offsets cancel.

Write Mᵢ = Rᵢ(1−Dᵢ²)/2 and wᵢ = fᵢ/Dᵢ. The first is the invariant spherical mass length for a static slice. Fix one inner mass M₀ = m and one outer normalization wₙ = b > 0. For n intervals choose the finite action

$$
 I=\sum_{i=0}^{n-1} w_i(M_{i+1}-M_i)-bM_n .
$$

This choice has a known physical origin. In areal radius the static metric has radial proper length dR/D and stationary lapse f. The curvature of its spatial slice is 4(dM/dR)/R². The lapse times the proper volume of a thin shell multiplies this by 4πR²(f/D)dR. Up to a constant and a boundary term, the reduced Einstein action is therefore the integral of w dM. The finite sum takes w at the inner end of each interval. The last term permits a free outer mass and fixes its conjugate weight. The clock coupling w = f/D comes from this choice of gravity law. Conservation of a scalar mass by itself would leave f undetermined. Static symmetry is an assumption here. [Deser and Franklin, static reduction](https://arxiv.org/pdf/gr-qc/0408067) · [Misner and Sharp, spherical mass](https://doi.org/10.1103/PhysRev.136.B571)

Vary any free wᵢ by a finite increment. The coefficient of that increment is Mᵢ₊₁−Mᵢ. Vary an interior Mᵢ and the coefficient is wᵢ₋₁−wᵢ. At the outer boundary it is wₙ₋₁−b. Stationarity therefore propagates m outwards and b inwards. These independent variables cover the positive exterior branch because D is positive and R fixed. They give a unique solution, apart from the already specified clock unit,

$$
 M_i=m,\qquad D_i^2=1-\frac{2m}{R_i},\qquad f_i^2=b^2\left(1-\frac{2m}{R_i}\right).
$$

These equations give squared rates exactly on any rational exterior grid. Inserting or removing intermediate spheres preserves the mass and the clock ratio at retained spheres. A positive ratio follows by an integer square-root enclosure of the squared ratio; grid denominator ⌈1/ε⌉ suffices for absolute width ε. Solving the chain takes one pass. The construction takes a mass, radii and a clock normalization as inputs. It assumes the reduced action and requires no fitted shell-by-shell rates or setting clocks at a distance to a common reading.

**Example.** With m = 1 the physical radii 25/8, 81/16 and 289/32 are the spheres that have isotropic radii 2, 4 and 8. The solved mass lengths are 1, 1 and 1. At b = 1 the clock rates are 3/5, 7/9 and 15/17. A signal emitted at the first and received at the second has frequency ratio 27/35. The program checks the variational equations, all three rates against the independent isotropic expression, refinement, changes of clock unit, and an irrational ratio near the exterior limit. These are exact or enclosed mathematical results for specified inputs. [Run the shell calculation](hajduch_spherical.py)

**A measurable consistency condition.** Let Fᵢ be the squared frequency of identical clocks at three radii as received at one stationary reference, in common units. F is affine in 1/R. Eliminating both the mass and rate normalization gives

$$
 (F_2-F_1)(R_1^{-1}-R_3^{-1})=(F_3-F_1)(R_1^{-1}-R_2^{-1}).
$$

A test would require independently determined circumferences, common-reference frequency ratios, and a bound on rotation, motion and other departures from the ideal exterior. This relation is shared with Schwarzschild. An observational test of it has not been performed in this calculation. With conventional null propagation and freely falling test bodies in the recovered static metric, the spherical predictions also coincide with Schwarzschild. In particular, the previously quoted S2 orbital difference belongs to the original single-factor model. [Orbit calculation and 2020 measurement](../../synthesis/relativity/five_component_relativity_evidence.md#finite-gr-benchmark-for-orbital-precession)

The [Mercury study](../orbits/mercury/field.md) separately recovers this exterior at the first curvature order of the general four-dimensional equation on two tangent meshes. Its local correction solves all 15 leading edge equations. A global finite-mesh trajectory remains open.

## Local process rates without a fitted clock coefficient

Local elapsed counts survive the Mercury result. Mercury constrained a choice of how clocks, rulers and free-falling matter respond to gravity. To see what fixes the old quadratic coefficient in the repaired spherical exterior, put u = GM/(rc²), where r is the normalized isotropic radius, 0 ≤ u < 2, and set the distant clock normalization to one. The exact inverse stationary clock rate C = 1/f and ruler scale S obey

$$
 C_{\rm GR}(u)=\frac{2+u}{2-u}=1+u+\frac{u^2}{2}+\frac{u^3}{2(2-u)},
 \qquad S(u)=(1+u/2)^2 .
$$

Thus the quadratic clock coefficient is exactly ½ and the quadratic ruler coefficient is ¼ in this convention. Both follow from the reduced gravity law. Mercury helped calibrate the *earlier* common-factor model. Local clock counting by itself specifies neither coefficient. [Mercury measurement and model assumptions](../../synthesis/relativity/hajduch_einstein_measurements.md) · [Static shell derivation](#one-action-for-the-exterior-of-a-static-spherical-source)

**A different, parameter-free clock hypothesis.** Emit a regular pulse train at stationary shell i and count the cycles at stationary shell j between the first and last arrivals. Let Qᵢⱼ be this receiver count divided by the corresponding emitter count for identical calibrated clocks. Ratios compose along stationary links. Make one extra physical assumption: the ratio depends only on the difference x = uᵢ−uⱼ, even when both sites are moved to a different background potential. Fix u independently of those clock readings by a source mass and the matched spatial geometry R = r(1+u/2)². Using a potential *defined* from the logarithm of the measured clock rate would make the assumption circular.

Then Q(x+y)=Q(x)Q(y), Q(0)=1. Ordinary weak-field normalization gives Q′(0)=1. Differentiating the composition rule in y at zero gives Q′(x)=Q(x), hence Q(x)=exp(x). In the finite formulation the project’s rational polynomial enclosures evaluate this candidate to any positive requested width; reversing the pulse comparison takes the reciprocal. The exponential clock cost has quadratic coefficient ½ and cubic coefficient ⅙. The Schwarzschild clock cost above has cubic coefficient ¼. This alternative keeps the repaired spatial geometry as a hypothesis while replacing its clock coupling. It is a candidate stationary clock law. Its derivation from the general Hajduch edge law, and a consistent extension to moving matter, remain open. [Finite exponential and composition certificate](../../foundations/finite_math/relative_infinity_exponential.py)

**A three-clock discriminator.** Pick three stationary shells with independently known potentials u+d, u, u−d, with 0 < d ≤ u and u+d < 2. Send identical pulse trains from the inner to the middle shell and from the middle to the outer shell. The difference-only hypothesis gives Q₁₂/Q₂₃ = 1 exactly. Using the Schwarzschild clock factors gives

$$
 \frac{Q_{12}}{Q_{23}} - 1
 =\frac{8u d^2}{(2+u)^2[(2-u)^2-d^2]} > 0.
$$

There is no clock synchronization or fitted amplitude in this comparison. Ordinary GR also composes stationary clock ratios; the distinguishing assumption is that the two equal increments in the independently specified u give identical ratios.

**Scale in an actual clock network.** Zheng and colleagues compared five strontium ensembles spaced by 2.5 mm. Their measured fractional frequency gradient, in their sign convention, was (−12.4 ± 0.7 statistical ± 2.5 systematic) × 10⁻¹⁹ per centimetre. Their expected gradient magnitude gives an adjacent potential step d ≈ 2.725 × 10⁻¹⁹ to leading order. For one outward link from u+d to u, d(log C_GR)/du − 1 = u²/(4−u²). At Earth's approximate spherical potential u ≈ 7 × 10⁻¹⁰ the predicted single-link separation in log frequency ratio is therefore about 3.3 × 10⁻³⁸. Earth’s rotation, tides and local mass distribution are omitted in this scale estimate. The publication measured a gradient; equal height intervals do not guarantee exactly equal potential steps. The estimate establishes why that measurement cannot select between these stationary laws. [Five-ensemble measurement](https://www.nature.com/articles/s41467-023-40629-8)

## Debugging the zero-area input

The original squared interval from a tip A to either outer vertex was b = 2. The squared interval between the two outer vertices was L² = 8. Take the two displacement vectors from one outer vertex toward A and the other outer vertex. Their squared lengths are b and L² and their inner product is L²/2. Their Gram determinant is L²(b−L²/4). Its absolute value equals four times the squared proper area. Thus all 12 tip triangles, two tips times six outer pairs, have exactly zero proper area, independently of the mass, root solver or numerical precision.

Distinct vertices can span such a triangle in Lorentzian geometry. For example in flat coordinates (ct, x, y, z), put the outer vertices at (0, −1, −1, 0) and (0, 1, 1, 0), and the tip at (1, 0, 0, 1). All three vertex pairs are spacelike. Yet the displacement from the midpoint of the outer edge to the tip is lightlike and orthogonal to that edge. This is a legitimate null triangle, outside the chosen domain of the field law. The rest of the enclosing four-simplex can retain nonzero volume.

For the corrected calculation keep L² = 8 and the same source, and choose b = 5/2. Each affected triangle now has Gram determinant 4 and proper area 1. These are mathematical boundary data, with no experimental readings changed. The solver also excludes b = L²/3, which would make a tip tetrahedron null, and b = 0, which gives null tip edges.

The independent audit generates every face from the cell vertex sets and its Gram matrix from the pairwise intervals. It checks 53 unique edges, triangles, tetrahedra and four-simplices before splitting and 82 after splitting. The original geometry shows exactly the 12 null faces over the entire interval −4.35 ≤ q ≤ −4 covering the earlier examples. For b = 5/2 every checked face is non-null and every four-cell has Lorentzian signature throughout each corrected root bracket, for vacuum and for both positive-mass solutions. The audit certifies the whole bracket by bounding each determinant, a polynomial of degree at most two in q, at both endpoints and any interior extremum. Its subdivision test concerns the validity of the inherited geometry. The field equation on that geometry is a separate check below. [Run the exact face audit](../field_equations/hajduch_star_geometry.py)

## What happens when an edge of the four-dimensional solution is split?

The finite radial action does not establish that the general Hajduch edge equation reduces to it. We can test that equation itself on the four-cell example at zero cosmological constant. Bisect its timelike source edge AB at P and split each incident simplex in two, giving eight cells with the same exterior boundary. First inherit all lengths from the original flat simplices. The particle travels along AP and PB. In the unaltered geometry it accumulates exactly the same total count. P and each of the four surrounding vertices X now define an additional interior edge PX on which the field equation must hold. [Coarse geometry and matter law](../field_equations/hajduch_finite_gravity.md#3-a-nonlinear-calculation-with-a-material-source)

Write q = AB² < 0 for its signed squared interval, a = AP² = PB² = q/4, b = AX² = BX², and x = PX² = b−q/4. The only triangles incident on PX that inherit curvature are APX and PBX. Each inherits the original deficit δ and response K. All other incident triangles lie in locally flat regions of the original geometry. The particle action depends on AP² and PB², so its partial derivative with respect to PX² at fixed other edge lengths is zero.

For either curved triangle its proper area at independently varied x is one half of the square root of [(a+x−b)/2]²−ax. At the inherited orthogonal midpoint, a+x−b = 0. Each area's derivative with respect to x is √(−a)/(4√x). The new edge residual, including both triangles, is therefore

$$
 E_{PX}=\frac{\sqrt{-q}}{4\sqrt{x}}K
       =\frac{\pi\mu\sqrt{-q}}{b-q/2}.
$$

The last equality uses the solved coarse mass equation with μ = Gm_particle/c². Thus every positive source on the regular worked branch gives a strictly positive residual, where the new equation requires zero. At μ = 0.05, b = 5/2 and outer squared side 8, the inherited Hajduch residual lies between 0.06575044 and 0.06575045. The flat vacuum midpoint passes exactly. The proof applies to the Regge reference on its own sourced solution as well. The number is a dimensionless equation residual on a mathematical example.

This rules out obtaining a refined solution simply by subdividing the old geometry while leaving its event intervals unchanged. It does not decide whether a newly solved eight-cell geometry exists or whether its clock count converges under repeated refinements. Those require solving the additional edge balances while holding the external mass and boundary data fixed. [Exact residual and bounds](../field_equations/hajduch.py)

## What the remaining criticisms require

The finite static action establishes an exterior correspondence to GR. The interval variables and their coupling to physical processes still need a derivation from the five proposed components in changing, nonspherical fields. The squared-clock relation above already illustrates an obstacle to measuring a separate computational capacity. If every co-located clock rate has the same multiplicative factor, it cancels from every local frequency ratio. A distant stationary frequency measurement determines a relative total factor. To distinguish two unknown factors in that product requires a second observable that responds to them differently, or an independent determination of one. [Clock comparisons and required evidence](../../synthesis/relativity/five_component_relativity_evidence.md)

In a freely coasting laboratory the equal-wire protocol gives equal stored readings in every inertial frame under the stated symmetric launch conditions. Delayed communication does not remove that degeneracy. A preferred-rest hypothesis needs a directional amplitude and a frame fixed before examining data. The archived clock comparison already limits one such amplitude. Likewise, the known pulsar decay result borrows the GR radiation strength. To give the four-dimensional candidate its own prediction requires a consistent matter coupling and emitted energy flux, then an arrival-time comparison using masses fitted consistently in the candidate theory. [Directional data fit](../../synthesis/relativity/five_component_relativity_evidence.md#independent-fit-to-the-npl-and-ptb-ytterbium-clocks) · [Pulsar assumptions and observed decay](../field_equations/hajduch_finite_gravity.md#5-a-measured-radiation-target)

Finiteness alone cannot force a bounce. A finite state rule can contract down to a smallest volume and then stay there at every subsequent local update. Another rule with the same smallest volume can reverse the contraction. To choose between them needs a physical evolution law at the limiting density. The existing closed-universe example postulates such a reversal. Deriving its density and a measurable consequence from the same dynamics as local clocks remains open. [Bounce law and assumptions](../../foundations/five_dimensional_model/five_dimensional_process_model.md#a-mathematical-example)
