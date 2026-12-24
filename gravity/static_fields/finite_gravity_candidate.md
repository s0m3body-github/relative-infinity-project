# A finite local law for gravity and process rates

These are the earlier static, free-fall and rotating-source models. The [Hajduch general field specification](../field_equations/hajduch_finite_gravity.md) introduces a nonlinear candidate and identifies which of the earlier clock and spatial rules can recover exact spherical vacuum GR.

The five-dimensional proposal needs a law by which matter changes spatial and computational measurements. This first candidate takes a finite arrangement of matter as input and predicts two local observations: the number of receiver cycles spanned by an incoming pulse train and the number of emitter cycles before an echo returns. Its inputs are rational numbers and counts. The solver receives no spacetime metric. Einstein gravity enters only when comparing predictions.

## Field and measurement rules

1. **Spatial and matter data.** Represent a bounded region by finitely many sites joined by links. The arrangement represents three spatial directions; the worked spherical case groups sites into shells. Each link has a positive rational weight and a baseline length. Each interior site has a nonnegative rational source strength. Fix the dimensionless attractional potential u at the boundary from the specified environment. Each connected component touches a boundary. Lengths below are in units of the distance light travels per reference cycle at zero potential.
2. **Gravitational potential.** The flux along link ij is wᵢⱼ(uᵢ − uⱼ). The sum of outgoing fluxes at each interior site equals its source strength. This is a postulated, finite conductance law. Contributions cancel on internal links when sites are grouped. The resulting rational linear system has a unique solution: its quadratic form with zero boundary variation is the sum of wᵢⱼ(xᵢ − xⱼ)² over links. It vanishes only when every variation is zero. Finite elimination determines the stationary field; the order of elimination has no physical timing meaning.
3. **Computational capacity.** Define a dimensionless cost s(u) = 1 + u + λu², with λ ≥ 0. Two identical stationary processes at sites i and j have a predicted emitted-to-received frequency comparison ν_received/ν_emitted = sⱼ/sᵢ, where emission is at i. Operationally, emit N+1 pulses separated by N emitter cycles and count the receiver's phase between the first and last arrivals. It advances by N sᵢ/sⱼ cycles. Ratios compose through intermediate sites, and reversing a stationary link gives the reciprocal. No clocks are set equal.
4. **Effect on space and signals.** Postulate that a baseline spatial segment corresponds locally to s times its baseline length. A homogeneous segment therefore costs s times as many local light-travel cycles per unit baseline length. Including the computational response gives an optical link cost hᵢⱼ(sᵢ²+sⱼ²)/2, using a symmetric endpoint average. On a specified outward path with an immediate return over the same links, the one clock at i records twice the sum of these costs divided by sᵢ. The link length response is an additional testable assumption. A clock-rate rule by itself leaves an echo prediction undetermined.

These rules supply a candidate for stationary states of the project's three spatial, one computational and one gravitational dimensions. The graph potential is a familiar discrete potential law. The clock and spatial responses are physical postulates. Their common dependence on u is the proposed connection between process speed and gravity. A universal tick or an independently evolving time coordinate is unnecessary for either protocol.

## Exact finite result

For spherical shells at rational radii a < b, choose the link weight ab/(b−a). It scales as transverse area divided by separation for close shells, and splitting a link into two preserves its total resistance in series. For a central source Q, conservation makes every shell carry Q. Thus u(a)−u(b) = Q(1/a−1/b). The inverse-radius dependence follows from the chosen spherical weights and the flux law. The angular structure and the weights themselves are assumed spatial inputs.

Take four shells at radii 1, 2, 3 and 4, source strength 1/10, outer potential zero, and λ = 1/2. Solving all node balances gives potentials (3/40, 1/40, 1/120, 0). A train spanning **3,200** inner-clock cycles spans **3,449** outer-clock cycles. A pulse reflected by the outer shell returns after **208946669/35759232** inner-clock cycles on this mesh. These are predictions for specified inputs. [Executable calculation](finite_gravity.py)

The pulse frequency ratio is unchanged by radial refinement. For the echo, monotonicity bounds every refined sum between the right- and left-endpoint sums of s². After conversion to round-trip emitter cycles their difference is at most 2h(s_inner²−s_outer²)/s_inner, where h is the largest radial spacing. Bisecting the links therefore achieves any positive rational numerical tolerance in finitely many refinements. This certifies agreement within the radial model for a fixed source and boundary. Experimental uncertainties in mass, radii and clock counts are separate.

## How a field change reaches another site

A finite alternative must also say how a disturbance travels. Give each site its last two field values and one message from each neighbour at the preceding dependency depth. With dᵢ the sum of link weights at i, postulate the reversible local update

    nextᵢ = 2uᵢ − previousᵢ + [sourceᵢ + Σⱼ wᵢⱼ(uⱼ − uᵢ)]/dᵢ.

The depth labels which messages an update depends on. Sites can process their inputs as they arrive without synchronizing clock readings. Assigning these dependencies physical durations and recovering equivalent records for moving observers are separate tasks. Holding two consecutive layers equal recovers exactly the stationary balance law. A change can cross at most one link per further dependency layer.

For example, take a line of six sites numbered 0 through 5, with unit weights and its ends held at zero potential. Prepare a stationary unit source at site 1 and transfer it to site 2. The field at detector site 4 is 1/5 initially, remains 1/5 on layers 1 and 2, and changes to 13/40 on layer 3. That is a finite prediction of which events can influence the detector. The transfer itself is prescribed here.

The field evolution also has an internal consistency check. For a fixed source, subtract its stationary field and call two successive deviations x and y. The rational quantity Σᵢ dᵢ(yᵢ−xᵢ)² + Σᵢⱼ wᵢⱼ(xᵢ−xⱼ)(yᵢ−yⱼ), counting each link once, is conserved. Substituting the update cancels the site and link contributions. It is nonnegative: rewrite the link products using the mean and difference of the two layers, then use (p−q)² ≤ 2(p²+q²) on each difference link. This is a field invariant with fixed sources and boundaries. A physical mass, momentum and energy exchange law for moving sources is still needed.

## What existing observations say about the rules

To interpret solar-system constraints we make explicit extra assumptions: link directions sample isotropic space densely, the weak isolated-source field has u = m/r with m calibrated from Newtonian gravity, and freely moving test bodies follow the effective metric seen by clocks and rulers. In isotropic spatial coordinates the squared clock factor is 1/s² and the spatial factor is s². Algebra to second order gives

    1/s² = 1 − 2u + (3 − 2λ)u² + terms of order u³
      s² = 1 + 2u + terms of order u².

In the standard parametrized post-Newtonian comparison these give γ = 1 and β = 3/2 − λ. The linear-cost candidate λ = 0 gives β = 1.5. Under this metric interpretation it conflicts with Mercury tracking: Park et al. obtained β−1 = (−2.7 ± 3.9) × 10⁻⁵ using the Cassini constraint on γ. The economical choice λ = 1/2 gives β = γ = 1. **This is calibration using known measurements.** There is no independent derivation of λ yet, and this comparison does not constitute a new fit to the spacecraft data. [Mercury result](https://dspace.mit.edu/entities/publication/376acd74-0228-439d-ba96-2fef07d91acf) · [Cassini result](https://www.nature.com/articles/nature01997)

## A measurement on which the calibrated candidate differs

Compare two stationary clocks outside a spherical source. Match the same independently calibrated mass length m and the same **circumferential radii** R, defined by circumference divided by 2π. Using the same numerical coordinate radius in different theories could create a spurious difference.

Use units m = 1. Choose network radii 2 and 4, source Q = 1 and outer potential 1/4, representing a segment of the isolated inverse-radius profile. The finite field gives u_inner = 1/2, u_outer = 1/4. The postulated isotropic spatial scale gives R = rs, hence physical radii 13/4 and 41/8. With the pulse train sent outward:

| Prediction | Squared received-to-emitted frequency ratio |
| --- | ---: |
| Finite candidate, λ = 1/2 | (41/52)² = 1681/2704 |
| Schwarzschild GR at the same two physical radii | (1−2/R_inner)/(1−2/R_outer) = 41/65 |

The candidate's **frequency ratio is about 0.724% lower**. This is an illustrative strong-field benchmark, not a reported observation. The exact rational squared difference is −123/13520. It tests the spatial scale law as well as the computational response. Such a stationary comparison would require a source compact enough to have both stations in its exterior and independent estimates of the mass and physical radii. [Schwarzschild reference solution](https://www.damtp.cam.ac.uk/user/tong/gr/grhtml/S6.html)

## Two local measurements at matched physical radii

Hold the calibrated coefficient λ = 1/2 fixed. Consider an isolated, spherical, nonrotating mass with two stationary exterior stations A (inner) and B (outer). Use the same weak-field mass length m = GM/c² and the same circumferences 2πR in both calculations. In the network u = m/r, s = 1 + u + u²/2 and R = rs. Restrict the comparison to 0 < u_B < u_A < √2, where R increases outwards. Both protocols use local records with no clock synchronization. The finite model assigns cycle counts to clock and signal events. The Schwarzschild calculation predicts the same observables from the exterior metric. [GR reference, §6.1](https://www.damtp.cam.ac.uk/user/tong/gr/grhtml/S6.html)

**Stationary frequency comparison.** Send regularly spaced pulses from A and compare them with the receiver's own clock at B. Write P for the received frequency divided by the emitted frequency and F = 1 − 2m/R. The network gives P₅ = s_B/s_A. GR gives P_GR = √(F_A/F_B). At every station the chosen cost law satisfies the exact identity

    s²F = s(s − 2u) = (1 + u + u²/2)(1 − u + u²/2) = 1 + u⁴/4.
    (P₅/P_GR)² = (1 + u_B⁴/4)/(1 + u_A⁴/4).

At fixed r_B/r_A the weak-field frequency ratios agree through cubic order. The first fractional difference is −(u_A⁴ − u_B⁴)/8. Its sign predicts a slightly lower received frequency in the finite model. This cancellation follows from the previously chosen cost and spatial rules with no new fit.

**Single-clock radial echo.** At A record the local phase between sending a pulse and receiving its immediate reflection from B. Write E for the local elapsed light distance (c times the GR emitter proper time, or the corresponding local phase times the calibrated length per cycle). The finite prediction on a specified mesh is Σ Δr(s_left² + s_right²)/s_A. The Schwarzschild prediction follows by integrating radial light propagation dR/F and converting the result to the emitter clock reading,

    E_GR = 2√F_A [R_B − R_A + 2m ln((R_B − 2m)/(R_A − 2m))].

To see where a difference arises, compare the network optical cost per unit r with the GR propagation integrand at the same R. Since dR/dr = 1 − u²/2, the integrand ratio is (1 + u⁴/4)/(1 − u²/2). The emitter's conversion contributes another factor of 1/√(1 + u_A⁴/4). In a refined network the leading fractional echo difference is therefore positive and quadratic. The average of u²/2 over the baseline interval is m²/(2r_A r_B) = u_A u_B/2. Corrections are cubic or higher at fixed r_B/r_A.

The entries below give 100 × (finite prediction / GR prediction − 1), with r_B = 2r_A. Each echo entry rounds to the displayed value for 4,096 equal radial links and every further subdivision. These are calculated differences for specified geometries.

| Inner potential u_A | Outward frequency ratio | Round-trip emitter count |
| ---: | ---: | ---: |
| 0.01 | −0.0000001172% | +0.002503% |
| 0.10 | −0.001172% | +0.25299% |
| 0.50 | −0.72377% | +6.76378% |

**Numerical certificate.** In units m = 1, the optical cost f = s² expands as 1 + 2/r + 2/r² + 1/r³ + 1/(4r⁴). The code bounds the integral term by term using the project's rational logarithm bounds. Every finite endpoint-average sum exceeds or equals that integral by convexity. For mesh spacing at most h, the excess in emitter light distance is at most 2(r_B−r_A)h² f″(r_A)/(12s_A), since f″ is positive and decreasing. Halving h reduces this bound by four. The code also tightens the logarithm and square-root enclosures with each doubling of the shell count. This gives finite termination for any positive target width at fixed endpoints. The integral is a tool for bounding the finite network's records. The program checks the enclosure against exact graph solutions and verifies a fractional echo interval width below 10⁻⁷ for each row. [Reproducible comparison](compare_static_gravity.py)

**Connection to observations.** Raising an optical clock 33 cm gives a common leading fractional rate increase gΔh/c² ≈ 3.60 × 10⁻¹⁷. Chou et al. measured (4.1 ± 1.6) × 10⁻¹⁷. For an isolated spherical Earth with u ≈ 7 × 10⁻¹⁰, the clock identity puts the separation between the predictions near (u³/2)gΔh/c² ≈ 6 × 10⁻⁴⁵ at matched mass and radii. This sets the scale of the discrimination problem in that experimental geometry. Earth's rotation, tides and external sources are outside this estimate. [Chou et al., Fig. 3](https://tsapps.nist.gov/publication/get_pdf.cfm?lang=en&pub_id=905055)

For existing spacecraft data, the corresponding observable would be the change in the round-trip signal phase along the actual moving, nonradial link. Cassini measured the two-way frequency shift as its radio path passed near the Sun. A quantitative comparison requires a finite rule for the nonradial path, station and spacecraft motion, and a treatment of tracking and plasma uncertainties. The two models should predict the same recorded samples with the same constraints on the mass and trajectory. The published first-order γ already informed the weak-field comparison above. The higher-order phase prediction would provide the separate test. [Cassini experiment](https://pubmed.ncbi.nlm.nih.gov/14508481/)

## Free fall from one event to the next

The [Newtonian two-body derivation](../mutual_fall/Hajduch_Mutual_Free_Fall.pdf) now treats the source as a moving body. It derives the interaction energy from finite shell response and bounds an onboard count between two separation records. [Exact calculations and scope](../mutual_fall/README.md)

The state of a test body is specified at a crossing of a spatial shell. Inputs are the local potential, the body's direction and its motion relative to the stationary material there. A reference process may count cycles between two events on its own path. The motion law has no time coordinate, synchronized clocks or universal update count. The shell index orders crossings along this particular path. A spatial angle can increase while the radial motion reverses.

**Local postulate.** Use m = GM/c² as the length unit, u = m/r, s = 1 + u + u²/2 and circumferential radius R/m = s/u. Write β for motion as a fraction of local light propagation, measured over the same short baseline using one local reference. For example, a local Doppler comparison can determine the relative motion. Adopt the special-relativistic local boost γ² = 1/(1−β²). In a stationary spherical field, postulate that the body carries the same two labels from one shell to the next,

    E = γ/s,                 j = (R/m) γ β_tangential.

The first specifies how local motion changes with gravitational potential. The second specifies how the direction changes with radius. A launch determines both labels from local data. The inward or outward sign is part of the initial state. These conservation rules add physics to the clock and ruler postulates. In the smooth static limit they reproduce the spatial trajectories of massive geodesics of the effective metric with clock factor 1/s and spatial scale s. This is a known fixed-energy description of motion. The finite transfer law below uses the project's particular s, whose quadratic coefficient was already calibrated. [Gibbons on spatial trajectories at fixed energy](https://arxiv.org/abs/1508.06755)

**A radial drop with a countable outcome.** Release the body from rest at A and record its speed ratio at the crossing B. The rule gives β_B² = 1 − (s_A/s_B)². At weak potential this recovers β_B² ≈ 2(u_B−u_A). The onboard phase between the two events can also be read at B. Let ℓ₀ be the distance light travels locally during one rest cycle of that reference process. The stationary local reference accumulates one cycle per ℓ₀β of path length traversed by the body, and the moving reference accumulates 1/γ as many. Its count along an element of baseline path length dℓ is therefore s dℓ/(ℓ₀ γβ). This constructs a count from spatial displacement and two local ratios.

For release at u = 0.01 and detection at u = 0.02 the predicted local β² is 0.019799076. The body's accumulated phase lies between **918.83 and 919.36 cycles** for a reference with ℓ₀ = m. Other reference wavelengths multiply the count by m/ℓ₀. To bound it even at release, put u = a + (b−a)x², where a and b are the endpoint potentials. The integrand for the dimensionless count becomes

    2√(b−a) s(a) s(u) / [u² √((1+(u+a)/2)(s(u)+s(a)))].

It is finite at x = 0. It decreases because s(u)/u² decreases and the square-root denominator increases. Right and left endpoint sums with outward integer square roots enclose the count. Their width falls to zero under bisection, including the rounding error. [Executable release and crossing](../orbits/finite_free_fall.py)

**A finite rule for the next orbital crossing.** For a nonradial orbit let φ denote spatial azimuth and w the signed radial slope, with w = −u β_radial/β_tangential. The local labels give

    w² = F(u) = [E²s(u)⁴ − s(u)²]/j² − u².

On a finite shell link take F at the two ends and midpoint and interpolate a quadratic Fᵢ. In the certified domain Fᵢ = H − k(u−C)² with k > 0. The signed pair (u,w) moves along this conic to the next crossing. One exact, reversible transfer within the link is

    u′ = C + [(1−kz²)(u−C) + 2zw]/(1+kz²)
    w′ = [(1−kz²)w − 2zk(u−C)]/(1+kz²).

Here z = tan(√k Δφ/2)/√k chooses a spatial angle within that link. Rational z gives a rational map for rational state and coefficients. Its reverse uses −z, and substitution preserves w²+k(u−C)². Adjacent links agree on the crossing slope squared. At a simple turning point the signed transfer reverses radial direction. At the matched shell samples the rule uses the original F exactly. An orbital benchmark can specify the two physical turning radii instead of a launch direction by solving F(a) = F(b) = 0 for E² and j². The code verifies that launches at either apsis recover those same labels.

**Angle certificate.** For shell width h and endpoint values F_l and F_r, the azimuth swept on a monotone branch is 2 atan(√k h/(√F_l+√F_r))/√k. Doubling the sum from apocentre to pericentre accounts for the return branch. Dividing by one full turn and subtracting one gives the advance. Integer square roots, alternating rational arctangent bounds and Machin's identity for π enclose each sum.

For the refinement guarantee let a < b denote the two turning potentials and W = (u−a)(b−u). Bound |F‴| by M on their interval. The quadratic interpolation remainder divided by W is at most δ = Mh²/[12(b−a)] for any mesh with maximum width h. Indeed the two cell endpoint factors divided by W have product at most h/(b−a), and the third factor lies within h/2 of the midpoint. The code bounds F/W below by concavity, using the upper bound on F″ and the two endpoint zeros. It checks that both F/W and Fᵢ/W exceed 1/2, where the inverse square root has derivative magnitude below 2. Integrating with the normalized weight du/(π√W), of total mass one, bounds the advance error by 2δ turns for the mesh and by 4δ between that mesh and any subdivision. This reference integral provides an error certificate for the finite transfers. Halving the mesh reduces δ by four, and the arithmetic precision increases with refinement.

**S2 comparison.** For the representative stellar orbit in the evidence record, both predictions use exactly the same two circumferences and mass. The rational station choices differ from the requested physical radii by less than one part in 10²³. Using 128 links and a target width of 0.00001 arcminute per orbit gives the following outward-rounded intervals.

| Advance between successive closest approaches | Arcminutes per orbit |
| --- | ---: |
| Finite fall, including every radial subdivision of this mesh | [12.167166, 12.167171] |
| Schwarzschild GR at the matched radii | [12.166638, 12.166639] |
| Finite fall minus GR | [+0.000527, +0.000532] |

The difference is about **0.032 arcsecond in the orbital plane**. The published 2020 uncertainty corresponds to about 2.3 arcminutes in that plane. The comparison uses representative orbital elements from the collaboration's correlated first-order fit. Translating this small model difference into an astrometric signal requires modelling the sky projection, spectroscopy, and arrival of light for each theory. The calculation establishes a signed difference with fixed coefficients for a stationary external source and negligible test mass. The role of local cycles as physical clocks, the origin of the two conservation rules, and the reaction of the source remain separate physical questions. [S2 observations](https://arxiv.org/abs/2004.07187) · [Finite GR benchmark](../../synthesis/relativity/five_component_relativity_evidence.md#finite-gr-benchmark-for-orbital-precession)

## Rotation measured by Gravity Probe B

**Measured observable.** Gravity Probe B tracked the orientation of four orbiting gyroscopes with respect to the guide star IM Pegasi. The empirical target here is the collaboration's combined, corrected west–east drift during the science mission. It includes corrections for guide-star motion and solar geodetic precession. The comparison uses the published measurement and its uncertainty. [Everitt et al., Table II](https://arxiv.org/pdf/1105.3456)

For bound matter with the common metric action, its conserved angular momentum gives the resting-frame rotation $+c\,\nabla\times\mathbf H/2$ used below. The moving-source optical field remains an independent assumption. [Constituent derivation and both GP-B axes](../orbits/geodetic/material/README.md)

The north–south measurement tests material transport around Earth’s monopole and quadrupole. It gives an independent constraint on the spin rule under the smooth metric. [Geodetic drift, orbit integration and counterexample](../orbits/geodetic/README.md)

| West–east drift | Milliarcseconds per Julian year |
| --- | ---: |
| Measured by Gravity Probe B | −37.2 ± 7.2 |
| Finite rotating-source extension, leading order | −39.2 |
| Observed minus calculated | +2.0, or +0.28 quoted standard errors |

**Inputs.** Li et al. reconstructed the orbit from onboard GPS and checked it against laser ranging. Their Fig. 4 gives the short-period mean semimajor axis as an offset in metres above 7,017 km. In the science interval the points lie near 7,018.0 km; 7,017.9–7,018.2 km brackets the plotted values. We use the rounded central value as the radius of a circular polar orbit. The star's declination is 16.84126106°. Earth's spin angular momentum is 5.86029 × 10³³ kg m²/s from the EGM2008 zero-tide geodetic estimate. None of these is inferred from the gyroscope drift. We use the tabulated G and c and the Julian year for unit conversion. [In-flight orbit, Li et al., Fig. 4](https://einstein.stanford.edu/RESOURCES/presentations/tech_reviews/sdarticle.pdf) · [GP-B guide direction and axes, Eqs. 1–4](https://inspirehep.net/files/ed750b3415a09e55686b66baab034604) · [Earth angular momentum, Table 2](https://doi.org/10.1140/epjc/s10052-024-13301-8) · [JPL constants](https://ssd.jpl.nasa.gov/astro_par.html)

**How mass motion enters a link.** In the source rest frame the project's static light cost per baseline length is n = s². Adopt the existing local Lorentz boost for each slowly moving source element and add the effects of its mass current linearly at first order. For a boost β along a link, the forward and backward costs have magnitudes (n+β)/(1+nβ) and (n−β)/(1−nβ). Their difference contains n²−1 = s⁴−1 = 4u to first order in u. The signed correction to an oriented edge in three dimensions is therefore −H·Δx, with H = 4 Σ uₖ **v**ₖ/c evaluated at the link midpoint and uₖ = GΔMₖ/(c² distanceₖ). This use of boosted static links and linear superposition for a stationary current is a new physical assumption. H has directional components on the existing spatial links. The calculation prescribes the source motion.

Send light both ways around the same small closed loop and count the difference in returns on its emitter's reference process. The spin contribution in light-length units is −2 Σ H·Δx. Reassigning one-way costs by an endpoint difference cancels around the loop. A loop rotating at angular velocity Ω has the ordinary first-order kinematic contribution 4(Ω·normal) area/c. **The gyro postulate is that a torque-free axis follows the local rotation which cancels the spin part of the return asymmetry.** Thus its signed rotation component per local cycle is (ℓ₀/2) Σ H·Δx / area, where ℓ₀ is the local light distance per cycle. A positive rotation of the axis gives a change along its rotation vector crossed with the gyro direction. This concerns the contribution that reverses with source spin. It does not calculate the geodetic drift due to the satellite's orbital motion. A closed light loop is the model's local rule; GP-B measured a material gyroscope and telescope. This coupling recovers the usual leading weak-field gravitomagnetic transport law. Its coefficient was not fitted to the GP-B result. [Schiff's gyroscope calculation](https://einstein-new.stanford.edu/content/sci_papers/papers/Schiff_PRL_Vol%204-215.pdf)

**Finite calculation for a spherical current.** For a uniform shell of radius a and an exterior observer at r, the angular moment needed in the current sum is the mean of cos θ divided by source-to-observer distance. Substitution of that distance d gives the polynomial (r²+a²−d²)/(4r²a²) on [r−a,r+a]. Its three-point Simpson sum is exact and gives a/(3r²). A rigid layer has angular momentum **J** = (2/3) M a² **ω**. Adding concentric layers gives H = 2G (**J** × **r**)/(c³r³) outside a spherically stratified rotating source. The same result holds for any subdivision into such layers with the same total angular momentum.

Use local squares of half-side hr, aligned with the radial and transverse axes. Each circulation is a sum of four signed midpoint link costs. For the normalized dipole (**Ĵ** × **x**)/|**x**|³ with |**x**| = 1, the radial response to unit radial spin is A = 2t and the transverse response to unit transverse spin is B = t − 2/(1−h²)², where t = (1+h²)⁻³ᐟ². Direct summation of the edges yields these terms. Linearity and reflection symmetry give the response for general spin as B **Ĵ** + (A−B)(**Ĵ**·**n**)**n**, with **n** the radial unit vector. Over a uniform circular polar orbit the average of (**Ĵ**·**n**)**n** is **Ĵ**/2. Four equally spaced orbital phases give this quadratic average exactly. The mean signed response is therefore D(h) = (A+B)/2. Its value increases to 1/2 under refinement. The west-axis projection is −cos(declination) in the published basis. The projected drift in radians per reporting second is

    −[G J/(c² r³)] D(h) cos(declination).

The local prediction can equivalently be reported per calibrated detector cycle. The use of a reporting year requires no shared clock phase in the model. The conversion between coordinate and detector clock rates contributes beyond the retained order in this spin term.

**Arithmetic and physical scope.** The code bounds each inverse distance by integer square roots, π by rational arctangents, and the star projection by an alternating cosine sum. Monotonicity of D(h) encloses all finer loops between the computed lower bound on D(h) and 1/2. Halving h reduces the leading width proportionally to h²; the arithmetic scale grows with refinement. For the rounded inputs, h = 1/1024 gives [−39.2198, −39.2194] mas/yr. Varying the semimajor axis across the GPS plot bracket gives [−39.222, −39.216] mas/yr. These intervals bound numerical and specified radius effects. The model treats Earth as spherical and the orbit as circular and polar. It omits higher multipoles, the detailed ephemeris and higher relativistic orders. The physically meaningful comparison is the table above. We did not refit telemetry. The leading prediction agrees with GR, so this measurement supports compatibility and does not select the 5D interpretation. Removing or reversing the source spin and checking radius scaling are mathematical checks. [Executable calculation](../orbits/finite_frame_dragging.py)

## What it would take to become a general theory

### Coverage of observed relativity

The finite candidate presently covers a test body, stationary clocks and radial light signals outside a prescribed spherical source. Several predictions have rational error bounds for these protocols. The local Lorentz boost is assumed, the quadratic cost was chosen using weak-field information, and the free-fall rules add two conservation postulates. The S2 calculation compares with a published fit at representative inputs. The signed 5D–GR separation is much smaller than that observation's uncertainty. Numerical refinement sharpens our knowledge of this separation. Its nonzero value also means the present candidate already differs from exact Schwarzschild GR. [Free-fall comparison](#free-fall-from-one-event-to-the-next)

| Milestone | Work still needed | A check that would count |
| --- | --- | --- |
| Complete a weak, stationary-field test | Derive nonradial light propagation, model the actual motion of the endpoints, and include signal-transfer and input uncertainties. | Predict a measured deflection angle or two-way radio frequency shift with fixed coefficients, including the sign and a numerical error bound smaller than the observational uncertainty. [Cassini experiment](https://pubmed.ncbi.nlm.nih.gov/14508481/) |
| Make the source dynamical | Give an event-to-event rule for matter to source gravity and respond to it, including mass currents, stresses and local exchange of energy and momentum. Show that admissible choices of update order, reference process and spatial subdivision give the same physical records to the stated tolerance. | Start with two moving masses, recover mutual attraction in the weak limit, and predict a change in a received pulse as the field changes. |
| Extend rotation to dynamical sources and radiation | The stationary spin extension reproduces the measured GP-B west–east drift to its reported precision. Derive the production and transport of the directional field when the source varies, and its energy exchange with matter. | Predict binary orbital decay or a detector signal with the coefficients fixed. [GP-B comparison](#rotation-measured-by-gravity-probe-b) · [Double Pulsar timing](https://journals.aps.org/prx/abstract/10.1103/PhysRevX.11.041050) |
| Establish the claimed range | State which source distributions, field strengths, observers and measurement protocols one finite construction covers. Prove error bounds on those observables and compare with independent data over that range. | A bound chosen from the protocol and the observational error budget before inspecting the residual. A claim extending to cosmology also requires a law for expanding matter and a comparison with its measured history. |

The stationary scalar solve is identical for opposite source spins at fixed density. The new current term gives a signed response measurable as an angle relative to a guide star. Propagation after a change of spin and feedback on the source remain open.

The absolute-rest and high-density bounce hypotheses have separate empirical targets. Matching existing relativity experiments constrains those hypotheses. Deriving either one requires additional physical content.

### Further derivations

- **Moving matter and light during a disturbance.** The free-fall rule propagates a test body in a prescribed stationary exterior. Supply the corresponding local exchanges when the source responds, including the energy and momentum carried by the field, and advance a light pulse through changing links. A concrete test is to predict the first affected return pulse in emitter cycles in the six-site example.
- **Directional geometry.** The stationary current extension gives the links a directional light cost. To predict dynamical tidal shear and gravitational radiation, derive the evolution of directional responses and relate it to the readings of a detector with two differently oriented arms. Actual detector networks already constrain polarization. [LIGO–Virgo polarization test](https://ligo.org/science-summaries/gw170814/)
- **Reference independence and error bounds.** Measuring the same pulse exchange with a different local reference process should give compatible dimensionless records after calibration. A general construction must establish this for moving observers and give a finite error certificate for the allowed protocols, including nonradial paths and uncertain inputs. The radial refinement bound is one restricted example. [Relative Infinity observational criterion](../../foundations/finite_math/relative_infinity_research_notes.md)
- **High concentration and the Big Bang.** Increasing the source in this stationary law smoothly increases s. There is no rule here that reverses matter flow. A finite matter-and-field update must conserve the relevant quantities and yield both the change from expansion to contraction and the reversal at finite concentration. The earlier closed-universe example establishes those reversals once its acceleration law is supplied. Deriving that behaviour from the local update remains open. [Local bounce example](../../foundations/five_dimensional_model/five_dimensional_process_model.md)

Run `python3 -m gravity.static_fields.finite_gravity` to reproduce both pulse comparisons and the radial refinement and branching checks. The inputs and predictions are rational. No continuum solver, field metric or external data file is an input to the finite calculation.
