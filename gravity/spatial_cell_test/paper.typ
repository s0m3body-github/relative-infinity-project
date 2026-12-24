#set document(title:"Which spatial intervals should be independent?",author:"Relative Infinity Project")
#set page(paper:"a4",margin:(x:19mm,top:18mm,bottom:18mm),footer:context text(size:9pt,fill:rgb("#475f64"))[Relative Infinity Project #h(1fr) Spatial state and stability · #counter(page).display()])
#set text(font:"Libertinus Serif",size:12pt,fill:rgb("#20373b"))
#set par(leading:.64em,spacing:.76em)
#show heading.where(level:1): it => block(below:7pt,text(font:"Noto Sans",size:21pt,weight:"bold",it.body))
#show heading.where(level:2): it => block(above:7pt,below:3pt,text(font:"Noto Sans",size:13pt,weight:"semibold",fill:rgb("#166963"),it.body))
#show link: set text(fill:rgb("#166963"))
#let sm(body)=text(size:10pt,fill:rgb("#465d61"),body)
#let tbl(..args)=table(inset:6pt,stroke:.4pt+rgb("#bdcccc"),..args)

= Which spatial intervals should be independent?
#sm[Hajduch’s finite vacuum model · Research note · 29 November 2026]

The previous finite gravity calculation carried the two transverse gravitational waves expected from general relativity. It also carried a disturbance that grew with successive updates, even after coordinate freedom was removed. The question is whether the theory gave independent status to something already determined by geometry.

Two results point to a change of starting assumptions. First, an exact algebraic test rules out selecting four tensor-wave amplitudes by a propagated rational linear constraint on the old six-amplitude update. Second, when the diagonal through a spatial cell is determined from its boundary *before* the field equations are formed, both transverse responses survive. At a shorter time step the replacement passes an all-time stability test on every nonconstant mode of a finite periodic box. The old update still fails at the same shorter step.

#image("results/comparison.svg",width:100%,alt:"Left, free-fall loop errors decrease overall as three smooth incident waves are resolved more finely. Right, the independent-edge update has growing modes at both step sizes. The flat spatial cell update has growing modes at the original step and none at half step on the tested box.")
#sm[The left panel uses a general-relativistic wave as a mathematical reference. The right panel counts numerical growth on an 8 × 8 × 8 box. Exact arithmetic independently proves both zero counts. Time-edge tilts label two distinct mesh geometries.]

== What changed
A single spatial cube contains six tetrahedra. The previous state allowed them to develop curvature around their common internal diagonal. The replacement assumes that all eight vertices of one cube admit a common flat spatial embedding to first order. The existing quadratic vacuum action is evaluated on that smaller state space and then varied. This introduces no fitted coupling, damping term or mode filter.

#pagebreak()
= The old equation has an algebraic obstruction

Consider the shortest longitudinal wave on an even periodic grid. With its constraints satisfied and coordinate freedom removed, the previous model advances six amplitudes by a rational matrix $Q$. A rational restriction preserving four independent amplitudes under time evolution would factor its characteristic polynomial into degrees four and two.

For each of the two meshes the actual degree-six polynomial is irreducible. The proof uses finite arithmetic. Reduce the positive-tilt coefficients modulo 53 and the negative-tilt coefficients modulo 11. For both resulting polynomials $f$, the remainder of $x^(p^6)$ modulo $f$ equals $x$. The greatest common divisors with $x^(p^2)-x$ and $x^(p^3)-x$ both equal one. These identities leave degree six as the only possible factor degree. The companion report gives the coefficients and the extension to a stationary rational stencil over a frequency band.

This result narrows the research. Relabeling states or adding a restriction within this class cannot recover the desired four-amplitude dynamics. Higher-order corrections with zero first variation about flat space also leave the unstable weak-field operator unchanged.

== A geometric way to count the state
For an elementary spatial cube, start with its twelve side edges and the six diagonals across its faces. These 18 boundary variations have rank 18 as functions of three-dimensional vertex displacements. Adding the body diagonal leaves the rank at 18. For changes in *squared* interval the unique relation reads
$ 2 q_"body" = sum q_"face diagonal" - sum q_"middle side". $
The last sum runs over the six edges joining a vertex with one set coordinate bit to one with two. An affine distortion into a skew parallelepiped preserves the relation. It follows from the cell geometry. The coefficients were fixed before the wave comparison.

At the original step this smaller state removes the growing purely longitudinal alternating mode. It still fails on a disturbance alternating in both the second and third spatial directions. Exact calculations put a multiplier between −2.73 and −2.72 on one tilt, and between −2.22 and −2.21 on the other. Thus even a state with the intended number of amplitudes can evolve unstably.

We then halved the entire time-edge vector on both models, holding the spatial grid and the direction of that edge fixed. This was a time-resolution control after discovering the diagonal failure. It assigns no fundamental physical duration to an update.

#align(center, image("results/cell_geometry.svg", height:42mm, alt:"The six face diagonals and six middle sides shown on separate copies of the same cube. A dashed line on both joins the opposite vertices 000 and 111."))
#sm[The dashed line connects opposite corners. Its squared-interval change equals half the difference of the two highlighted sums.]

#pagebreak()
= What passed, and how far it reaches

#tbl(columns:(2.5fr,1fr,1fr),
[*Growing sectors on the 8³ box*],[*Original step*],[*Half step*],
[Independent edges, positive tilt],[511],[511],
[Independent edges, negative tilt],[363],[119],
[Flat spatial cells, positive tilt],[7],[0],
[Flat spatial cells, negative tilt],[196],[0])
#sm[Out of 511 nonconstant Fourier wave vectors. Numerical counts use a multiplier modulus above 1 + 10⁻⁷. The shorter-step zeros also pass the exact test for repeated unit-modulus roots.]

For the replacement at half step, the exact advance on every nonconstant sector is diagonalizable with all multipliers on the unit circle. Consequently any constrained mean-zero perturbation of this particular box stays bounded for arbitrarily many updates, including a superposition without plane symmetry. The proof uses a rational representation of eighth roots of unity, exact constraint elimination, and real polynomial root counts. Transient amplification and grid dependence of the bound remain possible. On a 16³ grid, a separate numerical scan found zero growing sectors among 4,095 on each tilt.

== Is there still a wave that moves matter?
Two probes start at relative rest with respect to a central body. The calculation uses the solved geometry to transport their velocities and compare them after a fixed interval on the central oscillator. All allowed initial-state amplitudes are advanced. Later loop records are held out. We tested plus and cross polarization in three propagation directions. At 256 cells per logical period, the worst relative vector errors at the shorter step were 1.44% for the axial direction, 2.86% for a two-axis wave and 5.92% for a three-axis wave. These numbers are mathematical benchmark errors. No astronomical measurement was fitted. #link("https://arxiv.org/abs/1704.05997")[Plane-wave free fall]

== Research decision
Retire the rational-constraint route on the original update. Retain the boundary-determined spatial cell as a candidate for weak vacuum calculations under controlled time resolution. At the original cadence its unrestricted stability claim fails.

A decisive next result would be an energy bound that controls perturbations independently of mesh spacing and direction, or a counterexample at the shorter step. There is also a physical question specific to Hajduch. What selects these spatial slices and the process that sets the event interval? The present calculation assumes them. Its successes do not establish a fifth physical dimension or distinguish Hajduch from the Regge linearization it currently shares. #link("https://doi.org/10.1007/BF02733251")[Regge] · #link("https://arxiv.org/abs/1411.5672")[Lattice gravity constraints]
