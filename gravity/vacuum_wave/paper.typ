#set document(title:"Can the finite vacuum equation carry a gravitational wave?",author:"Relative Infinity Project")
#set page(paper:"a4",margin:(x:19mm,top:18mm,bottom:18mm),footer:context text(size:9pt,fill:rgb("#496267"))[Relative Infinity Project #h(1fr) Finite vacuum evolution · #counter(page).display()])
#set text(font:"Libertinus Serif",size:12pt,fill:rgb("#20373b"))
#set par(leading:.63em,spacing:.76em)
#show heading.where(level:1): it => block(below:7pt,text(font:"Noto Sans",size:21pt,weight:"bold",it.body))
#show heading.where(level:2): it => block(above:7pt,below:3pt,text(font:"Noto Sans",size:13pt,weight:"semibold",fill:rgb("#146963"),it.body))
#show link: set text(fill:rgb("#146963"))
#let muted(body)=text(size:10pt,fill:rgb("#425b61"),body)
#let tbl(..args)=table(inset:5.5pt,stroke:.4pt+rgb("#bdcccc"),..args)

= Can the finite vacuum equation carry a gravitational wave?
#muted[Hajduch’s local dynamics · Weak-field research note · 29 November 2026]

Start with a weak wave entering a finite region. Give the calculation only a short initial history of the field. Can it predict how freely falling bodies will move later? The preceding study answered that question when the tidal field was supplied everywhere. Here the interior geometry comes from solving the linearized finite gravity equation.

*Both transverse gravitational responses appear.* On one mesh, solving all the equations gives later relative-velocity predictions within 0.79–1.79% of the general-relativistic reference at 256 cells per wavelength. *The unrestricted update also admits a growing mode.* On another admissible mesh it overwhelms an initially smooth wave as the cells get smaller. Rational arithmetic proves a short-wavelength instability on both meshes.

#image("results/refinement.svg",width:100%,alt:"Left, the largest loop error declines for the negative-tilt mesh and for a two-mode restriction, but grows on the unrestricted positive-tilt mesh. Right, the quotient amplification factor exceeds one at short wavelengths on both meshes.")
#muted[Left panel uses the worst relative vector error across two arm directions and both incoming polarizations. The positive-tilt series with all modes ends at 32 cells per wavelength. Right panel shows which disturbances grow from one time slab to the next.]

== What this establishes for Hajduch
The state of the region can carry directional gravitational information through its edge intervals and deliver it to freely falling matter. A viable update also needs to keep small allowed errors under control. The present meshes fail that second requirement for unrestricted data. Hajduch’s sine and hyperbolic-sine curvature responses share their first variation at flat space with Regge gravity. This result tests that common linear sector. It gives no empirical preference between theories. #link("https://doi.org/10.1007/BF02733251")[Regge’s original formulation]

#pagebreak()
= Starting the field and reading its response

The finite lattice has three periodic spatial directions and a sequence of time slabs. Each hypercube contains 24 Lorentzian four-simplices. The two meshes differ by the sign of a spatial component of the edge joining successive layers, with their transverse and longitudinal spatial axes fixed. Their edge lengths therefore differ. Exact checks exclude null edges, triangles and tetrahedral faces in these two flat backgrounds.

Each simplex takes its metric from ten squared intervals. The discrete vacuum law balances area derivatives against the signed curvature around each triangle incident on an interior edge. Around flat space its linearization is the area gradient times the variation of the incident angle deficits. We assemble all ten-by-ten simplex contributions and identify shared edges. Translation symmetry allows the finite spatial array to be solved one longitudinal Fourier sector at a time. The reference wavelength and light speed both equal one in the reported units.

The initial wave has one of two transverse orientations, plus or cross. Integrating its weak metric along the edges of the *first* slab supplies initial data. We project them onto that slab’s discrete vacuum constraints. At each subsequent step there are 15 new interval amplitudes. Eleven independent equations determine them once four changes of vertex coordinates are fixed. All redundant equations are checked afterwards. No later metric or loop value enters the march. Linearized vertex displacement is a known freedom of Regge gravity. #link("https://arxiv.org/abs/1411.5672")[Höhn, canonical linearized Regge calculus]

== The physical comparison
The central body prepares a neighboring probe at relative rest by matching their freely falling velocities along an initial transverse arm. After a fixed number of cycles on the central reference oscillator, the velocities are compared along the later arm. This is a geometric test-body readout. The central clock’s zero and distant synchronization drop out.

Transport around this loop is computed through the solved simplices, face by face. To first order it suffices to follow the background paths. For a continuum wave with transverse strain $epsilon P f$, the reference relative velocity per unit $epsilon$ is $[dot(f)(t+D)-dot(f)(t)] P r/2$, where $D$ is the central proper interval and $r$ is the initial arm. Its sign changes in a specified way when the polarization or arm direction changes. #link("https://arxiv.org/abs/1704.05997")[Plane-wave free fall]

On the finer negative-tilt mesh, one signed transverse component pair for plus polarization is (−0.19445, +0.12786). The reference gives (−0.19694, +0.13079). The companion tables include both real quadratures of all four records. At a control resolution of 16, injecting vertex displacements or rebuilding and re-solving the globally boosted mesh changes the screen records by less than $2 times 10^(-13)$. A separate finite-difference check using the full product of face isometries agrees to $1.3 times 10^(-10)$.

#pagebreak()
= What refinement exposed

#tbl(columns:(1fr,1.55fr,1.6fr,1.7fr),
[*Cells per wavelength*],[*Negative tilt, all modes*],[*Positive tilt, all modes*],[*Positive tilt, two incoming modes*],
[16],[56.4%],[2,765%],[27.6%],
[32],[13.4%],[2.76 × 10⁶ %],[8.55%],
[64],[7.82%],[—],[9.37%],
[128],[3.27%],[—],[3.31%],
[256],[1.79%],[—],[1.94%])
#muted[Maximum relative error over the two arm vectors and the two incident orientations. These are discrepancies from a mathematical reference. They carry no observational error bars.]

The positive-tilt mesh has two incoming oscillatory modes with phase speeds approaching the benchmark. If only those two modes are excited, they predict the later readouts with decreasing error overall. Their speeds come from the discrete equations. Selecting this restricted branch is an extra assumption. The full initial-value update allows another pair of modes.

To determine whether that growth is a coordinate artifact, impose the eight constraint equations and quotient out the eight coordinate displacements on the two slices of a slab. Six independent amplitudes remain. At a wavelength of two cells the spatial translation factor is exactly −1. Every step of this calculation can then be done with rational arithmetic.

- On the positive tilt the exact characteristic polynomial of the six-dimensional advance changes sign between 2.24 and 2.25. A perturbation of the interval geometry can grow by that factor per layer.
- On the negative tilt, the reciprocal polynomial reduces to a cubic with negative discriminant. At least one reciprocal pair must lie off the unit circle. Numerical evaluation gives a largest multiplier of about 1.40 for this wavelength.
- The growth can be tracked using a combination of four squared spatial intervals that cancels all vertex displacements. Six successive readings of that combination have full rank on the alternating sector. Forcing it to vanish always would also remove the oscillatory solutions at that wavelength.

At a fixed physical duration, finer meshes undergo more updates. Short-wave contamination can therefore grow under refinement even as a smooth wave by itself approaches the reference. All eight tested combinations of tilt and time spacing admitted growth somewhere in the sampled longitudinal spectrum.

== Research decision
Keep the tensor-wave solutions as benchmarks. Before attempting source radiation, derive a local stability condition or change the finite update, then check that it propagates the gravitational constraints, preserves both tensor responses and passes the same short-wave calculation. This study uses vacuum, infinitesimal perturbations, passive probes and one direction of propagation. Matter backreaction, general nonlinear evolution, and the physical origin of the computational cadence remain open.
