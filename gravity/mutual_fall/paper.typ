#set document(title:"When both bodies fall",author:"Relative Infinity Project",keywords:("Hajduch","finite mathematics","Newtonian gravity","free fall","recoil"))
#let ink=rgb("#203647")
#let teal=rgb("#006b62")
#let muted=rgb("#465e6a")
#set page(paper:"a4",margin:(x:21mm,top:19mm,bottom:20mm),header:context if counter(page).get().first()>1 {text(font:"Noto Sans",size:8pt,fill:muted)[Relative Infinity Project #h(1fr) When both bodies fall]},footer:context {line(length:100%,stroke:.45pt+rgb("#b3c8c3"));v(2pt);text(font:"Noto Sans",size:8pt,fill:muted)[Hajduch · Finite gravity #h(1fr) #counter(page).display()]})
#set text(font:"Libertinus Serif",size:12pt,fill:ink,lang:"en")
#set par(leading:.60em,spacing:.77em)
#show heading.where(level:1): it=>block(above:0pt,below:9pt,sticky:true,text(size:23pt,weight:"semibold",it.body))
#show heading.where(level:2): it=>block(above:7pt,below:4pt,sticky:true,text(font:"Noto Sans",size:11.4pt,weight:"bold",fill:teal,it.body))
#show link: set text(fill:teal)
#let eq(body)=block(width:100%,inset:7pt,fill:rgb("#edf4f1"),radius:3pt,body)
#let sm(body)=text(font:"Noto Sans",size:9pt,fill:muted,body)
#let micro=link.with("https://arxiv.org/abs/2209.15487")
#let regge=link.with("https://doi.org/10.1007/BF02733251")
#let discrete=link.with("https://arxiv.org/abs/1302.4513")
#text(font:"Noto Sans",size:10pt,weight:"bold",fill:teal)[HAJDUCH / FINITE MATHEMATICS]
#v(5pt)
#text(size:34pt,weight:"semibold")[When both bodies fall]
#v(3pt)
#text(size:16pt)[A finite derivation of Newtonian attraction and source recoil]
#v(3pt)
#sm[Relative Infinity Project · Research note · November 2026]

== The question
The earlier Hajduch calculation held a spherical source fixed and postulated a conserved energy for a falling body. Can a field sourced by *both* masses supply their motion? We derive a weak-field answer in three steps. Spherical flux and scale symmetry determine the radial field up to one normalization. A shared energy couples both bodies to that field. Finite differences of the solved energy then determine their opposite impulses. Release from rest gives
#eq[$ v_"rel"^2=2G(m_1+m_2)(1/r_B-1/r_A). $]
Here $r_A$ is the separation at release and $r_B$ at detection. Relative speed refers to the rate of closure. Each mass also has a definite speed relative to their centre of mass. Their speeds add to the closing speed in Newtonian kinematics. A single local reference process can supply the elapsed count to this order.

#figure(image("recoil.svg",width:90%),caption:[An arithmetic example with mass ratio 2 to 1. During a drop from separation 6 to 3, the heavier body travels one length unit and the lighter travels two. Positions refer to their common centre of mass.])

== What supplies the physics?
The result assumes weak fields, slow radial motion, universal coupling of gravitational potential to inertial mass, and an isotropic, linear field with one radial flux channel. The measured gravitational constant $G$ sets the strength. No drop speed or recoil measurement is used to choose a parameter. The finite four-dimensional cell equation supports the expected weak-response scaling. Obtaining the full three-dimensional static response with a controlled refinement error from that equation remains open. The worked example is a calculation in chosen units.

#pagebreak()
= 1. From the cells to a radial field
Use an inertial barycentric reference frame at Newtonian order. Write $Psi$ for the positive attractional potential, in units of speed squared, and $u=Psi/c^2$. An ideal clock at rest has rate factor $f=1-u+O(u^2)$ in the project’s weak-field models. The existing material rule assigns action $-m c$ times proper length. Over a reference interval $delta t$, its action per interval duration for a slow body is
$ -m c^2 f sqrt(1-v^2/c^2)=-m c^2+ m v^2/2+m Psi+O(m c^2 epsilon^2), $
where $epsilon=max(abs(u),v^2/c^2)$. Velocity may be evaluated using the leading Euclidean distance and reference time at this accuracy. This gives kinetic energy $m v^2/2$ and potential energy $-m Psi$ with the same mass. The universal proper-length coupling is a physical assumption. The reference interval can be realized by an oscillator.

== A consequence of the four-dimensional equation
Set the cosmological term to zero. At a regular flat mesh both of Hajduch’s curvature responses, sine for rotations and hyperbolic sine for boosts, have derivative one at zero deficit. With fixed boundary geometry, the linearized edge matrix is the Regge Hessian $H_(e e')=sum_h ((partial A_h)/(partial q_e))((partial delta_h)/(partial q_(e')))$ in the project’s signed conventions. This uses the flat deficits and the Regge variational identity. On an invertible, gauge-fixed subspace its inverse is symmetric. For worldline source vectors $b_a=(1/m_a)(partial S_a)/(partial q)$, their mutual response is proportional to $b_1^T H^(-1)b_2=b_2^T H^(-1)b_1$. #regge[Regge (1961).]

Now scale *all* lengths and the reference interval by $lambda$ on the same mesh. Areas and squared intervals scale as $lambda^2$, deficits are dimensionless, and each worldline action per mass scales as $lambda$. Thus $H$ scales as $lambda^(-2)$, $b$ as $lambda^(-1)$, and the bilinear action response is invariant. Per unit reference duration it scales as $lambda^(-1)$. This compares similar patches with correspondingly scaled boundaries. It leaves angular dependence, the static projection and normalization undetermined.

== Which shell weights have that symmetry?
Let $R(a,b)>0$ be potential drop per unit outward flux for a vacuum shell from radius $a$ to $b$. Adopt series addition upon inserting a shell and $R(lambda a,lambda b)=R(a,b)/lambda$. The latter also follows for an isotropic length-over-area resistance under similarity in three dimensions. Put $F(x)=R(1,x)$, with $x>1$ in fixed length units. Decompose the shell from 1 to $x y$ once at $x$ and once at $y$. Then $F(x)+F(y)/x=F(y)+F(x)/y$. Therefore $F(x)/(1-1/x)$ has one positive value for all $x>1$. This fixes the resistance up to its normalization.
#eq[$ R(a,b)=C(1/a-1/b). $]
The proof works on rational radii and ratios using finite operations. Absorb $C$ into the flux calibration $G$. The resulting conductance $a b/(b-a)$ is exactly the weight used by the existing radial solver. A field in which angular modes also carry boundary information needs a separate reduction to this scalar channel.

#pagebreak()
= 2. Deriving the interaction energy
On a finite graph with grounded boundary, define the weighted Laplacian $L$ by $(L Psi)_i=sum_j w_(i j)(Psi_i-Psi_j)$. Assign to each body a normalized distribution over sites, $S_a$, and set $rho=m_1 S_1 + m_2 S_2$. Take the energy
$ cal(E)(Psi)=(1/(2G)) sum_(i j " links") w_(i j)(Psi_i-Psi_j)^2-rho^T Psi . $
Count each undirected link once. Stationarity gives $L Psi=G rho$. Substitution gives $cal(E)_*=-G rho^T L^(-1)rho/2$. The cross term occurs twice inside the quadratic form. Its coefficient in the solved energy is $-G m_1 m_2 S_1^T L^(-1) S_2$. Each mass now helps determine the field that acts on the other. The positive energy of the field alone and the negative source couplings both enter the balance.

== A three-dimensional realization with finite self energies
Take two disjoint rigid, uniform thin spherical shells of radii $a_1,a_2$ whose centres are separated by $r>a_1+a_2$. Assume linear superposition, translation and rotation symmetry, and an isolated exterior. The radial law on page 2 gives a unit-source exterior potential $1/d$ up to an additive reference. Spherical flux balance also gives a constant interior potential, continuous at the source surface. Thus the self response on shell $i$ is $1/a_i$.

The other shell samples the exterior of the first. On a shell of radius $a$ whose centre is a distance $r$ from a point, $d^2=r^2+a^2-2r a cos theta$. A band bounded by distances $l,h$ has area fraction $(h^2-l^2)/(4r a)$ and mean inverse distance $2/(h+l)$. For the latter identity the area element is proportional to $d space dif d$, which cancels $1/d$ in the weighted mean. Equivalently, bounding $1/d$ by its two endpoint values on a finite partition brackets the answer, with width at most the maximum band width divided by $(r-a)^2$. Summing the exact band contributions telescopes to $[(r+a)-(r-a)]/(2r a)=1/r$. The mean is independent of shell size.

For these two uniform sources the matrix mapping source strengths to shell-averaged potentials, apart from $G$, is
$ K=mat(1/a_1, 1/r;1/r, 1/a_2). $
It is positive definite for disjoint shells. For these sources it has an exact finite realization. Set $L=K^(-1)$, take one link of weight $-L_(1 2)$ between the bodies and a link of weight $sum_j L_(i j)$ from each body to a grounded node. All three weights are positive. The executable solves this graph afresh at each separation and evaluates the field and source energies. The two-node reduction reproduces the shell averages. The potential across either surface can vary with direction.

#eq[$ cal(E)_*(r)=-G m_1^2/(2a_1)-G m_2^2/(2a_2)-G m_1 m_2/r. $]
The first two contributions are constant as the centres move. This exact static reduction presumes rigid profiles and field equilibration. A generic three-dimensional mesh has its own boundary and discretization errors.

#pagebreak()
= 3. Free fall, recoil and a local count
Let $r_0>r_1$ be successive separation records. The available work is $cal(E)_*(r_0)-cal(E)_*(r_1)$. Dividing by the distance closed gives the magnitude of the inward force across the finite step.
$ F_"step"=G m_1 m_2/(r_0 r_1). $
It lies between the two endpoint inverse-square forces. The two relative displacements enter with opposite signs because the energy depends only on separation. A discrete work-preserving motion law applies impulses $±F_"step" Delta t$ and advances each position by its mean endpoint velocity times $Delta t$. Since $Delta(p^2/(2m))=(p_1+p_0) Delta p/(2m)$, kinetic and field–matter energy balance exactly, and total momentum is conserved. This is a finite discrete-gradient choice for the motion. #discrete[McLachlan and Quispel (2014).]

Release from rest gives $m_1 v_1+m_2 v_2=0$ and kinetic gain $G m_1m_2(1/r_B-1/r_A)$. Eliminating the two momenta gives the relative speed on page 1. The individual speed magnitudes are $m_2 v_"rel"/(m_1+m_2)$ and $m_1 v_"rel"/(m_1+m_2)$. The squared speeds at any retained crossing are invariant under insertion of additional crossings. In the test-mass limit the lighter body recovers the earlier model’s leading $v^2/c^2=2(u_B-u_A)$. For nonzero test mass, its acceleration toward the source is $G m_1/r^2$ in the instantaneous limit, whereas their closing acceleration is $G(m_1+m_2)/r^2$.

== Read one oscillator between two events
One body starts its local reference at release and records the count when the centre separation reaches the detector threshold. Distances can be inferred by calibrated two-way ranging with the same observer. At Newtonian order the oscillator of frequency $nu$ advances by $nu Delta t$. To interpret an actual readout, signal transit and trigger delays need correction. Relativistic differences between clock rates enter beyond this calculation. No remote clock offsets are needed.

Set $A=r_A$, $D=A-r_B$, $k=G(m_1+m_2)$, and parameterize a finite set of crossing radii by $r(x)=A-D x^2$, $0<=x<=1$. The release speed is exactly zero. On a step from $x$ to $y$, the mean-speed rule gives $Delta t=2(r(x)-r(y))/(v(x)+v(y))$. Substituting the solved speeds bounds the count between $(y-x)g(y)$ and $(y-x)g(x)$, where $g(x)=nu sqrt(2 D A r(x)/k)$. Indeed the elapsed count per unit $y-x$ is a weighted harmonic mean of the two endpoint values of $g$. The bound applies to every subdivision of the same cell.

On $n$ equal cells the width of the two exact endpoint sums is $(g(0)-g(1))/n$. Integer square roots on a grid of scale $S$ add at most $2/S$ to that width. The code chooses both integers before summing, for any positive rational tolerance. For masses 2 and 1, $G=1$, radii 6 to 3 and $nu=1$ in consistent units, the closing speed is 1. The individual speeds are $1/3$ and $2/3$. At requested width 0.001 the count is enclosed in *[7.712013, 7.712764]* after rounding outward. The independent Newtonian integral gives $3+3pi/2$ for comparison. These are arithmetic examples.

#pagebreak()
= 4. Letting a moving body change the field
The quasistatic graph eliminates the field at each separation. To test feedback with a finite propagation delay, keep an independent potential $Psi_i$ at each free site. Let $h$ be the local reference interval of the example and $I_i>0$ a field inertia. Set $V=cal(E)(Psi,x)$ from page 3 with position-dependent source weights. A finite action assigns each layer the increment
$ sum_a m_a abs(Delta x_a)^2/(2h) + sum_i I_i (Delta Psi_i)^2/(2h) -h V(Psi,x). $
Varying two adjacent increments gives the centred second differences
$ I_i Delta^2 Psi_i / h^2 = rho_i - (L Psi)_i/G, quad
   m_a Delta^2 x_a / h^2=m_a sum_i Psi_i nabla S_(a i)(x_a). $
The very same term deposits the source and accelerates it. Setting $I_i=h^2 sum_j w_(i j)/G$ at the chosen sampling interval recovers the project’s earlier field update for fixed sources. Field inertia sets a propagation scale. The line example uses one fixed reference cadence and a fixed mesh. Recovering observer-independent event ordering and gravitational propagation speed from local clocks is a separate problem.

== A feedback calculation in exact fractions
Use sites 0 through 8, unit links, grounded ends, $G=1$, $h=1/20$, and $h^2/I_i=1/2$. Two free masses 2 and 1 start at $9/4$ and $23/4$ at centred rest. Each body deposits its mass at its two adjacent sites with linear interpolation. Within a cell its acceleration is simply the difference between its two endpoint potentials in these units. Initialize the field in equilibrium with both bodies. In a control calculation hold the first body in place with an external support. Use the same field rule and release the second body in both runs.

#figure(image("response_path.svg",width:98%),caption:[Earliest differences between the free-source and held-source runs along the shortest route to the second body. Source deposition reads the position at the same layer.])

Both free bodies move inward on the first step. The field at site 5 first differs between runs at layer 4, and the second body’s position first differs at layer 5. Every step uses finite rational operations and only neighbour field values. The line with fixed boundaries has grid-dependent self forces and exchanges momentum with its supports. It checks causal feedback for a specified action. The inverse-square derivation and exact isolated-pair conservation on pages 2–4 have different boundary conditions. Combining both results on a sequence of three-dimensional dynamical meshes requires a further calculation.

#pagebreak()
= 5. Does a Cartesian mesh give the same field?
The shell calculation represents spherical symmetry exactly. As an independent check, ground the surface of a cube of half-width $L$ and solve for a central unit source on a uniform grid of spacing $h$. Every interior site has six equal links. Let $n=L/h$ and define the dimensionless stencil $D z_i=6z_i-sum_(j " neighbours")z_j$. Solve $D z=e_0$ with unit loading at the centre. With $G m=1$, the potential equals $4pi z/h$. The factor $4pi$ matches unit-source flux through unit solid angle integrated over the full sphere. The area of a cell face divided by the spacing is $h$, the conductance weight. These finite equations contain no inverse-distance kernel. Their off-diagonal response measures the change in binding energy per unit probe mass between two placements in the weak test-mass limit.

Compare the potential drops from $(0,0,1)$ to $(0,0,2)$ and from $(0,1,1)$ to $(0,2,2)$. The isolated Newtonian values are $1/2$ and $1/(2sqrt(2))$, respectively. The table gives the finite-cube drop divided by its corresponding isolated value. A ratio of one is agreement.
#table(columns:(1fr,1fr,1fr,1.3fr),stroke:none,inset:5pt,
  table.header([*Half-width*],[*Spacing*],[*Axis*],[*Face diagonal*]),
  [4],[1/2],[1.13929],[0.98973],
  [4],[1/4],[1.03888],[0.99158],
  [8],[1],[1.08519],[0.96429],
  [8],[1/2],[1.13612],[0.99574],
  [8],[1/3],[1.06928],[0.99618],
  [8],[1/4],[1.03565],[0.99716])
On the finest mesh in the larger box the axial drop exceeds the isolated value by *3.57%*. The face-diagonal drop is *0.28%* below it. The axial discrepancy initially grows when the mesh is refined. Those changes are much larger than the numerical enclosure. A spherical benchmark alone would hide this directional error. These differences belong to the numerical grid and boundary.

== A certificate for each finite solve
Use integer relaxation to find a trial $z$ with rational values and compute $epsilon=max_i abs((D z-e_0)_i)$ exactly. For $i=(i_1,i_2,i_3)$ the barrier $W_i=(3n^2-abs(i)^2)/6$ is nonnegative on the cube boundary and satisfies $D W=1$ in its interior. The discrete maximum principle then bounds the error at every site by $epsilon n^2/2$. The potential difference has error at most $4pi epsilon n^2/h$. The code uses rational enclosures for $pi$ and $sqrt(2)$. Its iteration budget is finite and the measured final residual certifies each output. On a separate small cube a full rational elimination checks the symmetry-reduced solution against every interior site.

The larger-grid solves use the cube’s exact sign and coordinate-permutation symmetries. This is a finite three-dimensional scalar model. The calculation leaves open the boundary and continuum error at arbitrary resolution and the projection of the full four-dimensional edge equation onto this scalar response.

#pagebreak()
= 6. Checks, evidence and limits
== Check on the actual finite cell equation
For the project’s four-simplex star, hold the squared tip-to-outer interval $b=5/2$ and outer edge squared length $L^2=8$ fixed. The vacuum timelike edge has $q=-2$. Write $s=b-q/4$, $z=(s-4)/(2s-4)$ and $delta=2pi-3arccos z$. The old sourced cell equation is $mu=(b-q/2)sin(delta)/(4pi sqrt(s))$. At the flat point $s=3$, $z=-1/2$, and $(dif z)/(dif s)=1$. Thus $(dif delta)/(dif q)=-sqrt(3)/2$ and $-(dif mu)/(dif q)=7/(16pi)$. The executable encloses four positive-mass secants approaching this susceptibility and checks that multiplying every squared interval by 9 multiplies the inferred gravitational mass length by 3. This is a local source-response and scaling check on the nonlinear Hajduch equation. One timelike edge cannot measure the mutual response of two spatially separated worldlines.

== What an observation constrains
The MICROSCOPE satellite measured the difference in electrostatic acceleration needed to keep titanium-alloy and platinum-alloy test masses on the same orbit. Its reported Eötvös parameter was $eta_("Ti,Pt")=(-1.5 ± 2.3_"stat" ± 1.5_"syst") times 10^(-15)$. Universal coupling in our matter action gives zero composition dependence, compatible with this measurement. In a variant with gravitational charge $q_a$ independent of inertial mass $m_a$, the predicted differential acceleration would instead measure $2[(q_1/m_1)-(q_2/m_2)]/[(q_1/m_1)+(q_2/m_2)]$ up to the sign convention for differencing. MICROSCOPE constrains this assumption. Its published result does not measure source recoil, the radial resistance, or the propagation rule. #micro[Touboul et al., Physical Review Letters 129, 121102 (2022).]

== What still has to be derived?
The four-dimensional weak matrix is reciprocal under the stated gauge and boundary assumptions. A decisive missing calculation is its *off-diagonal* static response between distinct worldlines. A suitable test fixes boundary conditions, contracts the gauge-fixed response with conserved worldline sources, removes separation-independent self terms, and compares two separations and several mesh orientations. The result must approach the difference of inverse radii with the correct coefficient, and with a bound on mesh and boundary errors. A fit to one separation cannot establish the force law. Neither the value of $G$ nor a preferred state of rest follows from the present construction.

== Reproduction
Run #raw("python3 -m gravity.mutual_fall.hajduch_mutual_fall") at the project root. The accompanying archive includes the executable and its dependencies, exact example tables, figures, typesetting source, and this PDF. The tables record the two-body field energies and crossing speeds, clock-count enclosures, comparison with the earlier test-body rule, single-cell response bounds, the Cartesian mesh comparisons and the moving-source control. The results apply outside nonoverlapping bodies, before contact, at leading Newtonian order.
