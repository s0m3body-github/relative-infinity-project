# From material intervals to free fall and rotation

## What the local inputs determine

In each locally flat cell, the Lorentzian metric gives a light ray zero interval and a reference clock its proper time. Use signature $(-,+,+,+)$ and initially put $c=1$. The body has massive endpoints, a binding strip, and two incoming cuts specifying where its material vertices were. A cut is a set of simultaneous vertices in the chosen rest chart. Neighboring charts carry the metric identification across their common face. The outputs are the next material events, the reference-clock intervals to them, and the total momentum and angular momentum through the cut. In the orbit calculation a distant star supplies the orientation reference. [Clock and light geometry](../../mercury/field.md) · [Constituent equations](rotor.py)

If an unstructured timelike element senses only that metric and its displacement $d$, Lorentz symmetry allows a scalar cost $F(\sqrt{-d^2})$. Additivity under subdivision of any straight track and continuity give $F(s)=ms$, with the sign in the action fixed by the usual positive inertial mass. A structureless timelike surface element has two tangents $v,w$. Under a change of surface coordinates its Gram matrix changes by congruence. All matrices of this signature are related in this way. Dividing a first-derivative invariant area density by $\sqrt{(v\cdot w)^2-v^2w^2}$ leaves a scalar independent of the tangent basis. Homogeneity of the material fixes the constant tension $\mathcal T$. This is one binding mechanism. Elastic strain requires an additional material reference configuration. [Massive-endpoint string action, Sonnenschein and Weissman](https://arxiv.org/abs/1801.00798)

These assumptions have physical content. In an orthonormal frame a symmetric rank-two tensor constructed algebraically from the metric alone and invariant under all Lorentz transformations is a constant multiple of that metric. A species-dependent constant rescales its mass and drops out of its free trajectory. First metric derivatives vanish in a locally inertial frame. An additional tensorial force or spin torque therefore needs further local data, for example a scalar gradient, a preferred material or source velocity, or curvature coupled to a moment of the body. The project’s earlier spin-only counterexample supplies a source-rest frame and allows an independent rotation of the axis. The clock and light observations alone admit that choice. [Counterexample and observed spin-coefficient bound](../README.md#a-finite-counterexample-for-the-local-budget)

## Which part follows from the computational clock law?

For coherently comparable preparations the earlier budget composition result gives one conversion between a stationary local energy **difference** and a relative phase rate. With that conversion calibrated, two internal levels separated by $\Delta E$ accumulate $\Delta E\,\Delta\tau/\hbar$ in magnitude between local clock events. An energy offset common to both levels drops out. A change in that offset from place to place can still exert a force on the entire body. This leaves an identifiable gap between clock universality and material universality. [Budget composition and its physical assumptions](../../../../foundations/local_dynamics/budget_composition/README.md) · [Clock-state transport identity](../../../clock_state_weight/README.md)

Consider two stationary cells with lapses $1$ and $N=101/100$ relative to one reference. Keep the light metric fixed. Give species $A$ the local ground energy $M_A+q_A(N-1)$ and its upper state exactly $1/5$ more, in $c=1$ units. The additional scalar uses the lapse relative to a specified static source. Every species has the same pair of coordinate clock gaps, $1/5$ and $101/500$. Reversible quasistatic lifting costs the difference in the redshifted ground energy $N[M_A+q_A(N-1)]$. Per unit lapse change and reference inertial mass this work is $1+Nq_A/M_A$. It tends to $1+q_A/M_A$ at the reference site, where the initially resting free-fall acceleration acquires this factor.

Choose $(M_A,q_A)=(2,1/10)$ and $(M_B,q_B)=(3,0)$. The respective finite lifting ratios are exactly $2101/2000$ and $1$. Their local free-fall factors are $21/20$ and $1$. The clock and light records coincide in the two descriptions even though the masses respond differently. The numbers exhibit the logical possibility. MICROSCOPE puts an experimental scale on such an offset for real Ti and Pt. In the small-coupling limit it measures $q_{\rm Ti}/M_{\rm Ti}-q_{\rm Pt}/M_{\rm Pt}$, within the reported combined $2.75\times10^{-15}$ uncertainty. Selecting $q_A=0$ for every species is a microscopic universality condition. [Exact finite-work example](study.py) · [Measurement and material-dependent alternative](README.md#the-32-published-microscope-segments) The field-level follow-up tests whether this offset can be constructed from the metric edges, and realizes it with a separate physical clock. [Local metric test and clock models](../../../material_universality/derivation.md)

## A finite rotor with no prescribed axis dynamics

On a slab take the two endpoint proper times and the areas swept by the two halves of the binding strip.

$$
L=-\sum_a m_a\sqrt{-d_a^2}
   -\mathcal T\sum_{\triangle}c_\triangle A_\triangle,\qquad
A_\triangle=\tfrac12\sqrt{(v\cdot w)^2-v^2w^2}.
$$

Each quad uses the mean of its two triangulations, with $c_\triangle=1/2$ for the four triangles. This symmetric discretization is a choice for a twisted finite quad. Write $p^-=-\partial_{\rm lower}L$ and $p^+=\partial_{\rm upper}L$, with the metric raising the index for a vector. Stationarity at every interior vertex gives $p^+_{\rm past}=p^-_{\rm future}$. Translation and Lorentz invariance of each slab imply the following exact relations for the complete bound material.

$$
\sum p^+=\sum p^-,\qquad \sum X^+\wedge p^+=\sum X^-\wedge p^- .
$$

Indeed a common virtual translation or Lorentz transformation has zero first variation. The two boundary terms are the differences above. Rotating only the future vertices gives $\partial_\theta L=J_z$ for an infinitesimal twist about $z$. This identity fixes the coefficient with which the rotation of the common local frame couples to the whole rotor. It also shows why the internal orbital angular momentum must include the strip. A translation adds $a\wedge P$ to $J$. The rest spin, equivalently $W^\mu=\epsilon^{\mu\nu\rho\sigma}P_\nu J_{\rho\sigma}/2$ divided by invariant mass, is independent of origin. The exact test boosts an adjacent slab at speed $3/5$, translates its origin and re-evaluates the action on the new vertices. Both the matched constituent momenta and $W^\mu$ transform as required. [Finite variations and translated frame test](rotor.py) · [Discrete variational mechanics, Marsden and West](https://doi.org/10.1017/S096249290100006X)

Place equal masses at opposite ends of a diameter of radius $R$, with a massless middle vertex. In the rest chart let the cuts be $h$ apart and the radius turn through $\theta$ each step. Put $v_e=2R\sin(\theta/2)/h$, $v_s=R\sin\theta/h$ and $f_i=\sqrt{1-v_i^2}$. Direct evaluation gives
$$
L=-h[2mf_e+\mathcal T R(1+f_s)],\qquad
\mathcal T={2mv_e^2\over R f_e(1+f_s-v_s^2/f_s)} .
$$
The second expression follows by varying the radius at fixed $h,\theta$. The executable check also varies all time and spatial vertex coordinates individually on the two adjacent slabs. Time and twist variations give
$$
E={2m\over f_e}+\mathcal T R(1+1/f_s),\qquad
J_z={2mR^2\sin\theta\over h f_e}
       +{\mathcal T R^3\sin\theta\cos\theta\over h f_s}.
$$
With $R=m=1$, choose $(v_e,\sin(\theta/2),\cos(\theta/2))=(185/697,104/185,153/185)$. The endpoint spin is $51/112$, the strip spin is $1799/286416$, and their sum and the independent twist derivative are both $115693/250614$. The two halves exert cancelling impulses of maximum component $20/63$ at the central cut. Dropping the binding leaves an endpoint impulse mismatch of $13/42$. Doubling only the weight of the endpoints in the source variation on the same solved history leaves precisely the same mismatch. In the family of two constant weights $a,b$, the residual is $(a-b)$ times the endpoint residual. Conservation on this exchange forces $a=b$. Its common normalization requires a reference. [Exact calculations for both rotation speeds](data/calculations.json)

## The same action supplies weight and inertia

Write $H^{\mu\nu}=2\partial L/\partial g_{\mu\nu}$ for the integrated material stress. An endpoint gives $m d^\mu d^\nu/\sqrt{-d^2}$. For a full-weight triangle with $D=(v\cdot w)^2-v^2w^2$ the result is
$$
H_\triangle^{\mu\nu}={\mathcal T\over 2\sqrt D}
\left[w^2 v^\mu v^\nu+v^2 w^\mu w^\nu
 -(v\cdot w)(v^\mu w^\nu+w^\mu v^\nu)\right].
$$
The longitudinal spatial stress contains negative tension. In simplex coordinates based at vertex 0, $g_{ij}=(s_{0i}+s_{0j}-s_{ij})/2$ with signed squared edge lengths $s$. Thus the load on basis edge $0i$ is $\sum_j H^{ij}/2$ and on opposite edge $ij$ it is $-H^{ij}/2$. Varying all ten edge lengths by an affine deformation gives the same work as independently varying the material vertices. This supplies a source term for a metric edge equation. Solving for the backreaction and propagating constraints on a curved self-gravitating mesh remain open. [Material edge variation](rotor.py) · [Project weak field and source normalization](../../../compact_binary/README.md)

Let $u=U/c^2$ with $U>0$ the attractive potential, $g_{00}=-1+2u$ and $g_{ij}=(1+2\gamma u)\delta_{ij}$. At rest the coefficient of a uniform change in $u$ per unit coordinate time is $(H^{00}+\gamma\sum_i H^{ii})/h$. A spatial dilation of the full stationary rotor makes the spatial trace vanish. Time variation gives $H^{00}/h=E$ on these slabs. An independent boost of its conserved four-momentum gives inertial mass $E/c^2$. Both channels therefore give the same coefficient for slow centre-of-mass motion. A closed bounded system has the analogous time-averaged result when its virial boundary term per unit time vanishes. For example, stress conservation in flat space gives $\int T^{ii}\,d^3x=d(\int x^i T^{0i}\,d^3x)/dt$ summed over space indices in units $c=1$. A support, unbalanced surface traction or escaping radiation changes the boundary terms. [Carlip on binding stress and free fall](https://arxiv.org/abs/gr-qc/9909014)

The project's independently calculated hydrogen wavefunctions provide a different binding mechanism. After subtracting the constant rest masses, the inertial energy in reduced Hartrees is $K+V$. The matter kinetic stress trace is $2K$, and the renormalized electromagnetic cross-field trace is $V$. At $\gamma=1$ the passive coefficient is $K+V+2K+V$. Independently integrated radial matrix elements give $2K+V=0$ in the stationary $1s,2s,2p,3d$ states. The $1s$ and $3d$ binding contributions are $-1/2$ and $-1/18$ in both inertial and passive response. Omitting the field stress would reverse their signs. This calculation assumes ordinary metric coupling of the charged matter and Maxwell field. The recorded hydrogen photon lifetimes probe different matrix elements. [Radial integrals and hydrogen measurements](../../../quantum_exchange/hydrogen_source/README.md) · [Four stationary-state calculations](data/calculations.json)

## From a small body to a falling gyroscope

For a point crossing a non-null interface between two flat cells, vary the crossing event along the face. The incoming and outgoing momenta have the same tangential covector. The common mass shell fixes the magnitude of the normal component, and the through-going direction fixes its sign. The result is the face isometry determined by the metric. In a narrow tube where one such map applies across the width, the same Lorentz map acts on the material separations and their conjugate momenta. It acts on their angular momentum by the induced antisymmetric-tensor representation. Tuning that action independently violates the twist identity of this rotor.

For the smooth completion, vary the generally covariant length and area action under an infinitesimal spacetime displacement $\xi$ of compact support. On a stationary worldline and sheet the material variations vanish including the balanced endpoint forces. The remaining metric variation is $\int\sqrt{-g}\,T^{\mu\nu}\nabla_\mu\xi_\nu=0$. Integration by parts gives $\nabla_\mu T^{\mu\nu}=0$ as a distribution. Expand this conserved stress about the centre with $S^{\mu\nu}P_\nu=0$. Its first two moments give
$$
{DP^\mu\over d\tau}=-\tfrac12 R^\mu{}_{\nu\alpha\beta}u^\nu S^{\alpha\beta}
+\text{higher moments},\qquad
{DS^{\mu\nu}\over d\tau}=P^\mu u^\nu-P^\nu u^\mu+\text{tidal torque}.
$$
At monopole order the centre follows a geodesic. At pole–dipole order and linear order in spin, $P^\mu=Mu^\mu+O(S^2)$ in this centroid. This gives parallel transport of torque-free spin. The flight calculation uses the measured orbit and neglects the spin–curvature perturbation to that orbit. The metric across a finite body varies at order curvature times size squared in a freely falling local frame. The next section tests one such finite-body term directly. [Dixon’s multipole equations](https://doi.org/10.1098/rsta.1974.0046) · [Flight coefficient and sign](../README.md#what-fixes-the-coefficient)

## A finite body in a varying field

Take $u=\varepsilon(\mathbf g\cdot\mathbf x+\mathbf x^T\mathcal E\mathbf x/2)$ with $\mathcal E=\mathrm{diag}(2,-1,-1)$ in unit-radius coordinates. The field satisfies the weak vacuum equation. For each line or face put $w=(H^{00}+\gamma\sum H^{ii})/h$ and average over its affine parameters. Material translation and rotation give
$$
{\Delta\mathbf P\over h\varepsilon}=\sum w\langle\mathbf g+\mathcal E\mathbf x\rangle,\qquad
{\Delta\mathbf J\over h\varepsilon}=\sum w\langle\mathbf x\times(\mathbf g+\mathcal E\mathbf x)\rangle
$$
to first order. For an element with $k$ vertices and $\mathbf s=\sum\mathbf x_i$, the second moment is $(\mathbf s\mathbf s^T+\sum_i\mathbf x_i\mathbf x_i^T)/[k(k+1)]$. This integrates the quadratic exactly on every unperturbed element. Changes of the outgoing coordinates contribute at higher order to the torque since the flat slab is rotationally invariant for any endpoints. At the two inclinations with $\cos\alpha=3/5,\ \sin\alpha=\pm4/5$, the acceleration per unit $\varepsilon$ equals $(2/5,1/3,-1/7)$ at both inclinations. The $z$ torque is respectively $\mp1206967200461/651236722500$. Halving the radius with fixed endpoint mass and the same internal speed divides the torque by four. [Exact stress integration](tides.py)

A second calculation fixes two incoming material cuts and advances the endpoints in the spatially varying metric. Set the uniform part of the field to zero. Spatial inversion keeps the middle vertex at the origin and the two ends opposite. The next positive endpoint has two free coordinates. Solving its two discrete momentum equations fixes its radius and angle. Time slices are fixed in this calculation. The action integrates the varying lengths and triangle areas by Gaussian quadrature, with complex-step derivatives for momentum. At $\varepsilon=10^{-4}$ the outgoing endpoint moves $0.002790$ radii from its flat position. Averaging the odd response over $\pm\varepsilon$ gives a torque coefficient of $-1.85334788$. At $10^{-5}$ two quadrature orders give $-1.8533463620$ and $-1.8533463622$, approaching the exact first variation $-1.85334635$. This is a direct one-step evolution in a prescribed weak metric. Multi-orbit, finite-width material propagation through a general curved mesh with a uniform error bound is still an open calculation. [Implicit endpoint solver](curved_step.py) · [Numerical steps and residuals](data/calculations.json)

In the nonrelativistic limit this same expression is $\sum_a m_a\,\mathbf x_a\times[(\nabla\nabla U)\mathbf x_a]$. For Earth's monopole it reduces to $3GM\,\mathbf n\times(I\mathbf n)/r^3$ for inertia tensor $I$. For its quadrupole, differentiate $U_2=-GMJ_2R_E^2[3(\mathbf p\cdot\mathbf r)^2/r^5-1/r^3]/2$ with fixed Earth pole $\mathbf p$. Contracting this Hessian with the material second moment gives the lunar figure torque in the existing range forecast. A cross-check sums over three distinct opposite pairs giving an inertia tensor with off-diagonal entries and calls the forecast's actual torque implementation. The published project forecasts gave 7.78 cm and 8.45 cm equal-night RMS at Apache Point and Grasse with figure torque and geodetic precession. The figure interaction accounts for the improvement. The laser records bear on the extended Moon with its independently specified inertia and interior. [Two-station comparison with torque removal](../../lunar_echo/attitude/README.md) · [Cross-check with the forecast implementation](../../lunar_echo/attitude/test_physics.py)
