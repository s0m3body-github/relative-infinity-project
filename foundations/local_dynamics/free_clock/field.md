# Can the clock exchanges determine the gravitational action?

The clock counts the interval along the path of its own material. Its transition probabilities at prescribed geometry are unchanged when a term independent of the material state is added to the geometric action. In particular a constant times proper four-volume has this property. Its variation *with geometry* changes the predicted clock reading. Additivity constrains a volume-only contribution to $f(V)=b_0 V$ on rational multiples of a common volume unit. Equal subdivisions and recombination prove this directly. Extending it across incommensurate volumes requires regularity such as continuity. As an executable material check, three exchange steps on four sites give identical full density matrices with and without a common action phase at every step. The volume coefficient remains a physical input. The project's existing edge balance already admits it. [Material clock](../../../gravity/material_universality/exchange_clock/derivation.md) · [Hajduch edge law and Regge comparator](../../../gravity/field_equations/hajduch_finite_gravity.md)

A follow-up puts the nonlinear turns directly in one action with a two-state material exchange. It yields both edge equations. The matched four-cell branch fails the specified added mass and the uncut eight-cell region fails the empty calibration. [Derived action and exact certificates](exchange_action.md)

## An empty clock and a loaded clock

Use four Lorentzian four-simplices meeting at the timelike edge between two tips. Every tip-to-ring squared interval is $b=1$ and each ring edge has squared length $d=8$, in a common boundary unit. Hold these outer intervals fixed. The interior interval is $q<0$ and the clock reads $\sqrt{-q}$ in corresponding light-time units. Set $s=b-q/4$, $z=(s-d/2)/(2s-d/2)$ and $\delta=2\pi-3\arccos z$. The total volume and its derivative are determined by the Gram matrix,

$$
V(q)=\frac d{12}\sqrt{-q(3s-d)},\qquad
\frac{V'}{V}=\frac{d-3b+3q/2}{2[-q(3s-d)]}.
$$

At the flat edge $q=-8$, $\delta=0$ and $V'/V=-7/16$. The dilute clock has zero source in the test limit. With zero volume coefficient the empty clock reads 2.82842712. At the same outer geometry and with the same clock, a positive volume coefficient squared of $5592646656/84022877689$ in boundary units gives the regular empty solution $q_0=-33/4$ and a reading of 2.87228132. Here the rotation response is $K=\sin\delta$. Each daughter has exactly half its parent's volume on midpoint subdivision. This gives a finite counterexample to fixing the vacuum coefficient from the clock's internal exchange alone. The code checks the signed branch, the derivative and the Gram volume. [Exact calculation](volume.py)

The empty clock can instead calibrate the environment. Add a body of gravitational mass length $\mu=Gm/c^2=1/25$ in the same boundary unit, moving along the timelike edge. Its action is the proper-length action. Let $M_K(q)=(b-q/2)K/(4\pi\sqrt{s})$, the mass-length requirement without a volume term, and $B(q)=\sqrt{-q}V'(q)$. Eliminating the coefficient between the empty and loaded balances gives one prediction,

$$
\mu=M_K(q)-M_K(q_0)\,B(q)/B(q_0).
$$

On $-10\le q\le q_0$ it has a unique root for the stated mass. As $-q$ grows, $(2s-b)/\sqrt{s}$ and both $K=\sin\delta$ and $K=\delta$ increase here. Also $B=-d(5/\sqrt w+2\sqrt w)/24$ increases for $w=3s-d\le5/2$. Rational bracketing with outward square-root and angle bounds gives the loaded readings **2.914577677766** for Hajduch and **2.912806371531** for the Regge reference. Both had the same empty reading and added mass. All 53 coarse and 82 inherited split faces and cells are regular on the bracket. The calculation supplies a difference between two finite laws under common physical inputs. Its change under subdivision is larger. [Certified mass and clock solve](volume.py) · [Face determinant audit](../../../gravity/field_equations/hajduch_star_geometry.py)

## What changes when the region is divided

Bisect the central edge. By time-reflection and ring symmetry both halves have squared interval $a$, and each new radial edge has squared interval $x$. Vary $a$ and $x$ independently. Inheriting $a=q_0/4$ and $x=1-q_0/4$ gives a radial residual of −0.08846 per new edge in the empty Hajduch solution. Solving both equations gives the following local branches. Times are dimensionless clock readings in boundary units.

| Calibration and readout | Hajduch sine/boost law | Regge signed-angle law |
| --- | ---: | ---: |
| Shared empty clock on four cells | 2.87228132 | 2.87228132 |
| Loaded clock on four cells | 2.91457768 | 2.91280637 |
| Empty clock on eight cells, original coefficient held | 2.89391571 | 2.89455745 |
| Loaded clock on eight cells, original coefficient held | 2.91816697 | 2.91695424 |
| Loaded clock on eight cells, coefficient recalibrated to the shared empty clock | 2.89409580 | 2.89265603 |

For Hajduch the added mass changes the calibrated clock by **0.04229635** on four cells and **0.02181447** on eight. The coarse law difference was 0.00177131. The mesh effect therefore overwhelms that difference. These are mathematical records. A physical cell size or an observable error bound under further refinement would be needed for an experimental prediction. The eight-cell roots are numerical on the symmetric branch. All displayed balances have absolute residual below $4\times10^{-14}$, and a second loaded starting point gives the same reading to $10^{-14}$. Global uniqueness and convergence under continued subdivision remain open. [Re-solve and residuals](refinement.py) · [Earlier sourced midpoint obstruction](../../../gravity/static_fields/hajduch_spherical_vacuum.md#what-happens-when-an-edge-of-the-four-dimensional-solution-is-split)

## Which curvature responses can come from one action?

At fixed outer geometry there are eight timelike and six spatial interior triangles. Write $D=(a+x-b)/2$, $s=x-D^2/a$, and $u=x-d/2$. Their areas are $A_t=\sqrt{D^2-ax}/2$ and $A_s=\sqrt{d(4x-d)}/4$. The total volume is $d\sqrt{-a(3s-d)}/6$. The rotation deficit is the same function $\delta(s)$ as above. Project a tip and the third ring vertex onto the normal plane of a spatial triangle. Their squared norms are $a-2D^2/(x+u)$ and $x-2u^2/(x+u)$. Their scalar product is $D[1-2u/(x+u)]$. Divide the latter by the square root of the negative product of the norms to obtain $h$. The oriented boost is $\beta=-4\operatorname{asinh}h$, from the four equal sectors. The orientation gives the fixed-boundary Regge action variation. For these solutions $x\ge3$ and $a<0$. A spatial Gram block of $n\le3$ ring directions based at the midpoint has eigenvalues $d/2$ and $nx-(n-1)d/2>0$. Adding the timelike tip gives a strictly negative Schur complement. The outer faces retain their original regular geometry. [Lorentzian angle conventions](https://arxiv.org/abs/1908.10022) · [Boundary action and Schläfli identity](https://web.physics.ucsb.edu/~quniverse/papers/boundary_terms_regge84-wSorkin.pdf)

Suppose each hinge responds only to its own angle through differentiable functions $f(\delta)$ and $g(\beta)$ multiplying the existing area variations. The two sums of interior gravitational equations are the coefficients of

$$
\omega=8 f(\delta)\,dA_t+6g(\beta)\,dA_s.
$$

A single scalar action with these derivatives requires $\partial_x\omega_a=\partial_a\omega_x$. The ordinary signed-angle Regge action, including its boundary term, satisfies that relation. Consequently, writing $W=8(A_{t,a}\delta_x-A_{t,x}\delta_a)=6 A_{s,x}\beta_a$, the general difference of cross derivatives is **$W[f'(\delta)-g'(\beta)]$**. Exact matter-action and volume variations have equal cross derivatives and cancel from this test.

At an inherited midpoint $D=0$, $\delta_a=0$, $\delta_x=3(d/2)/[(2s-d/2)^2\sqrt{1-z^2}]>0$, $A_{t,a}<0$ and $\beta_a\ne0$. Thus $W\ne0$ and the map $(a,x)\mapsto(\delta,\beta)$ has nonzero Jacobian. The two angles vary independently in an open neighborhood. Equality forces both derivatives to be the same constant there. Moving along the connected regular midpoint branch joins these neighborhoods. Zero response at zero angle and unit weak-field normalization fix **$f(\delta)=\delta$ and $g(\beta)=\beta$** on the angular intervals reached. This is a local uniqueness statement for uncoupled hinge responses with the specified weights and an action in the edge variables.

For the proposed $f=\sin$, $g=\sinh$, the squared cross-derivative difference at $a=-33/16$, $x=49/16$ is exactly **$30211571712/1457933305169$**. The signed difference is about +0.14395. Here $z=-15/34$, $\beta=0$ and $\cos\delta=4z^3-3z$, so the squared test uses only rational arithmetic. A single-edge calculation could never see this obstruction. The conclusion concerns the equations with their stated normalization. Reweighted equations with the same roots, additional exchange variables, or actions coupling several hinges require their own tests. The numerical curl of the Regge comparator vanishes to the differencing accuracy. [Exact obstruction and both field balances](refinement.py) · [Regression tests](../../../simulator/test_free_clock.py)

The physical target set by this comparison was a finite **joint** material and geometry action that fixes the source response from a specified exchange. It should predict the loaded clock after calibrating on the empty clock, close on the two independent variations above, and bound the readout change under subdivision. The signed-angle action is a finite baseline for this test. Any new term needs a physical input or a distinct measured consequence. A laboratory target already exists. Moving surveyed tungsten cylinders changed the relative phase of two falling atom clouds. Predict this source change with an independently calibrated mass scale and carry the cloud and apparatus uncertainty through the calculation. Cassini leaves the separate isotropic response unresolved. [Tungsten source and phase reconstruction](../../../gravity/tungsten_phase/README.md) · [Cassini forecasts](../../../gravity/orbits/linear_tide/cassini/README.md)

From the project root run the following.

~~~sh
python3 -S -m unittest simulator.test_free_clock
python3 -S -m foundations.local_dynamics.free_clock.refinement
~~~

The later comparison derives both material and geometry variations and rejects the unit sine/boost trial. Its signed-angle reference survives. On the regular four-sector boundary its time-refined clock has a two-term mass rule with uniform error 0.000174. A distorted four-cell ring with the same mean squared rod length gives a different reading. [Derived action and obstruction](exchange_action.md) · [Short clock rule, domain and further subdivisions](blocking/README.md)
