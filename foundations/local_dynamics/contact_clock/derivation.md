# From counted contacts to a stationary field

## Material exchange and source strength

Let a calibrated block have $N$ supply opportunities and $N$ units of work per reference cycle. A signed transfer of $b$ units changes the two amounts to $N-b$ and $N+b$. Count successive completions with the unused remainder carried forward. The clock fraction is exactly $f(u)=(2-u)/(2+u)$, where $u=2b/N$. A finite observation introduces less than one completion of endpoint rounding. All rational loads in the running domain admit integer blocks. For two successive *rate comparisons*, the combined load is $(u+v)/(1+uv/4)$. This gives exactly the product of their ratios. It also gives $f(-u)f(u)=1$. This reciprocity is a hypothesis about the preparation that reverses a transfer. In the competing rule two independent contacts must both succeed, giving $f_2(u)=(1-u/2)^2$. The alternatives have identical empty rates and weak slopes.

Fix a boundary length unit $L$. Set the dimensionless mass length $\mu=Gm/(c^2L)$, with the conversion $G$ calibrated by weak mechanical work. Three physical assumptions specify the stationary trial. A link carries load in proportion to its endpoint difference. Reversible work is the integral of this linear response. The whole rest energy of each prepared source scales with its clock fraction. With positive empty conductances $C_{ij}$ and replenishing boundary $u=0$, the dimensionless work and its two variations are
$$
 W=\tfrac12\sum_{ij\ {\rm links}} C_{ij}(u_i-u_j)^2+\sum_i\mu_i f(u_i),\qquad
 \sum_j C_{ij}(u_i-u_j)=\mu_i[-f'(u_i)],\qquad
 \frac{\partial W_{\rm stationary}}{\partial\mu_i}=f(u_i).
$$
Count each link once. Multiplying $W$ by $c^4L/G$ gives energy. The last identity follows because the stationary field has zero first variation. A dilute slowly moved probe requires work $m c^2[f(u_j)-f(u_i)]$ between its two resting sites. For an anchored connected graph, the anchored link form is positive definite. Both material functions are convex on the physical interval, so a stationary point there is unique. This is a static balance. A causal relaxation or a moving-source action is a further physical input.

## One number for an empty region

Solve the empty linear link equations with one unit injected at the clock site. Denote the resulting load there by $Z$, the inverse of its effective supply conductance. With one body at that site all other equations stay linear, so $u=s[-f'(u)]$ with $s=\mu Z$. Thus
$$
 u(1+u/2)^2=s,\qquad \tau=\tau_0(2-u)/(2+u).
$$
The cubic is strictly increasing on $0\le u\le2$. At $s=8$ the supply is exhausted. For larger $s$ this stationary preparation has no nonnegative running rate. The alternative gives $f_2=(1+s/2)^{-2}$ for every finite positive $s$. Both results use the same material work that sources the field. The reader brackets the cubic with 68 bisections. Rounded bounds on geometry and $\pi$ are propagated outward. The unit-injection example in the implementation tests series and parallel paths independently of the scalar reduction. A second clock at a different site also needs the transfer response from the source to that site. [Finite implementation](law.py) · [Checks](../../../simulator/test_contact_clock.py)

For a straight uniform tube use $C=A/(4\pi Ld)$ with physical section $A$ and length $d$. Two lengths in series add their inverse conductances. In the four-port example the centre of a tetrahedron feeds four tubes, each as long as its distance to a face and having the area of that face. This is a specified apparatus with stationary supports. For opposite squared rod pairs $d_1,d_2,d_3$ in boundary units the vertices are the four even-sign choices of $(a,b,c)$, with $a^2=(d_2+d_3-d_1)/8$ and cyclic permutations. Each face has $A^2=[(\sum d_i)^2-2\sum d_i^2]/16$ and the inradius is $2abc/A$. Total conductance is $A^2/(2\pi abc)$. This fixes both entries of the clock table before loading. A macroscopic empty gate may specify a phase count with fractional cycles. A counter displaying whole ticks also requires its endpoint resolution. [Shape and clock calculation](study.py)

For a spherical sector of solid-angle fraction $w$ take the geometric mean of its two end areas in the same link law. In boundary units $C=w r_i r_j/(r_j-r_i)$. Thus $1/C=(1/r_i-1/r_j)/w$. A sector subdivides exactly and parallel sector weights sum to one. Between source radius $R$ and finite replenishing shell $B$, the spherical exterior has $u(r)=q(1/r-1/B)$ with $q=\mu[-f'(u(R))]$. Keplerian weak work measures the active length $qL$. The rest-mass input $\mu$ and this inferred source strength differ at finite load.

## What a signal uses

Assume a crossing needs a full local operation at each endpoint. With independently scheduled availability at those endpoints its mean throughput is $f_i f_j$ per empty crossing. One deterministic implementation assigns that fraction of a shared block of links to crossings. The geometric-optics hypothesis is that fronts propagate by the least sum of link delays $d_{ij}/(c f_i f_j)$. Directional coverage of the link network and phase-coherent propagation are additional inputs. An earliest arrival chosen from independent random retries would require a different model of the front.

On a uniform tube $u$ varies linearly. Write $a=2-u_i$, $b=2-u_j$. In empty light-time units the refined mean of $1/f^2$ exceeds $1/(f_i f_j)$ by
$$
 8\left[\tfrac12(a^{-1}+b^{-1})-
 \int_0^1\frac{dt}{(1-t)a+tb}\right].
$$
Convexity and the trapezoid error give an upper bound $4(u_i-u_j)^2/[3\min(a,b)^3]$ for that difference. A split increases the discrete delay by convexity of $f$. Therefore the original rational delay and that upper allowance enclose every later subdivision. On a tube from 0 to 1 the one-link result is 3, two equal links give $10/3$, and 256 equal links bracket the refined delay between 3.454814926140 and 3.454835271193. Clock composition and optical travel have different finite errors.

In a weak spherical field $f=1-u+O(u^2)$. The local delay per empty length is $1+2u$ for two endpoints and $1+u$ for service at departure alone. Varying the travel time of a nearly straight ray gives the transverse gradient of the delay integrated over the ray. Between longitudinal coordinates $-D$ and $D$ at impact $b$, the two-end angle is $(4q/b)D/\sqrt{D^2+b^2}$ to first order, with all lengths in common units. Each finite outer interval can be enlarged to a chosen tolerance. The eclipse teams report the distant-source limb coefficient. The excluded fraction at $D=10b$ is below 0.005. The fit does not measure the microscopic service protocol. [Eclipse data and finite endpoints](../../../gravity/solar_deflection/README.md)

## What a moving clock predicts

Make the motion hypothesis explicit. A two-direction material signal hops a distance $d$ per local step and reverses its direction by a coherent rotation $\theta$. Multiplying its two-state rotation by opposite propagation phases gives $\cos(\omega h)=\cos(kd)\cos\theta$. Calibrate $d/h=c f^2$ with the empty light path and $\theta/h=mc^2 f/\hbar$ with the rest clock. For a narrow, long-wavelength packet the leading dispersion is $E^2=m^2c^4 f^2+c^2 f^4 p^2$. Extending this radial pair isotropically in a slowly varying field is an assumption. Its use covers a dilute body and leaves the inertia of a body's own field open. [Earlier physical two-direction exchange and its finite corrections](../../../gravity/material_universality/exchange_clock/derivation.md)

For a central field put $w=1/r$, $j=J/(mc)$ and $e=E/(mc^2)$. Conservation of energy and angular momentum gives $j^2[(dw/d\phi)^2+w^2]=e^2 f^{-4}-f^{-2}$. Write $f=1-u+k u^2+O(u^3)$, matching the mass to the weak orbit. Then $f^{-4}=1+4u+(10-4k)u^2$ and $f^{-2}=1+2u+(3-2k)u^2$. Differentiation gives a radial oscillator whose frequency squared is $1-(7-2k)q^2/j^2$ to leading perturbative order. The excess angular advance, as a fraction of a turn per orbit, is $(7/2-k)q/p$, where $p=j^2/q$ is the leading semilatus rectum. A constant distant boundary offset can be absorbed in the local clock, light and mass calibrations at this order. The finite-radius circular example retains it explicitly.

The equal transfer gives $k=1/2$ by finite polynomial division. In fact reciprocity $f(u)f(-u)=1$ forces this coefficient for every twice differentiable rate with the calibrated slope. The two independent checks give $k=1/4$. Expressing the derived orbital coefficient in the ranging paper's convention with the two-ended optical slope gives $\beta-1=k-1/2$. The transfer and two-check advances exceed the fitted spherical contribution by 0.0006774 and 3.5823922 arcseconds per century respectively. This contribution and the fitted parameter reuse the same tracking. The comparison conditions on the authors’ other planetary forces, solar quadrupole and Cassini calibration. A full planetary many-body evolution and a finite-cell orbital truncation error have yet to be established. In a separate finite-radius calculation, linearize the exact packet orbit about $q/r=0.1$, $q/B=0.01$. The two predictions are 0.517180 and 0.659239 extra turns per small radial oscillation. These are model forecasts. [Orbit calculation and numeric witnesses](study.py) · [Published tracking fit](https://dspace.mit.edu/entities/publication/376acd74-0228-439d-ba96-2fef07d91acf)

## Matter in the laboratory

At first order the field balance adds the independent source contributions. For the nominal three-dimensional tungsten apparatus use the isotropic weak kernel $G/(c^2 d)$ on its extended density, as selected by inverse-distance radial transport in a homogeneous geometry. The missing step is a precision bound for a single finite three-dimensional realization of that apparatus. The resting probe's work is $mc^2 f$. Its first-order difference integrated along the two arms, divided by $\hbar$, gives the already calibrated potential-phase integral. Earth trajectory, pulse timing, atomic phase calibration and the selected-cloud assumptions enter separately. The tower uses the locally measured work per unit mass $gh$ to predict the reversed fractional shift $2gh/c^2$. This gives a gain of 1 against $0.9990\pm0.0076$ with a separate systematic limit 0.010. [Tungsten apparatus](../../../gravity/tungsten_phase/clouds.md) · [Tower measurement](https://doi.org/10.1103/PhysRev.140.B788)

On the stated weak three-dimensional kernel, let the moved material have mass at most 600 kg and density at most 23,000 kg/m³, including the extended supports. Splitting its potential integral at $d_0=0.2$ m bounds the dimensionless load by $U=(G/c^2)(2\pi\rho d_0^2+M/d_0)$. Positive source saturation only reduces this upper bound. Both the source and resting probe obey $0\le1+f'(u)\le u$ here. On the nominal paths with clearance $d\ge0.047$ m the force correction per probe mass is at most $2UGM/d^2$. Four cloud/configuration terms each have triangular-response area $T^2$, so the phase correction is below **$4.0\times10^{-22}$ rad** at the fixed local background calibration. This bound concerns nonlinearity of the moved, physically extended source. Port layout, source placement, selection tails, environmental calibration and the approximation of the atom optics have their own uncertainties. [Inputs, signed comparisons and bound](results/measurements.json)

## What moves with a bound source?

The minimized one-source work in units of $mc^2$ is $f(u)+u[-f'(u)]/2$. The active exterior strength per unit bare mass is $-f'(u)$. At $u=1/2$ their ratio is $16/19$ for the transfer and 1 for two independent checks. Equating total stationary work to inertia by fiat would turn this difference into a composition effect. A two-body prediction must also transport the load stored in the links, determine its momentum and give a common recoil balance. This is where a stationary one-number description ends. [Executable counterexample](../../../simulator/test_contact_clock.py)

## A material length and the fall of the Moon

Consider a thin spherical body with bare mass length $m$, local load $u$, radius $R$ and an empty reference radius $R_0$. Its interior has uniform load. Local clock service is $f$. Travel speed in the boundary units is $c f^2$. Thus the count during an internal round trip across a given radial length is proportional to $R/f$. A device that holds this count fixed maintains $R=R_0 f(u)$. A device that holds coordinate rods fixed maintains $R=R_0$. These are two different material supports. The echo condition uses no new fitted coefficient. Whether atomic or planetary matter obeys it is an additional physical hypothesis.

One physical support realizes the echo condition at equilibrium in a uniform load. Trap a coherent signal between two ends under tension. Fix its mode occupation. The frequency is proportional to the inverse round-trip duration, hence to $f^2/R$. Assume the energy per unit frequency is fixed and the tension $T$ supplies constant reversible work per added length, independent of load. Empty calibration sets the two contributions to $T R_0^2 f^2/R$ and $T R$. Their sum exceeds $2T R_0 f$ by exactly $T(R-R_0 f)^2/R$. The unique lowest-work length is therefore $R_0 f$, and the energy of the whole relaxed support scales as $f$. Both conclusions use the same equilibrium, with no loaded length or frequency fitted. A finite compliance shifts the shape by first order in weak self-binding and affects the minimized work only at second order in that binding. The tension law, mode preparation, and absence of other load-dependent wall energies specify this support. A different tension response can change the outcome. [Exact rational equilibrium test](../../../simulator/test_contact_clock.py)

Put a replenishing shell at finite radius $B$. Let its nearly uniform external load be $U$. Write $v=u-U$, $C=RB/(B-R)$ and let $r(u)$ denote the chosen support radius. One stationary work with a constraint determines the source draw, support reaction and clock response,
$$
 W=m f(u)+\tfrac12 C(R)v^2+\lambda [R-r(u)],\quad
 \lambda=-\tfrac12 C_R v^2,\quad
 q=Cv=m[-f'(u)]+\lambda r'(u),\quad R=r(u).
$$
The field flux $q$ is also the passive draw $-\partial W_{\rm stat}/\partial U$. The term $\lambda r'$ returns the work of changing the radius to the source. Fixing the radius while varying the field would lose it. All terms have explicit finite evaluations at rational $u,R_0,B$. The earlier ratio $16/19$ belongs to the fixed-rod case. [Exact shell and its two variations](shell_body.py) · [Executable checks](../../../simulator/test_contact_clock.py)

For dilute matter with a stable support, the stationary work through second order in mass is
$$
 W_{\rm stat}(U)=m f(U)-\tfrac12 m^2 f'(U)^2
 \left(1/r(U)-1/B\right)+O(m^3/R_0^2).
$$
This follows by solving for $v=-m f'(U)/C(r(U))+O(m^2/R_0^2)$ and substituting in the work. For a body of fixed shape made of many elements, the same first-order binding argument applies if its equilibrium lengths scale together under a uniform background, all bare energies share $f$, and its forces of support carry their reversible work. The Newtonian pair energy of that profile scales as the inverse of its size. Call its negative fractional binding energy $x$. Assume that uniform, slow translation carries inertia equal to the full stationary energy divided by $c^2$. Write $f=1-u+k u^2+\cdots$, and $h=-r'(0)/R_0$, equal to zero for fixed rods and one for the internal echo. The resulting gravitational-to-inertial ratio is
$$
 q/W_{\rm stat}=1+(4k-1-h)x+O(x^2)
$$
apart from the distant boundary. For a concentric shell the displayed finite-$B$ work gives the additional first-order term $(4k-1)m/(2B)$. For an Earth mass length under 0.005 m and a common boundary $10^{15}$ m away this term is below $2.5\times10^{-18}$ for either clock. The application to planets uses their published binding energies and the reduction of their motion in the Sun’s field. Composition-dependent matter forces, strain-dependent bare energy and independent field momentum would change that application.

Williams, Turyshev and Boggs fitted **17,580** lunar laser normal points from March 1970 to July 2011. They report the Earth-minus-Moon gravitational-to-inertial ratio as **(−0.8 ± 1.3) × 10⁻¹³**. This measures the total differential fall, including any sensitivity to composition. We assume universal bare composition. Their binding-energy difference is $x_E-x_M=-4.45\times10^{-10}$. Their orbit response converts a unit coefficient to roughly 13 m of synodic range modulation. The coefficient below is derived from the work and the material size rule. We use the published orbit reduction and its quoted uncertainty. [Ranging experiment, Eqs. 5–8 and final result](https://arxiv.org/pdf/1203.2150) · [Transcribed input](data/lunar_fall.csv)

| Clock and material support | Coefficient of binding energy | Predicted Earth minus Moon, in 10⁻¹³ | Predicted minus observed, in 10⁻¹³ |
| --- | ---: | ---: | ---: |
| Transfer, fixed rods | +1 | −4450 | −4449.2 |
| Transfer, echo rods | 0 | 0 | +0.8 |
| Two checks, fixed rods | 0 | 0 | +0.8 |
| Two checks, echo rods | −1 | +4450 | +4450.8 |

Thus Mercury selects the reciprocal rate coefficient among these two proposals given the packet motion. Lunar ranging then distinguishes what keeps the body’s size. In fact reciprocity itself fixes $k=1/2$, so every twice differentiable rate with this slope and reversal property gives the same leading cancellation for echo-defined rods. The result is a coupled, stationary calculation with a quasi-static force on a weakly bound body. Deriving material equilibrium lengths and the translational inertia from local transport, including the link momentum during recoil, remains open. [Signed predictions and controls](results/measurements.json)

## Let the support find its own size

The length constraint can be removed entirely in a spherical material example. Confine counterpropagating waves to surface guides whose lengths scale with the radius. Use the spherical average of their work, fixed occupations and an independently calibrated tension per unit guide length. The interior can carry a test echo with negligible energy. This puts the source work on the shell where its field is evaluated. A three-dimensional rod or planet with distributed stress would require its own material calculation.

Measure lengths in units of the empty radius. The shell radius is $y$, the outer radius is $b=100$, the empty rest mass length is $m$, and the outer load is zero. Both $m$ and the tension are fixed by the unloaded calibration, with $2T=m$ in these units. The **whole work** of matter and field is
$$
 W(y,u)=\tfrac m2\left(y+f(u)^2/y\right)+\tfrac12 C(y)u^2,
 \qquad C(y)=yb/(b-y).
$$
Vary the field and the material size independently. With $a=-f'$ the two equations are
$$
 C u=m f a/y,\qquad m(1-f^2/y^2)+C_y u^2=0.
$$
The second equation expresses a balance between tension, wave pressure and gravitational binding. No rod length is imposed after loading. A source-free radial cut adds inverse conductances exactly for every $y$. Eliminating the cut thus preserves the work as a function of both variables and leaves both variations unchanged.

For $m=0.04$ the transfer predicts $y=0.939211642254\ldots$, a **clock fraction of 0.959468689909…** and an **internal echo count of 0.978887223868…** of its empty value. Self-gravity compresses this finite-stiffness body beyond the response to a uniform applied load alone. Two checks instead give clock fraction 0.958118066793… and echo fraction 0.977929344501…. These are artificial, dimensionless shell preparations with no fitted loaded quantities. [Outward-rounded results](results/clock.json) · [Calculation](shell_body.py)

**Finite certificate.** Eliminating the calibrated mass gives $(f^2-y^2)(1-y/b)=f a u$. For either rate and $0\le u\le 1/16$, $f>0.93$, $0<a\le1$, $|f'|,|a'|\le1$ and the root has $0.9<y\le f$ (using $f\ge 31/33$ for transfer and $f\ge(31/32)^2$ for two checks). The left side decreases strictly on that interval. Its derivative in $y$ has magnitude above 1.78. For the residual, the partial derivative in $u$ has magnitude below 3.13, hence $|dy/du|<2$. The mass recovered from the field equation is $M(u)=u y^2/[f a(1-y/b)]$. Its positive prefactor $M/u$ exceeds 0.81. Its derivative exceeds $0.81[1-(4/0.9+2/99)/16]>1/2$. Consequently $0\le m\le1/20$ selects one root on this weak branch. At zero gravitational strength the calibrated branch approaches $y=f=1$.

It is a local minimum for $m>0$. At the root $W_{uu}\ge C>0.9$, $W_{yy}\ge m f^2/y^3>0.86m$, and $|W_{uy}|<2.04u$ from the field equation. Using $m>0.81u$ and $u\le1/16$ gives a positive Hessian determinant. The calculation uses 68 rational cuts for radius and 56 for load, with the derivative bounds to enclose an ambiguous sign and propagate radius error. Other stationary branches at strong loading are outside the certificate. Independently differentiating the whole work numerically and minimizing in both variables reproduces the enclosures at 20 mass lengths for each clock. [Independent equilibrium calculation](check_equilibrium.py)

As a check on the lunar inference, both equilibrium equations give the exact finite-shell ratio
$$
 \frac{q}{W}=\frac{a}{f-a u y/[2(b-y)]},\qquad q=C u.
$$
For reciprocal transfer $a/f=4/(4-u^2)$. The term linear in self-load is confined to the stated outer-boundary correction. This cancellation now follows from the equilibrium of the wave and tension. Using the static result alone for acceleration assumes that the work travels as inertia. Translating a closed support now supplies that relation at first binding order for a specified relative-velocity exchange. [Moving material and a competing completion](recoil/derivation.md#inertia-of-a-closed-body) [Earth–Moon measurement and its assumptions](#a-material-length-and-the-fall-of-the-moon)
