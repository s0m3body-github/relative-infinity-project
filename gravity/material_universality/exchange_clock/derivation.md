# A material clock made from two light directions

The earlier construction assigned elapsed proper time to each timelike edge. Here the incoming data are populations of open contacts, the incident material and optical amplitudes, the internal preparation and the receiver clock zero. The only paths supplied to the material update carry signals in the two light directions. The readouts are a moving clock phase, the current reflected at a boundary, and the time of a transmitted narrow packet relative to a photon. The analysis uses a static radial patch and neglects the probe's backreaction on that geometry. A separate finite example includes source motion. [Preceding clock rule](../derivation.md#a-finite-proper-time-rule-that-removes-the-two-clock-forces) · [Calculations](data/research.json)

## What one contact fixes

Take the project's equal-amplitude, reciprocal exchange between two sets of available terminals. Its matrix has the form of an outer product. If a fraction $z=k/K$ of one set is available and the other terminal is fixed, the only nonzero singular value in units of its fully open value is $N=\sqrt z$. The normalized vector on the open terminals has amplitude $1/\sqrt{k}$ on each. All orthogonal combinations are dark. A stationary clock made from this contact thus measures $d\tau=N\,dt$. Time $t$ is read by the fully open reference. With both endpoints subject to the same availability the singular value is $z=N^2$. Two fixed endpoints give 1. Which endpoints participate is physical input. [Original contact](../../spherical_collapse/exchange/contacts.py) · [Resolved ports](ports.py)

Changing the number of open ports can scatter light even before a material clock is added. Directly identifying port labels transmits only $169/225$ of the power from the fully open state into the 169-port bright state. A lossless local alternative uses the real orthogonal reflection taking the local bright vector to a designated terminal. Apply it before emission and its inverse at reception. With 225 and 169 ports, the forward transmitted power is exactly one and the round-trip state returns exactly. This constructs a possible connection. Its wiring and timing are assumptions. Define optical distance $y$ by the travel time of this matched light link, with $c=\hbar=1$. The stationary lapse and two light speeds $dy/dt=\pm1$ then give $ds^2=N^2(-dt^2+dy^2)$ in this radial chart.

## A moving clock without a timelike edge

At each tick of duration $h$, first exchange the two light directions through a resonant contact, then stream each outgoing amplitude one optical interval in its direction. Calibrate its fully open rest angular frequency $m$ once. With one available endpoint and a constant real coupling the mixing angle is $mNh$. For the Fourier component with optical momentum $p$, writing $X,Z$ for the Pauli matrices, the update and its trace give

$$U(p)=e^{-iphZ}e^{-imNhX},\qquad \cos\Omega=\cos a\cos b,\qquad
 a=mNh,\quad b=ph,\quad \Omega=\omega h.$$

Direct evolution on four sites recovers the characteristic equation at optical momenta zero and a quarter turn per site. A second eight-site ring puts one arm across a change of availability. After two ticks the massless signal reaches both light fronts, while a massive pulse also has amplitude at its starting point. The evolution preserves norm exactly and applying the reversed local gates and shifts recovers every initial amplitude. [Site-by-site evolution](stream.py)

The one-dimensional Dirac quantum walk and its relation to relativistic propagation are established results. The Hajduch input here is which local contact sets the mass angle, which links carry it and which microscopic preparations are accessible. [Strauch's relativistic walk](https://arxiv.org/abs/quant-ph/0508096) · [Dirac walks in curved spacetime](https://arxiv.org/abs/2202.11181)

On the positive-frequency, long-wavelength branch the generator is $-iZ\partial_y+mN(y)X$. In the short-wavelength ray approximation *relative to the variation scale of the field*, the local Hamiltonian is $E=\sqrt{p^2+m^2N^2}$. These two scale conditions permit an intermediate packet wavelength. Hamilton's equations give $\dot y=p/E$ and $p\dot y-E=-mN\sqrt{1-\dot y^2}$. The packet phase along its ray is therefore $-m\int d\tau$. On a single ray family away from caustics, $-S/m$ satisfies the unit timelike Hamilton–Jacobi equation. The long-wavelength material ray and the resting clock use the same local geometry. An interface calculation below handles a sharp change directly. [Finite update and transfer](carrier.py)

There are two different finite errors to check.

- If $s=\sqrt{a^2+b^2}\le1$, then $|\Omega-s|\le s^3/2$. Apply the fourth-order remainder bound to $\cos a\cos b=[\cos(a+b)+\cos(a-b)]/2$ and $\cos s$. Their quadratic terms agree and the absolute remainder difference is at most $s^4/8$. Both angles lie between $s/\sqrt2$ and $\sqrt2s$, where $\sin t\ge t/2$. The mean-value bound proves the claim, including zero by continuity. For a homogeneous mode of angular frequency at most $\Lambda$ over time $T$, the accumulated error is at most $Th^2\Lambda^3/2$. At $T=1,\ \Lambda=4$, 2,048 ticks give $1/131072$ radian, below $10^{-5}$. Halving the tick terminates for every positive tolerance. This certificate covers dispersion in a homogeneous patch.
- For a weak internal mass tag, differentiate at fixed $p$. At fixed packet endpoints the stationary ray cancels the accompanying first-order change of path. On the principal band with $0<a<\pi/2$, the group speed and tag rate obey

$$v=\frac{\cos a\sin b}{\sin\Omega},\qquad
\frac{\partial\omega}{\partial m}=N\frac{\sin a\cos b}{\sin\Omega}
=N\sqrt{1-v^2}\cos b.$$

At rest the clock is exact. At $ph=\pi/2$ the tag stops although the geometric proper-time rate is positive. For small $ph$ the absolute rate error is at most $Np^2h^2/2$. The executable check represents the rotations by rational unit vectors within $2^{-40}$ radians and verifies the squared identities exactly for those vectors. A physical lattice tick would yield dispersion. A numerical tick can be refined.

## A photon and two masses meet the same receiver

Start with $N=1$ above and $13/15$ below. Each layer has proper width $1/8$. A photon and masses 2 and 3 depart at the same event, both material packets with incident group speed $5/13$. The lower receiver compares its own clock at light arrival and at the passage of the transmitted packet. In the ray limit $E/m=13/12$ on both sides, the lower group speed is $3/5$, the receiver interval is $77/300$ for both masses and the elapsed onboard time is $7/15$. This recovers the earlier material flight from a light-link update.

For the finite stream let $W_j=(R_j,L_{j-1})$. At fixed frequency the exact transfer over one site of mass angle $a_j$ satisfies

$$ W_{j+1}=\frac1{\cos a_j}
\begin{pmatrix}e^{i\omega h}&-i\sin a_j\\i\sin a_j&e^{-i\omega h}\end{pmatrix}W_j .$$

It preserves the flux $|R|^2-|L|^2$. Set $\sin(\omega h)=(13/12)\sin(mh)$ to keep the measured incident speed fixed. The transmitted speed is $\sqrt{1-[\sin(mNh)/\sin(\omega h)]^2}$. The right-moving eigenvector has component ratio $u=\sqrt{(1-v)/(1+v)}$ and the left-moving solution has ratio $1/u$. Both ratios are real on this transfer cut. Matching both components gives a reflected amplitude $(u_\mathrm{lower}-u_\mathrm{upper})/(1/u_\mathrm{upper}-u_\mathrm{lower})$. In the continuum step limit the incident ratio, reflected ratio and transmitted ratio are $2/3,\ 3/2,\ 1/2$. Exactly $1/16$ of the incident flux reflects and $15/16$ transmits. The ideal discontinuity reflects even at arbitrarily small numerical tick. The derivative of the transmitted phase gives the delay of a narrowband modulation between two right-component readouts. For a finite link calculation with both readouts on sites, use a tick of 1/104 or a subdivision of it. The two optical lengths then span exactly 13 and 15 intervals of 1/104. The masses below permit a steady narrowband readout. A sharply localized ray packet also requires a wavelength much shorter than the layers, achievable by scaling both masses upward and refining the tick.

| Mass | Tick | Receiver interval | Reflected flux |
| ---: | ---: | ---: | ---: |
| 2 | 1/104 | 0.25667235 | 0.06249201 |
| 3 | 1/104 | 0.25667945 | 0.06248202 |
| 2 | 1/416 | 0.25666702 | 0.06249950 |
| 3 | 1/416 | 0.25666747 | 0.06249888 |

For a different preparation, emit a right-moving pulse localized on a single site and record the first detector event with nonzero amplitude. On the 13 + 15 sites this occurs at tick 28, or exactly $7/30$ on the lower clock for light and both masses. Only the path travelling right at every tick can contribute. Its probability is the product of the squared cosine of each local mass angle, yielding 1, 0.9910653 and 0.9800078 for masses 0, 2 and 3. This broadband onset and the preceding transmitted group delay are operationally different readouts. A detector with a threshold above the first-bin probability could report a later time.

The tabulated values use outward 96-bit interval arithmetic. The archive also includes dispersion evaluated at three ticks for which the layer widths need interpolation. The sine uses alternating Taylor terms at angles at most one radian. [Calculation and exact intervals](data/research.json)

## Can an unresolved material preparation alter the weight?

Yes. Add two internal two-state exchanges to the direction pair. Let $X_d$ flip direction and $X_1,X_2$ flip the internal states. One internal contact has one variable endpoint and the other has two fixed endpoints. The complete eight-state rest Hamiltonian is

$$H(N)=mN X_d+qN X_1+q X_2.$$

Every bond is real and reciprocal. The full graph is bipartite, with zero diagonal and three neighbors at every vertex. Prepare the conserved internal eigenvalues $X_1=s,\ X_2=-s$, with $s=\pm1$. Both preparations have the same energy at $N=1$ for each direction mode. Within either sector the rest generator is exactly $mN X_d+sq(N-1)I$. Common offsets cancel in each within-sector transition and in an elastic local photon recoil at fixed $N$ and unchanged $s$. They enter spatial work. At low cadence the two weights per unit inertia are $1\pm q/m$, exactly $21/20$ and $19/20$ for $m=2,\ q=1/10$. The extra phase is the path integral of $sq(N-1)dt$ up to the conventional sign of evolution. Its exterior derivative is nonzero in a lapse gradient. Here the ungated dimer carries a physical reference to the common update rate. A theory with a purely conventional time label would need to supply a physical reference field for that term or derive the absence of such a dimer. This realizes the earlier extra clock force using the same real exchanges. [Eight-state calculation](hidden.py) · [Earlier local recoil construction](../recoil.py)

Two readouts establish that the preparation matters physically.

- **Rejoined clock paths.** Hold one arm at $N=1$ and the other at $4/5$, undo the known directional rotation in each arm and interfere them. Equal populations of the two conserved preparations give a signed fringe proportional to $\cos[2\pi(1-N)t]$ when the internal exchange rate is one turn per unit time. At $t=5/4$ the mixture has zero visibility. At $t=5/2$ it has unit visibility and the opposite fringe. Each arm returns to the same internal preparation. Both results are exact finite rotations. The caesium experiment below supplies no calibration of this hypothetical doublet.
- **Mobile source.** Put the source and probe on a four-site periodic ring, with symmetric hopping $1/3$ and $1/4$. Set $N=13/15$ on coincidence and one otherwise. The 128-state Hermitian Hamiltonian is invariant under a simultaneous translation. Prepare the probe at site 0, the source in $(|0\rangle+|1\rangle)/\sqrt2$, and the direction in its $X_d=+1$ state. The initial derivatives of source current from 0 to 1 are $7/75$ and $19/225$ in the two sectors, a difference $2/225$. At $t=1/4$ the two source probabilities at site 1 differ by more than 0.00027469. The 22nd-order unitary approximation bounds energy error below $5\times10^{-24}$ in the model's units. With row-sum bound $B=m+2q+2(J_\mathrm{source}+J_\mathrm{probe})$ the omitted state norm is at most $(Bt)^{23}/23!$. This autonomous example tests reciprocal motion and conservation. Its ring coupling supplies a contact potential. The long-range field of a gravitational source requires its own field evolution.

Complex conjugation in the site basis is compatible with every real bond above. The full particle–hole conjugation $J=Z_dZ_1Z_2 K$, with $K$ complex conjugation, also reverses the sign of the rest Hamiltonian. It exchanges the two prepared sectors. If a physical conjugation reversing $H$ instead preserves a complete reduced block, its real trace is zero and a common identity term in that block vanishes. A real diagonal streaming phase invariant under this conjugation is locally fixed to the positive sign on the branch near identity. This is a sufficient symmetry restriction on a two-direction model. A rule for actual material states must explain which preparation and bonds survive reduction. Real microscopic bonds and total energy conservation allow both preparations in the example.

## Which complete material spectra could force one variable endpoint?

Consider a finite, closed rest graph at uniform $N$, with zero onsite energies in a fixed microscopic basis. Each undirected bond has one assigned class $r=0,1,2$ and strength $g_eN^r$. Magnitudes $g_e$ and the graph are the same at all openings. Let $H_r$ be the corresponding unit-lapse matrices, so $H=H_0+NH_1+N^2H_2$. With all energy levels $E_i$ resolved including multiplicities, form the sum of *all* squared gaps. It can be computed from calibrated level differences even if some direct transitions are forbidden.

$$\sum_{i<j}(E_i-E_j)^2=d\,\mathrm{tr}(H^2)-(\mathrm{tr}\,H)^2
=2d\sum_e |g_e|^2 N^{2r_e}.$$

Divide by the fully open value. At availability $z=N^2$ the result is $Q(z)=w_0+w_1z+w_2z^2$, where $w_r$ is the fraction of total squared bond strength in class $r$. The weights are nonnegative and sum to one. At two known partial openings $0<z_1<z_2<1$, put $d_i=[Q(z_i)-z_i]/(1-z_i)$. Then

$$w_2=\frac{d_1-d_2}{z_2-z_1},\qquad w_0=d_1+z_1w_2,\qquad w_1=1-w_0-w_2.$$

**If both complete gap sums have the proper-time value $Q(z_i)=z_i$, every nonzero bond has one variable endpoint.** Thus $H(N)=NH(1)$ as an operator, including the binding exchanges represented by this graph. A single partial opening can hide $w_0=z w_2$. If both normalized $Q$ measurements have absolute error at most $\epsilon$, the inferred $w_2$ error is bounded by $\epsilon[(1-z_1)^{-1}+(1-z_2)^{-1}]/(z_2-z_1)$. The $w_0$ error is at most $\epsilon/(1-z_1)+z_1|\delta w_2|$. With $z_1=144/225,\ z_2=169/225,\ \epsilon=10^{-5}$ these bounds are 0.000612 and 0.000420 respectively. Common normalization errors must be included in the bounds on both $Q$. At terrestrial redshifts the inversion is poorly conditioned. [Exact inversion and controls](spectrum.py)

Even a complete first-order redshift can hide a mixture. For each distinct eigenspace projector $P_E$ of $H(1)$ every first-order energy has the proper slope exactly when $P_E(H_2-H_0)P_E=0$. This follows by diagonalizing the derivative in each degenerate space. Equivalently $H_2-H_0=[A,H(1)]$ for an antisymmetric real matrix $A$ in the real case. For $E\ne F$ choose $P_E A P_F=P_E(H_2-H_0)P_F/(F-E)$. A three-site star with links $1$ and $N^2$ has levels $0,\ \pm\sqrt{1+N^4}$. Every gap has the proper first derivative at $N=1$. Its normalized squared bright gap exceeds $N^2$ by $(1-N^2)^2/2$. Two openings recover weights $(1/2,0,1/2)$. For the eight-state counterexample, all 28 pairwise squared gaps recover $(1/402,401/402,0)$. Restricting spectroscopy to either prepared direction pair gives $Q=z$ and loses the evidence for the fixed bond.

This result targets an identifiable physical assumption. It covers the full zero-diagonal graph with disjoint bond classes. An arbitrary common onsite energy cancels from every gap. Unresolved sectors, lapse-dependent binding rates outside the three classes and state-dependent streaming require independent control. Even uniform scaling of a rest Hamiltonian needs an account of how its bound states propagate. If an isolated eigenmass couples to the direction-changing contact derived above, its ray obeys the proper-time law in the stated scale regime.

## If the tick is physical, what does rubidium imply?

At small momentum the exact curvature of the walk is $\partial_p^2\omega=h\cot(mNh)$. On release from rest, $\dot p=-(m+sq)N'$ in a weak smooth field. Dividing the optical-coordinate acceleration by its geodesic value $-N'/N$ gives $(1+sq/m)\,(mNh)\cot(mNh)$. At the reference $N=1$, photon recoil calibrates the kinetic mass $\mu=\tan(mh)/h$. In the isolated channel the resulting response is $R(x)=\arctan x/x$ with $x=h\mu$. This uses the measured inertial mass throughout.

Use the existing Stanford $^{85}\mathrm{Rb}-{}^{87}\mathrm{Rb}$ measurement and its combined statistical and systematic uncertainty. The predicted Eötvös ratio is $2(R_{85}-R_{87})/(R_{85}+R_{87})$. It is positive and increasing on the branch used here. The logarithmic derivative of $R$ is $x/[(1+x^2)\arctan x]-1$, decreasing because $(1-x^2)\arctan x-x<0$. The positive endpoint of the two-sided Gaussian 95% measurement band is $9.14027\times10^{-12}$. Fifty rational bisections with outward arctangent bounds give a crossing at $hm_uc^2/\hbar=2.82664031\times10^{-7}$. With the central CODATA atomic mass constant this gives $h\lesssim1.99736\times10^{-31}$ s, or $ch\lesssim5.98793\times10^{-23}$ m. These digits describe the numerical crossing.

This inference assumes one common **physical** tick, one coherent carrier for each whole isotope, the project's near-rest recoil and light momentum calibration, a common source and no compensating internal force. The leading acceleration applies at speeds small compared with light. A choice $sq/m=1/R(x)-1$ restores the nominal acceleration for an individual mass. Applying a walk separately to constituents would require calculating binding and the inertial calibration anew. The same rubidium record is scored once in the parent suite. [Isotope measurement and inputs](../README.md#what-the-public-experiments-say) · [Original experiment](https://doi.org/10.1103/PhysRevLett.125.191101) · [CODATA 2022 atomic mass constant](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf) · [Rational interval calculation](cadence.py)
