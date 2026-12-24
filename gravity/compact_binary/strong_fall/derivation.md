# What makes a body hard to accelerate?

The follow-up calculates the common-boost inertia to all binding orders, tests a separate ratio-dependent work at fixed material and bounds the returning clock. [Proof and signed reading](moving_shell/derivation.md)

Use units with $G=c=1$. A length $q$ is the external gravitational monopole and an energy $W$ has units of length in this convention. The positive load $u$ slows an internal clock by a factor $f(u)$. The original reciprocal material transfer gives $f_1=(2-u)/(2+u)$. Its source response is $a=-df/du>0$. Two-ended light moves at $f^2$ in the empty calibration coordinates. A local ruler measures $dr/f$, and a slow dilute material packet has energy $E^2=m^2 f^2+f^4 p^2$. These are independent physical inputs to the extension to bound bodies. [Original contact laws and Mercury calculation](../../../foundations/local_dynamics/contact_clock/derivation.md#what-a-moving-clock-predicts)

## A finite, settled body

Take concentric radii $0=r_0<r_1<\cdots<r_N$. Assign each layer's energy and its load to its outer node. Its physical volume is $V_i=(4\pi/3)(r_i^3-r_{i-1}^3)/f_i^3$. Keep its material content fixed. Let $E_i(V_i)$ be its proper energy and $P_i=-dE_i/dV_i$. Hold the exterior uniform load $U$ fixed. The work to make the entire configuration is
$$
  W=F+\sum_i f_i E_i,\qquad
  F=\tfrac12\sum_{\rm links} C_{ij}(u_i-u_j)^2,\qquad
  C_{ij}=\frac{r_i r_j}{r_j-r_i}.
$$
The central node carries zero incoming flux. Attach one finite terminal of strength $r_N$ to $U$. An outer shell at any $B>r_N$, followed by a terminal of strength $B$, is exactly the same circuit in series. It carries the monopole's remaining work $q^2/(2B)$. This solves the isolated exterior without storing infinitely many cells. A wall *held* at $U$ at $B$ defines a second physical experiment. Its work omits that exterior term.

Vary each load. The outgoing flux less the incoming flux is $q_i=a_i(E_i+3P_iV_i)$. The factor three comes from varying the physical volume while holding the coordinate radii fixed. Write $q=\sum q_i$ and assume $q_i>0$. The derivative of the stationary work with respect to the external load is $-q$, so the active source equals the passive force coefficient. Vary all material radii by a common scale. Each matched conductance scales linearly and each volume scales cubically. Stationarity gives $F=3\sum f_iP_iV_i$. At the grounded wall it gives $F+q^2/(2B)=3\sum f_iP_iV_i$. This last term follows from $r\,dC_{rB}/dr=C_{rB}+C_{rB}^2/B$. Thus
$$
 \frac{W}{q}=\left\langle \frac f a\right\rangle_q
   \quad\text{(matched terminal)},\qquad
 \frac{W}{q}=\left\langle \frac f a\right\rangle_q-\frac{q}{2B}
   \quad\text{(grounded wall)}.
$$
Brackets denote an average over the positive charges $q_i$. The identity uses two independent variations of one work. Choosing $E_i=B_i+K_i/V_i$ gives explicit positive examples. The code solves for the layer pressures from each radial variation and checks both original equations on rational multi-layer configurations. Stability or the equation of state of a real star requires additional physics. [Exact finite examples](material.py) · [Executable checks](../../../simulator/test_strong_fall.py)

## Whole-energy inertia and the pulsar

First specify slow translational inertia to be $M=W$ for the entire settled object in the common reference units. The earlier packet law fixes a dilute particle's motion. Identifying its composite extension with the full stationary energy is an extra choice. The leading orbital action is $\sum_A [M_A v_A^2/2-W_A]+\sum_{A<B}q_A q_B/d_{AB}$. The reciprocal force conserves the total orbital momentum here. It describes well-separated, adiabatic monopoles. A spinning, tidally deformed body and higher orbital orders need a dynamical calculation. In the common external field of the outer companion the signed effect is
$$
 g_A=q_A/M_A,\qquad \Delta_{P I}=g_P/g_I-1 .
$$
The subscript $P$ denotes the pulsar and $I$ its inner companion. A positive value means the pulsar falls faster. In terms of the timing paper's pair constants, $G_{PO}/G_{IO}=g_P/g_I$. With equal white-dwarf responses $g_I=g_O$, rescaling the weak $G$ by their common $g_I^2$ gives exactly the published single Newtonian violation parameter. The geometry delays and remaining relativistic timing effects use the published reduction. An unrestricted model with distinct white-dwarf responses supplies another independent pair coupling for the orbital fit. A maximum load $10^{-3}$ in both dwarfs would, for example, bound each $g-1$ below 0.251 ppm for the one-transfer law. The observational comparison below uses the one-parameter reduction explicitly. [Definitions in Voisin et al., §3.3](https://arxiv.org/pdf/2411.10066) · [Equations of motion and fitted strong-field parameters](https://arxiv.org/abs/2005.01388)

Split a fixed load into $n$ equal physical transfers in succession. This changes the response law. Inserting a radial node in an empty field link leaves the response law fixed. Exactly,
$$
 f_n(u)=\left(\frac{1-u/(2n)}{1+u/(2n)}\right)^n,\qquad
 \frac{f_n}{a_n}=1-\frac{u^2}{4n^2},\qquad
 \Delta_{P I}=\frac{m_P-m_I}{4n^2-m_P},\qquad m_A=\langle u^2\rangle_{q,A}.
$$
Both ends must be able to run, so $0\le u<2n$. All these rates have the empty calibration $f(0)=1,\ f'(0)=-1,\ f''(0)=1$ and the same weak Mercury advance of 42.9806 arcseconds per century. The first binding correction to whole-energy inertia cancels for every $n$. The pulsar tests the next order.

**External material controls.** Ransom et al. measure a spin period of 2.73258863244(9) ms and infer masses 1.4378(13) and 0.19751(15) solar masses from timing. The inner companion's optical mass ratio is 0.1364 ± 0.0015. Its spectrum and timing mass together give radius 0.091 ± 0.005 solar radii. The nominal solar mass length is about 1,477 m, giving approximate monopole lengths of 2,123 m and 292 m on that conversion. Use generous conditional bounds $q_P\ge1900$ m, $q_I\le350$ m and $P_{\rm spin}\le3$ ms. Orbital mass measures products such as $q_P g_I$. The conversion to an isolated active monopole assumes weak companions and the adopted orbital reduction. The allowance also exceeds the measured systemic Doppler correction. [Discovery and mass solution](https://arxiv.org/abs/1401.0535) · [Optical spectrum and velocities](https://arxiv.org/abs/1402.0407) · [Later timing calibration](https://arxiv.org/abs/2005.01388) · [IAU nominal mass parameter](https://arxiv.org/abs/1510.07674)

Treat the pulsar as spherical with its gravitating material enclosed by a corotating equator. Coordinate light speed $f^2 c\le c$ implies $R_P\le cP_{\rm spin}/(2\pi)<143.141$ km. The potential at every charged layer is at least $q_P/R_P$ for the matched terminal and nonnegative $U$. The bound uses no nuclear pressure law or fitted neutron-star radius. A pulse pattern that rotates independently of the bulk, nonspherical stress or rotational contributions to inertia can alter this application.

Give the inner companion any nonnegative active profile obeying $q(<r)\le (4\pi/3)(G/c^2)\rho_*r^3$ in the calibrated radial coordinates, with $\rho_*=10^{15}$ kg/m³ and $G\le6.675\times10^{-11}$ in SI units. This concentration bound is an independent material **assumption**. For scale, the calculated helium inverse-beta threshold is $1.37\times10^{14}$ kg/m³ in ordinary matter. The optical spectrum samples the companion's surface. Neither measures its central active density, which includes pressure and the conversion from proper to coordinate volume. [Helium calculation, Table III](https://arxiv.org/pdf/1012.0154#page=12) · [Companion spectroscopy](https://arxiv.org/abs/1402.0407) · [CODATA gravitational constant](https://physics.nist.gov/cgi-bin/cuu/Value?bg)

At enclosed charge fraction $s$, the smallest allowed radius is $r_*s^{1/3}$, where $r_*^3=3q_I c^2/(4\pi G\rho_*)$. Summing the monopole potential $dq'/\max(r,r')$ with these minimum radii gives $u(s)\le U+x(3-s^{2/3})/2$, $x=q_I/r_*$. Integrating its square over $0\le s\le1$ gives
$$
 m_I\le U^2+\tfrac{12}{5}Ux+\tfrac{51}{35}x^2.
$$
A finite layer occupying an interval of charge rank has a constant radius on that interval. The same proof applies to jumps. Increasing $q_I$ increases $x$. With $0\le U\le10^{-5}$, the two bounds are $m_I\le0.000076768$ and $m_P\ge0.0001761907$. The latter uses zero ambient load as the least possible. They give a one-transfer lower bound of **+24.85687 ppm**. To reach the 2.29 ppm limit while changing only one control requires $R_P\ge204.9688$ km or $\rho_*\ge3.21296\times10^{15}$ kg/m³, respectively. Neither condition alone suffices to fit the data. A genuinely grounded wall at $10^9$ m subtracts $q/B$ from each monopole potential and $q/(2B)$ from $W/q$. The resulting one-transfer floor is +25.6193 ppm. [Outward-rounded calculation](records.py) · [Independent timing records](README.md#what-the-telescopes-measured)

## Which rate removes the interior dependence?

Require $q/M=1$ for **every** reachable, isolated equilibrium, including a single shell at each load in the stated interval. Under whole-energy inertia the single shell forces $f/a=1$ point by point. The normalization and equation $f'=-f$ give $f=e^{-u}$. Conversely the virial identity gives $q/M=1$ for every such collection of layers. For universal equality at only one pair of stars this inference would be underdetermined. The conclusion depends on the matched boundary, the field energy, the physical volumes and the choice of inertia.

A finite calculation suffices to any specified precision. In the equal-transfer family, for $u\le u_*<2n$,
$$
 0\le1/f_n\cdot e^{-u}-1=\exp(\epsilon_n)-1,\qquad
 0\le\epsilon_n=-u-\log f_n\le \frac{u^3}{12n^2[1-u^2/(4n^2)]}.
$$
This follows by bounding the odd-power remainder of $\log[(1-z)/(1+z)]$, $z=u/(2n)$, by a geometric tail. For the acceleration of any allowed body the sharper bound is $0\le g-1\le u_*^2/(4n^2-u_*^2)$. At $u_*=1/4$ and tolerance one part per million, **126** equal rational transfers suffice and 125 fails the single-shell worst case. The exponential can also be evaluated directly with an integer Taylor enclosure. This is a finite accuracy statement about a reading. The experiment leaves the microscopic number of contacts undetermined. [Rational certificate](material.py) · [Finite exponential enclosure](../../../foundations/finite_math/relative_infinity_exponential.py)

## Calculate the inertia from a moving scalar field

A different explicit completion lets the dilute clock law act locally on the material. Give each element the action $-f E(\gamma V)/\gamma$ with $\gamma=(1-v^2/f^4)^{-1/2}$. At a given coordinate shape, the comoving volume is $\gamma V$. Add the scalar field Lagrangian density $[f^{-4}(\partial_tu)^2-|\nabla u|^2]/(8\pi)$. Its static radial energy is exactly the same conductance energy for a monopole interpolated as $1/r$ between contacts. In the empty calibration $u=0$ the field and the pulse both propagate at $c$. This specifies an additional kinetic law. It omits vector, shear and independent material momentum fields.

Translate an isolated stationary profile slowly, including its exterior field. Changes in equilibrium shape of order $v^2$ multiply vanishing first variations. With this scalar and an isotropic unspun body there is no internal motion of order $v$ relative to the translating profile. The quadratic action gives
$$
 M_{\rm move}=\sum_i f_i^{-3}(E_i+P_i V_i)
       +\frac23\int f^{-4}\,dF,\qquad
 \int_i h(u)\,dF=\frac{Q_i}{2}\int_{u_{i+1}}^{u_i} h(u)\,du .
$$
Here $Q_i$ is the enclosed charge on the link. The factor $1/3$ comes from averaging the squared projection of the velocity on the radial field. The inertia of the scalar field is positive. Each integral lies between the two endpoint weights times the link energy. This gives a finite bound on the entire monopole, including the terminal tail. Finite tests evaluate the positive material terms and both field bounds on the actual equilibria.

For $f=1-u+ku^2+O(u^3)$, $\mu=\langle u\rangle_q=2F/q$ at $U=0$. Substitute $E=q_i/a_i-3P_iV_i$ into the last equation. The pressure term $-2\sum f_i^{-3}P_iV_i$ cancels $2F/3$ at leading binding order by the virial relation. The remaining material factor is $f^{-3}/a=1+(3+2k)u+O(u^2)$. If the field instead has a regular kinetic coefficient with empty value $\kappa$ relative to the measured wave normalization, it adds $(\kappa-1)\mu/3$ to $M_{\rm move}/q$. In terms of negative binding fraction $x=-F/q$,
$$
  g_{\rm move}=1+\eta x+O(u_{\max}\mu),\qquad
  \eta=2[3+2k+(\kappa-1)/3].
$$
Mercury with two-ended light fixes $k$ near $1/2$. Reciprocity fixes it exactly. With the measured empty light speed assigned to this field, $\kappa=1$ gives **$\eta=8$**. Any nonnegative scalar kinetic normalization at $k=1/2$ gives $\eta\ge22/3$. Forcing $\eta=0$ at $\kappa=1$ requires $k=-3/2$, which would give about **71.63** arcseconds per century at Mercury. Forcing it at $k=1/2$ requires a negative kinetic coefficient, $-11$. Subdividing the reciprocal transfer or using the exponential leaves $k=1/2$. Thus changing only the clock function within this family cannot repair the two measured weak-field coefficients.

**Error bound for the one-transfer score.** Set $h=f^{-4}$. For $0\le u\le1/16$, write $z=u/(1-u/2)$, so $h=(1+z)^4$, $z\le32u/31$ and $0\le z-u\le16u^2/31$. Expansion gives $|h-1-4u|\le10u^2$, $0\le h-1\le5u$, and $|(1-u^2/4)h-1-4u|\le11u^2$. The signed field and pressure difference in $M_{\rm move}/q$ is $2F/(3q)$ times the difference of two weighted averages of $h$, because $3\sum fPV=F$. Nonnegative pressure bounds its absolute size by $5u_{\max}\mu/3$. Hence $|M_{\rm move}/q-1-4\mu|\le13u_{\max}\mu$. Inverting the positive factor bounds $|g_{\rm move}-1+4\mu|\le 38u_{\max}\mu$. The implementation reserves 64 in this last bound.

Use the published Earth-minus-Moon binding difference $-4.45\times10^{-10}$, allow a further 10% either way on it, and bound the isolated internal loads of each body by $10^{-7}$. These are conservative input allowances, conditional on ordinary terrestrial and lunar interiors. The one-transfer prediction is $-3.560\times10^{-9}$, with the whole interval $[-3.91728,-3.20272]\times10^{-9}$. GR gives zero. Lunar laser ranging yields $(-0.8\pm1.3)\times10^{-13}$. The trial assumes composition-independent bare matter and uses the published inference of a common-field differential acceleration. A direct lunar ephemeris for this scalar, including preferred-frame forces, spins, tides and all propagated delays, would test whether additional orbital signals can masquerade as this coefficient. Neither this calculation nor the pulsar reduction supplies that ephemeris. [Lunar laser experiment](https://arxiv.org/abs/1203.2150) · [Existing input and binding estimate](../../../foundations/local_dynamics/contact_clock/data/lunar_fall.csv)

## Later lunar echoes and the missing momentum

Williams et al. give a signed conversion $S=-2.94\times10^{10}$ m from unit Earth-minus-Moon acceleration difference to the coefficient of $\cos D$ in the lunar distance. Here $D$ advances over a synodic month. The quoted accelerations already allow for radiation pressure and thermal expansion of the reflectors. With the scalar inertia the nominal range term is **+104.664 m**. The project previously obtained the same leading coefficient for a pair interaction referenced to a physical external rest frame. This calculation obtains it from an explicit scalar kinetic energy, bounds the higher binding terms, and checks the signal on later echoes. [Lunar reduction, Eqs. 7–8 and Tables 1–2](https://arxiv.org/pdf/1203.2150#page=5) · [Earlier two-velocity calculation](../../../foundations/local_dynamics/contact_clock/recoil/derivation.md#inertia-of-a-closed-body)

Use all 620 APOLLO clock records dated 2019–2020. Subtract the historical DE421 round trip from the measured round trip and multiply by $c/2$ for the one-way equivalent. Repeat on the project's degree-four orbit calibrated through 2018. Each night has total weight one. Compute the lunar mean elongation at each UTC observation converted to TT. Project its cosine off six initial orbit derivatives, one offset for each of five reflectors, an affine time slope and the sine at the same frequency. Both fits use the same orbit derivatives from the degree-four integration. The remaining cosine has weighted RMS 0.5231, so a change of observing schedule or clock zero cannot absorb the entire signal within this fit. [APOLLO corrected clock measurements](https://zenodo.org/records/7818557) · [Archived trajectories and orbit derivatives](../../orbits/lunar_echo/README.md) · [IERS fundamental argument implemented by ERFA](https://github.com/liberfa/erfa/blob/master/src/fad03.c)

The measured-minus-forecast amplitude is **−0.00939 ± 0.00454 m** for DE421 and **−0.07322 ± 0.00464 m** for the degree-four orbit. These errors group all returns from a calendar month, with 22 groups in 69 observing nights. The 64 mm change of baseline exceeds either statistical error. Both amplitudes are small compared with the predicted 104.664 m. With $w_i$ the square root of the night weight and $d$ the nuisance-projected $w_i\cos D_i$, any vector of range residuals $e_i$ after fitting nuisances obeys
$$
  \max_i |e_i| \ \ge\ |A-\widehat A|\,\|d\|^2/\sum_i|w_i d_i|.
$$
For the nominal prediction this is **64.78 m** on the DE421 baseline. Using the full weak-field and binding allowances still leaves **58.27 m** on that baseline and **58.31 m** on the degree-four baseline, rounded down. These are lower bounds within the stated linear response, evaluated numerically. A unit cosine added to the observed times is recovered to floating-point precision. Each reflector, orbital perturbation and alternate baseline reuses the same 620 measurements. [Calculation](lunar.py) · [Measured amplitudes and sensitivity](results/lunar.json)

The project already has an independent weak relative-motion rule. Its vertex $2(U_a\cdot U_b)^2-1$ contributes $-4(Gm_am_b/r)\,\mathbf v_a\cdot\mathbf v_b/c^2$ to the leading mixed velocity dependence of a pair. A uniform boost reduces the scalar-like inertia by $8F/c^2$ at first binding order, exactly the amount required here. The same coefficient predicts a gyroscope drift of −39.22 milliarcseconds per year against −37.2 ± 7.2 measured. Linearized GR shares this coasting result. Its agreement fixes only the first order of the composite inertia. [Coasting action and support stresses](../../../foundations/local_dynamics/contact_clock/recoil/derivation.md#inertia-of-a-closed-body) · [Gravity Probe B measurement](https://arxiv.org/abs/1105.3456)

The triple specifies the next coefficient to calculate. Write the physical inertia $M_A=W_A(1+\xi_A)$. Under the one-transfer rate and the stated controls the red-noise limit requires
$$
 \frac{1+\xi_P}{1+\xi_I}-1
    \ \ge\ \frac{1+24.85687\times10^{-6}}{1+2.29\times10^{-6}}-1
    \ >\ 22.56\ {\rm ppm}.
$$
Exact universal fall for every isolated star would require $M-W=q\langle u^2\rangle_q/4$. For a single shell this is $q^3/(4R^2)$. Calculating that kinetic term from an independently specified exchange between moving sources would test whether the original contact clock can survive. Assigning this value as a mass definition would merely enforce the answer.

## A separate ray from Sagittarius A*

Keep the calibrated light law in a static spherical monopole $u=q/r$, use an absorbing or optically dark inner boundary below the unstable circular ray, and assume geometrical optics, isotropy and zero spin. The extremum of $b(r)=r/f(q/r)^2$ obeys $2u\,a/f=1$. This is a minimum on the running exterior branch. For $f_n$, $r_{\rm ph}/q=1+\sqrt{1+1/(4n^2)}$. For the exponential it is $2$ and $b_{\rm crit}=2e q$. For one transfer $b_{\rm crit}=(11+5\sqrt5)q/4$. A distant observer at $r_o$ measures $\sin\theta=b_{\rm crit} f(q/r_o)^2/r_o$. Using the distant-observer formula at $r_o\ge10^9 q$ changes the angular scale by less than three parts per billion. Calibrating $q/D$ from a stellar orbit and the brightness-ring to shadow conversion have far larger uncertainties.

The exponential optical and clock laws give the known static exponential metric in isotropic coordinates. Its extension and inner boundary are separate physical assumptions. A dark critical curve does not establish a horizon. EHT Paper VI Table 2 uses one observing campaign, four reconstruction methods, three emission calibrations and two orbital priors. For the default image analysis and magnetohydrodynamic calibration the exponential result falls inside the Keck interval and outside the VLTI interval. Across all 24 rounded 68% intervals it lies inside 7, compared with 5 for one transfer and 15 for Schwarzschild. These counts describe the dependence on analysis choices and carry no joint significance. Any rotating, reflective or bright-inner-boundary version requires another prediction. [Earlier exponential metric](https://doi.org/10.1103/PhysRevD.98.084048) · [EHT Paper VI, Table 2](https://arxiv.org/pdf/2311.09484) · [Twenty-two alternative reductions](shadow_variants.csv) · [Two default reductions](../../spherical_collapse/exchange/data/sgra.csv)
