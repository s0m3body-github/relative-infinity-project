# Retarded exchange from two controlled impulses

## One arm and three source bodies

Take $T=L/c$, where $L$ is the calibrated empty arm. Use $L,T$ as units and set $c=1$ below. In the quiet laboratory chart the drive of rest mass $2m$ is at the origin. Two initially resting masses $m$ are at $x=\pm a$, $a=7/24$. A test clock is at $y=1$, with an instantaneously reflecting test mirror at $y=2$. All other coordinates vanish. The flash leaves at 0, reflects at 1 and returns at 2 in the empty calibration. In the driven and undriven runs the three initial masses, clock rates, light paths and boundary data are matched. The test clock and mirror respond freely and the clock's flash has negligible energy. Within a sphere of radius $6L$ start with the shared weak stationary field. Admit no additional incoming disturbance. The sphere contains the relevant past light cones for this comparison. The common initial accelerations in the baseline enter the drive difference only at higher gravitational order. Absorb static self energies into the source masses. Use separated small spherical end bodies in applying the point approximation.

One beam carries energy $E$ in either direction. Its emitted fraction per unit dimensionless time is $f(\tau)=630s^4(1-s)^4/w$ for $s=(\tau-d)/w$ in $[0,1]$, zero elsewhere, with $d=1/8,w=1/4$. Denote its cumulative integral by $F$. The clock's flash is already in flight throughout the drive. At leading recoil order the positive-side impulse in the body is $(E/c)F(t-a)$, the momentum in photons is $(E/c)[F(t)-F(t-a)]$, and the central face has taken the opposite launch impulse. Reflection symmetry cancels the two face reactions. A cut at $0<b<a$ transmits $(E/c)F(t-b)$ by time $t$. Subtract the accumulated body impulse to get the momentum still between the cut and mass. Oppositely oriented cuts match on every subdivision. The central stored energy decreases by $2EF(t)$. Photon energy in transit and energy deposited in both masses close this account. The absorbed energy includes internal energy. The exact special-relativistic end motion and a fixed-$E/mc^2$ bound are given separately. [Local drive and cut](source.py) · [Finite recoil](bounds.md)

## The gravitational law and the clock

Use the project's coasting material vertex $2(U\cdot V)^2-1$, a common quadratic geometry for light and clocks, additive retarded propagation at $c$, a quiet incoming boundary and normalization by static $G$. For conserved sources this gives $\bar h^{\mu\nu}=4G\int T^{\mu\nu}(t-r,\mathbf z)d^3z/r$ in harmonic coordinates of signature $-+++$. The trace reversal and the propagation condition specify this continuation to accelerations. They are physical assumptions. Linearized GR has the same response. Closely related GR calculations already cover emission of two opposite pulses and finite paths with emission and absorption. The present observable includes the source masses' recoil, the receiver motion, and the same clock's proper time. [Earlier vertex and boundary assumptions](../derivation.md#two-moving-ends) · [Rätzel, Wilkens and Menzel on opposite pulses](https://arxiv.org/abs/1607.01310) · [Finite light paths and absorption](https://arxiv.org/abs/1511.01023)

In $c=1$ units the harmonic quadratic field action and its coupling are $-(64\pi G)^{-1}\int \partial_\lambda h_{\mu\nu}\partial^\lambda\bar h^{\mu\nu}\,d^4x+\tfrac12\int h_{\mu\nu}T^{\mu\nu}\,d^4x$. Its variation gives $\Box\bar h^{\mu\nu}=-16\pi G T^{\mu\nu}$. Local momentum conservation makes the divergence constraint propagate with the retarded boundary condition. The end bodies collect the launched light by local four-momentum addition. The freely moving optical elements follow stationary proper time in the resulting geometry, and the flash follows its null rays. This specifies the weak material and gravitational update at the orders calculated here.

Temporarily put $E=1$ per side. In the plane $x=0$ write $P,S$ for the scalar retarded integrals of the changes in $T^{00},T^{xx}$, respectively. All matter current is along $x$, so $h_{0y}=0$. In the drive difference $h_{00}=2G(P+S)$ and $h_{00}+h_{yy}=4GP$. For a unit packet emitted at $\tau$, set $u=t-\tau$, $R_y=\sqrt{a^2+y^2}$, $b_y=a+R_y$, and write $H$ for a unit step. At leading recoil order,
$$
\begin{aligned}
 P/2={}&-H(u-y)/y + I
  + (1/R_y-a/R_y^2)H(u-b_y)-a(u-b_y)_+/R_y^3,\\
 S/2={}&I,\qquad I=\mathbf1_{y<u<b_y}/u .
\end{aligned}
$$
The first term removes the departed energy at the centre. On an outgoing photon trajectory the retarded kernel $1/[r(1-\mathbf n\cdot\mathbf v)]$ becomes $1/u$. At the end body, deposition supplies $H/R_y$ and the displaced rest mass supplies the spatial derivative of $(u-b_y)_+/R_y$ in the outward source direction, holding the impact time $a$ fixed in the differentiation. These terms enforce local energy and momentum conservation at both vertices. Add their retarded fields with weight $f(\tau)d\tau$. A prescription using only accelerated end masses omits the stress which carries their impulse. [Independent integration at finite recoil](independent.py)

The outgoing leg and mirror at reflection have yet to receive any drive signal. Write $U=P+S$. Perturb the incoming null travel time, the resting emitter's proper time and its geodesic position at reception. In units $GE/c^5$, in that order, the three contributions are
$$
 K=2\int_1^2 P(3-y,y)\,dy-\int_0^2 U(t,1)\,dt
     -\left.\partial_y\int_0^2 (2-t) U(t,y)\,dt\right|_{y=1}.
$$
The last sign follows because the emitter's positive displacement shortens the return arm. The geodesic acceleration in this chart is $+\partial_y h_{00}/2$. Proper time runs at $1-h_{00}/2$ at rest. The clock output includes all three terms. A change of coordinates redistributes the contributions and preserves their sum at the common events. [Independent detector-coordinate calculation](https://arxiv.org/abs/gr-qc/0406009)

For each emission the two intersections on the returning ray occur at $y_0=k/2$ and $y_a=k(k-2a)/[2(k-a)]$, $k=3-\tau$. Both lie strictly inside the arm. With $R=25/24$, $B=a+R=4/3$, the light term is
$$
4\{\log[2/(1+R)]+(k-a)(1/R-1)/a+a/R\}.
$$
For the two receiver terms put $U_*=2-\tau$, $V=U_*-b_y$, $D=U_*-y$, $e_1=1/R_y-a/R_y^2$, $e_2=-a/R_y^3$. Their antiderivatives, before multiplication by $-2$ or by $-2\partial_y$, are
$$
-D/y+2\log(b_y/y)+e_1V+e_2V^2/2,
\qquad
-D^2/(2y)+2[U_*\log(b_y/y)-(b_y-y)]+e_1V^2/2+e_2V^3/6 .
$$
Combining at $y=1$ leaves $4\log(36/49)$ plus a cubic polynomial in emission time. Integration against the positive pulse gives the exact coefficient
$$
 K_{\rm abs}=\frac{9979067929}{9625000000}+4\log(36/49).
$$
The three contributions are −0.31104858, −0.18156174 and +0.29619116. Using the full retarded integrals and a numerical spatial derivative independently gives −0.19641916044. [Closed calculation](echo.py) · [Reproduction and numerical certificate](results/driven.json)

## Two coasting-equivalent laws

Keep the same apparatus and measured drive. The minimal law couples the conserved matter stress directly to geometry. A rival actuator has an additional local response $-\int Q(t) R_{0x0x}\,dt$ in its rest tetrad. Write $Q=\eta a^3 f(t)$ in the normalized units. Dimensionally this is a mass-energy quadrupole proportional to the local opposed launch force, the cube of the calibrated actuator response length, and the appropriate power of $c$. Here the response length is chosen as the physical initial gap. The coefficient is a proposed material constant. Both source preparations have the same externally supplied work history at zeroth order. The extra response vanishes in every force-free coasting calibration. Expanding the added action gives a conserved compact multipole
$$
 \delta T^{00}=Q\,\partial_x^2\delta^3,\quad
 \delta T^{0x}=-\dot Q\,\partial_x\delta^3,\quad
 \delta T^{xx}=\ddot Q\,\delta^3 .
$$
All its total energy and momentum monopoles vanish. It represents an effective tidal coupling of the driven material. The positive kinetic energy of the free tensor wave is common to both laws. A microscopic realization and additional work at radiation-reaction order would need a material model.

On the transverse ray this adds $P_Q=-Q'(t-y)/y^2-Q(t-y)/y^3$, $S_Q=Q''(t-y)/y$. The returning null integral is an endpoint difference and vanishes after the full pulse. The clock and receiver give $-5\int Q+3\int tQ$. With $\eta=1/64$ the return shifts by a further **$-5831/3538944$**. Choosing the two constants before evaluating any eclipse keeps this distinction independent of astronomical timing. Subdividing either calculation cannot reconcile the disjoint finite-recoil intervals. [Proof and intervals](bounds.md)

A separate physical preparation reflects packets of energy $E/2$ at each end and reabsorbs them at the centre. Elastic bodies acquire the same leading impulse $E/c$ without changing rest mass. Relative to absorption, the change in $P$ for each emission is $[H(u-y)+H(u-2a-y)]/y-2H(u-b_y)/R_y+I_{\rm in}-I$, with $I_{\rm in}=\mathbf1_{b_y<u<2a+y}/(u-2a)$. The change in $S$ is $I_{\rm in}-I$. Substitution gives $K_{\rm refl}=45210550243/43312500000+4\log(3/4)=-0.10690606197$. The direct numerical integration gives −0.10690606208. A finite-speed reflection has Doppler work at next recoil order. The finite-speed enclosure below covers absorption. [Elastic ledger and integral](reflection.py)

### A resolved actuator with three reservoirs

The same ambiguity survives when the actuator has a specified width. Fit the absorbing apparatus with three quiet reservoirs at $x=-b,0,b$, $b=20/99$, joined by two energy-carrying links. Send the launch command locally to all three along paths of length $b$ including any local delay. Give the two readings identical resting hardware, beams, control signals and impulse. The material parameter $\eta$ controls how strongly the launch command redistributes stored energy. Choose $\eta=0$ or $1/64$ before computing either reading. Put $Q_b(t)=\eta a^3 f(t-b)$ and $p_b(x)=(b-|x|)_+/b^2$. The changes in density, current and traction along the source line are $Q_b p_b''$, $-\dot Q_b p_b'$ and $\ddot Q_b p_b$. Their local energy and momentum balances follow by differentiation, including the jumps at the three reservoirs. The changes in stored energy have weights $(1,-2,1)/b^2$. The two currents are constant along each link, and traction tends to zero at the outer ends. Integrated energy and momentum changes are both zero. The signed variations can sit on positive rest energy in the reservoirs and links at sufficiently weak drive. The transverse size and the constitutive work that would realize this ideal link stress remain physical inputs.

The common field action admits this second local material term, $-\int Q_b(t)p_b(x)R_{0x0x}(t,x)\,dx\,dt$. Two integrations by parts reproduce the three stress components above. The temporal control at a link event can arrive from the launch port before the prescribed delay expires. Receiver response is evaluated with the same clock law in both models.

The retarded potential of each reservoir is $Q_b(t-r)/r$, $r=\sqrt{x^2+y^2}$. Along the returning ray the substitution $u=3-y-r$ transforms its integral over the full pulse into $\int Q_b(u)/(3-u)\,du$, independent of the reservoir position. The three light-path terms cancel. The link traction and its first time moment integrate to zero at the receiving clock. In the remaining clock and displacement terms use the reservoir-weighted potential $W(y)=2[1/\sqrt{b^2+y^2}-1/y]/b^2$. At $y=1$, write $r=101/99$. Then $W=-2/[r(r+1)]$ and $W'=2(r^2+r+1)/[r^3(r+1)]$. With $I_k=\int t^k Q_b(t)\,dt$, the total shift is
$$
 -I_0W-(2I_0-I_1)W'=-54146387141/40513083801600 .
$$
Here $I_1/I_0=1/4+b$. This makes the return coefficient **−0.19775567634**. At the stated finite recoil ratio its interval is **[−0.19777387, −0.19773749]**, disjoint from the minimal law. In the far field the links add $(1-\mu^2)\eta a^3\int p_b(x) f'''(u-b+\mu x)\,dx$ to the outgoing wave derivative. At broadside their net contribution to the complete optical gate is zero. Individual times can distinguish them. [Exact finite-contact calculation](contact.py) · [Enclosures and example direction](results/driven.json)

Direct numerical integration of the retarded density at all three reservoirs and the varying traction on both links gives $-0.00133651604$. In the same normalization the light-path change is below $5\times10^{-18}$ numerically, the proper-clock term is $+0.00037620922$, and the receiving-end displacement contributes $-0.00171272526$. [Independent integration](independent.py)

## Radiation and the rotated detector

On a distant ray with direction cosine $\mu$ to the source axis, the only leading spatial stress is $T^{xx}$ of the flying packets. In the transverse axes whose first axis is the projected source axis, the emitted plus shear in units $2GE/(c^4 r)$ is
$$
 H(u,\mu)=(1-\mu^2)
  \left[\int_0^a\!\{f(u-(1-\mu)s)+f(u-(1+\mu)s)\}\,ds
          +\eta a^3 f''(u)\right].
$$
The integral retains the finite drive flight time. The derivative $N=\partial_u H$ of its minimal part is $2f(u)-(1+\mu)f(u-a(1-\mu))-(1-\mu)f(u-a(1+\mu))$. The local squared-wave flux gives total energy in units $GE^2/(c^5T)$ equal to $\int_0^1 d\mu\int N^2du$. The positive-axis hemisphere carries momentum $\frac12\int_0^1\mu\,d\mu\int N^2du$ in units of that energy scale divided by $c$. The other hemisphere carries its negative. For absorption these coefficients are **37.37095267 and ±7.30412293**. The added tidal contact gives 252.50894217 and ±40.04746402. These are isolated-source wave-zone fluxes. The ratios to the material energy are small when $GE/(c^5T)\ll1$ with the stated source strengths. The rest mass displaced after the absorption enters $T^{00}$. Kinetic $T^{xx}$ of the recoiling bodies is of next order in $E/(mc^2)$.

The actual computation uses rational polynomial quadratures. Translates of $f$ change their overlap at $\mu=1-w/a$ and $w/(2a)$. On each interval the autocorrelations are polynomials, including the $f'''$ term from the extra contact. Integrating their pieces to degree 20 for energy or 21 for hemisphere momentum is exact. The finite outer radiative coefficient's energy passing two radii is the same at matched retarded times. At an intermediate time their flux integrals differ by the positive wave energy still in the shell. The canonical field equation gives $\partial_\mu t_g^{\mu\nu}=-T^{\alpha\beta}\partial^\nu h_{\alpha\beta}/2$ in harmonic gauge. Material and interaction work pay for the field change. At this order the calculation supplies the radiated work and global zero net kick by symmetry. It leaves the individual finite-size bodies' post-radiation-reaction trajectories open. [Exact radiation and optical calculation](radiation.py) · [Vacuum momentum before the clock responds](bounds.md#momentum-on-a-finite-internal-cut)

For the separate broadside interferometer, calibrate two equal single-reflection arms of light time $T$. Use the retarded gate $0\le u\le2$. At $\mu=0$ the minimal shear is $2[F(u)-F(u-a)]$ with gate integral $2a$. The extra contact integrates to zero on this complete gate. The aligned fractional differential delay is $2GE\,a/(c^4 r)$ where $a=7/24$ is the dimensionless gap. An arm $(n_x,n_y)$ multiplies it by $n_x^2-n_y^2$. The rational unit arms $(120,119)/169$ and $(119,120)/169$ give $\pm239/28561$. The half-separation is the sharp lower error of assigning one answer to both. One orientation bit suffices for just these two settings with the scale known. This comparison predicts the same signed pattern as the existing supplied-wave benchmark with a different pulse shape derived from this apparatus. The finite-distance near-field echo above uses the full retarded kernel. The distant detector calculation predicts the leading $1/r$ coefficient for arms small compared to $r$. [Earlier input-wave benchmark](../../../../../gravity/vacuum_wave/interferometer.py)
