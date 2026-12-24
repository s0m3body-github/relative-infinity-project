# A finite source and two returning phases

## What a closed source can emit

Use the empty laboratory’s Cartesian radar coordinates, with its beam-splitter clock defining time. Work at first order in the shear of the weak field. Begin with a material cell of transverse area $A$. Include its bars, spring, hinge, latch and binding stresses in a symmetric $T^{\mu\nu}$. Require vanishing material flux and traction at the cell boundary, or compact support wholly inside it. In this cell $\partial_\mu T^{\mu\nu}=0$ at the leading matter order, with $x^0=ct$. Multiply energy conservation by $x^2-y^2$, integrate by parts, use momentum conservation and integrate by parts a second time. This gives
$$
 D={1\over4Ac^2}\int T^{00}(x^2-y^2)\,d^3x,\qquad
 \dot D={1\over2Ac}\int(xT^{0x}-yT^{0y})\,d^3x,\qquad
 \ddot D=\Pi={1\over2A}\int(T^{xx}-T^{yy})\,d^3x .
$$
$D$ has units of kg and $\Pi$ of energy per area. Under weak self-coupling the last equality is a leading-order material identity. In the quadratic effective action below it also holds exactly for the linear displacement variable. External clamps would add boundary moments. A comparable smooth moment identity already appears in the project's radiating binary calculation. [Conserved binding stress and quadrupole](../../../../../gravity/compact_binary/README.md)

Take two particles with four-momenta $(5/4,\pm3/4,0)mc$. An ideal reflection in a 45° face exchanges their $x$ and $y$ momenta. Each keeps its positive energy and unit mass shell. The impulses are opposite. This local collision allows a change of direction. It does not specify the stress in the object producing the reflections. In the earlier history $+\Pi_0$ for $T$, then $-\Pi_0$ for $T$, direct integration gives $\dot D(2T)=0$ and $D(2T)-D(0)=\Pi_0T^2$ for an initially stationary cell. An isolated redirector returning its complete mass distribution to its initial shape is an explicit counterexample to identifying its total shear with this particle-only schedule. The older transversely uniform driven sheet admitted exterior supplies. [Prescribed switch and causal footprint](../derivation.md#a-specified-source-boundary-and-clock)

## The released pair

Use the earlier equal-arm detector at $z=3cT$, with no incoming wave and freely falling, initially comoving mirrors. Each one-way empty light time is $T$. This source replaces the prescribed relativistic particle streams with nonrelativistic rotors. Use identical cells over the causal footprint of the two returns. A disk of radius $6cT$ suffices for the homogenized sheet over this interval. Both beams start with quiet histories. Only the plane-uniform polarization is evolved. The transverse size of a source element and its acoustic equilibration time must be small on the resolved scales for this material reduction. The local time of latch release is prepared throughout the patch. A spatially resolved latch and launch mechanism would introduce additional input.

Two slender, balanced rotors, each of moment of inertia $I$ about their common free centre, have equilibrium angles $+\pi/4$ and $-\pi/4$ to the first arm. The symmetric motion has angles $\pm(\pi/4+x)$. In the transverse chart the spatial metric on the sheet is $\mathrm{diag}(1+h,1-h)$. A rod at angle $\theta$ has proper direction $\theta-h\sin(2\theta)/2$ to first order. Its extension angle from equilibrium is therefore $s=x-\lambda h$, with $\lambda=1/2$. The opposite angular momenta cancel at every step. Expanding the mass moment gives $D-D_{\rm eq}=-J\lambda x$, with $J=2I/A$. Neglect rotor thickness, longitudinal deformation and the rest inertia of the hinge and spring in this mode. A massive moving support must be included in $D$.

Let $K>0$ be torsion stiffness per area in the $x$ coordinate. A spring acting on the angle between the two rods with stiffness $\kappa$ gives $K=4\kappa/A$. A quadratic candidate for the action per transverse area is
$$
 L=\int {c^2\over32\pi G}(\dot h^2-c^2 h_z^2)\,dz
    +{J\over2}\dot x^2-{K\over2}(x-\lambda h(0))^2 .
$$
The weak retarded carrier, its normalization, a common coupling for light and timelike matter, and the spring law are inputs. Empty calibration measures the clock rate and $T$. Inertia, stiffness, preload and geometry can be measured by mechanical means. The latch holds $s=s_0$ at rest before release. Its constraint torque cancels the prestress in the shear variation. Removing the ideal latch at zero velocity does no impulsive work. Take $x=s_0,\ \dot x=h=0$ at release.

Variation in $x$ gives $J\ddot x=-Ks$. Variation in $h$ gives sheet stress $\Pi=K\lambda s$ and a jump of $h_z$ equal to $-16\pi G\Pi/c^4$. Matching quiet outgoing characteristics gives $\dot h(0)=B\Pi$, $B=8\pi G/c^3$. With $v=\dot x$, $\omega_0^2=K/J$ and $\gamma=BK\lambda^2$, the local laws become
$$
 \dot x=v,\qquad \dot v=-\omega_0^2s,\qquad
 \dot s=v-\gamma s,\qquad h(0)=-{\gamma v\over\lambda\omega_0^2}.
$$
The mechanical energy $E_m=(Jv^2+Ks^2)/2$ obeys $\dot E_m=-B\Pi^2$. Each outgoing wave carries $\dot h^2/(2B)$ per area per time. For incoming strain rates $a,b$ from left and right and $w=B\Pi$, the right and left outputs are $a+w,b+w$. Net outward power is $w(a+b+w)/B=\Pi\dot h(0)$. Net normal force on the material is $-w(a-b)/(Bc)$. The same force follows by varying the sheet position with the average spatial derivative on the two faces. This is the recoil about an initially resting sheet at leading nonzero order. Its translational kinetic energy is higher order. With quiet input the two fluxes have equal energy and opposite momenta. [Exact contact and asymmetric-input test](material.py)

## One clock, two returns

Let $t$ now denote receiver time measured from the arrival of the first disturbance. Write $d=\cos(2\theta)$ for the arm orientation relative to the source. In the weak transverse chart the signed differential fractional delay of the equal arms is $d\int_{t-2T}^t h(0,u)\,du/(2T)$ after removing the common propagation time. Integrating $\dot h=B\ddot D$ yields
$$
 {\Delta\phi(t)\over2\omega_{\rm laser}T}=
 {dB\over2T}\left[D(t)-D(t-2T)-2T\dot D_{\rm quiet}\right].
$$
The signed phase compares returning beams at the same event. A chart tracking the moving mirrors gives the same complete light-path phase. For $0\le t\le2T$, the earlier endpoint is quiet. For an underdamped release put $\nu=\gamma/2$, $\Omega^2=\omega_0^2-\nu^2$. Then
$$
 X(t)={x(t)\over s_0}=e^{-\nu t}
       [\cos(\Omega t)+(\nu/\Omega)\sin(\Omega t)],\qquad
 Y(t)={1-X(t)\over2},\qquad
 {\Delta\phi\over2\omega_{\rm laser}T}=d C Y,\quad C={BJ\lambda s_0\over T}.
$$
$Y=0$ before launch. The encoder reads the proper extension $s$. In general, relating it to $x$ requires $h$ or equivalently the integrated prior source stress. At the two turning points $v=h=0$, so the proper encoder supplies both endpoints directly. Choose $T=\pi/\Omega$ from the independently characterized oscillation. With $a=e^{-\nu T}$, the two normalized prompt records are $e=(1+a)/2$ and $l=(1-a^2)/2=2e(1-e)$. A matched downstream port returns a fraction of the outgoing wave after $T$. Its two records become $r e$ and $rl+(1-r^2)e$. No signal returns upstream in this apparatus. The empty condition and conservation alone leave the parameter $r$ open. [Port realization and energy storage](../derivation.md#one-physical-return)

The ideal elastic oscillator loses energy only to this weak outgoing field. For scale, take $J=1$ kg, $T=10$ µs, $s_0=0.01$ rad and $\omega_0T\simeq\pi$. Then $\gamma T\simeq1.5\times10^{-29}$ and $C\simeq3.1\times10^{-32}$. Choose a 1064 nm empty laser wavelength and nominal $G=6.67430\times10^{-11}$ in SI units. In the aligned weak-loss limit the first direct return is $1.10\times10^{-21}$ rad, or $1.75\times10^{-22}$ optical cycles. The stored path gives $-6.61\times10^{-22}$ rad early and $+7.05\times10^{-22}$ rad late. These are illustrative absolute phase predictions for this sheet and ideal interferometer. The direct late phase from this tiny radiative damping starts at order $G^2$. Predicting it to that absolute order for real bodies requires other nonlinear contributions and ordinary mechanical losses. The delayed path already changes the late phase at order $G$. The refinement bound below covers time subdivision of the uniform sheet. The transverse homogenization error needs a separate bound. A finite transverse array with elastic losses, escaping material, a returning force on the source, or a spatially nonuniform $h$ requires its own radiation and boundary solution.

## Finite accuracy

Use $\tau=\omega_0t$, $g=\gamma/\omega_0$, and normalize extension and speed as $q=s/s_0,u=v/(s_0\omega_0)$. Their generator is $M=[[-g,1],[-1,0]]$. For a time interval $\delta$ solve the local midpoint equations. Rational inputs give the following rational step.
$$
 \bar q={q+\delta u/2\over1+\delta g/2+\delta^2/4},\quad
 q'=2\bar q-q,\quad u'=u-\delta\bar q .
$$
The lost fraction of the initial elastic energy is exactly $2g\delta\bar q^2$. Advance the optical height $H=\lambda h/(g s_0)$ by $\delta\bar q$ and the phase area by $\delta(H+H')/4$. The midpoint order in both updates gives the exact identity $Y=(1-q+gu)/2$ at each step from rest. The one-arm port is a delay line of exactly $N$ intervals. Its scattering preserves incident plus stored energy. Subdivision preserves the physical travel time. The early and late phases from the propagated light agree with the source endpoints on each grid. [Rational implementation](material.py) · [Reproduction and numerical records](study.py)

For a priori error, $M+M^*\le0$, so the exact evolution, the midpoint evolution and $(1-\delta M/2)^{-1}$ are contractions in Euclidean norm. Insert the exact solution over a step into the midpoint equation. The trapezoid remainder for its derivative has norm at most $\delta^3\|M\|^3/12$, using the initial norm one and contractivity. The resolvent preserves that bound and step errors add. Since $\|M\|\le1+g$ and the endpoint functional has norm at most $(1+g)/2$, after $N$ intervals with $W=\omega_0T$ the first direct error is at most $E=(1+g)^4W^3/(24N^2)$. The later bound is $2E$. For the port multiply $E$ by $|r|$ and $2|r|+1-r^2$ respectively. Twice each bound encloses the difference between the $N$-interval output and any finer equal grid with the same physical time. All endpoints in the published tables were rounded outward. At $W=22/7,\gamma T=1/50,N=128$, every finer late reading is within 0.000324 of the direct result or 0.00029800 of the stored result. [Numerical enclosures](results/clock.json)

For the underdamped half-cycle family let the amplitude ratio range throughout $[0,1]$, including its limiting values. Store the nearest centre of 32 equal bins. The absolute error in $a$ is at most 1/64. Each of the two prompt functions and the stored functions at $r=-3/5$ has slope magnitude at most one on this interval. Multiplying by any arm projection with $|d|\le1$ preserves the bound. For a lower bound take the nine ratios $1/1024+4j/63$, $j=0,\ldots,8$, then add $3k/50$ to the last of those for $k=1,\ldots,8$. The 17 prompt pairs are separated in maximum norm by at least $2/63>1/32$. Both coordinates are monotone in opposite directions, so checking neighbours suffices. Sixteen records cannot represent all pairs with tolerance 1/64. The five-bit result assumes shared scale, empty time, angle and the allowed port. Its full range is a mathematical oscillator family. A physical weak gravitational source can occupy a much narrower range near unit amplitude ratio. If the mechanical constants already determine $a$, the receiver can calculate it. This is a finite description for a stated observable. A fundamental size of space would require an independent prediction or measurement.
