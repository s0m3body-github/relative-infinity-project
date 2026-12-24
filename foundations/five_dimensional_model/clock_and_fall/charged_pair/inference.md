# From the field to the records and back

[Study](README.md) · [Local work law](field.md) · [Pair solver](experiment.py) · [Interval certificate](bounds.py) · [Combined alternatives](followup.py) · [Angular experiment](polygon.py)

## When three readings suffice

Put equal balanced sources of mass length $m$ at $(\pm a,0,0)$ and neutral static instruments A at the origin and B at $(0,ba,0)$. Write $s=a/c$, $u=2m/a$, $z=y/a$, $g(z)=1/\sqrt{1+z^2}$ and $h=g(b)$. In the unit-impedance solution $H=1+u g$ on the axis. Reflection symmetry keeps the axial light ray straight in these coordinates. Assume a prompt passive reflection, identical ideal clocks and no recoil. A emits at unit proper frequency. B counts its arrivals against a local unit oscillator. A times the echo. A neutral B also measures the outward support acceleration $A_B$ in its local rest frame. The axes of neighbouring free probes initially agree with the static orthonormal frame.

$$
 R=\frac{H_B}{H_A}=\frac{1+uh}{1+u},\quad
 T=\frac{2sJ}{1+u},\quad J=\int_0^b H^2 dz=b+2u\,\mathrm{asinh}(b)+u^2\arctan b,
 \qquad \alpha_B=\frac{A_B}{c}=\frac{u b h^3}{s(1+uh)^2}.
$$

The echo follows from $c\,dt=H^2|dy|$ and A's proper time. Support follows from $c^2\nabla\ln N/H$. At A the gradient vanishes and the transverse compression, defined by $d^2\delta y_\mathrm{proper}/d\tau^2=-C_y\delta y_\mathrm{proper}$ for initially comoving free probes, is $C_y=u/[s^2(1+u)^3]$.

With only $R,T$, every $0<h<R<1$ gives $u=(1-R)/(R-h)$ and $s=T(1+u)/(2J)$. For the chosen pair $h=1/4$, $u=1/4$, $s=1$ s. Alternatively $h=1/2$, $u=3/7$, $s=1.8667293622$ s. The two support readings are respectively 0.01340132646 and 0.03371092932 per second.

**Uniqueness in this family.** Let $f=1-g$, $I=J/[b(1+u)^2]$. Substitution gives

$$
 I=\int_0^1\left[1-(1-R)\frac{f(bt)}{f(b)}\right]^2dt,\qquad
 P=\alpha_B T=\frac{2(1-R)}{R^2} h(1+h) I .
$$

Since $z f'(z)/f(z)=g(z)+g(z)^2$ decreases strictly, differentiating the logarithm of $f(bt)/f(b)$ shows this ratio increases in $b$ for $0<t<1$. Thus $I$ increases with $h$ at fixed $R$. So does $P$. The allowed interval is from zero to the open endpoint obtained with $h=R$ and $I=\arctan(b_*)/b_*$, $b_*=\sqrt{R^{-2}-1}$. A reading strictly between those limits fixes $h$, then $u,b,s$ and hence $m$. Flat or coincident configurations with $R=1$ are outside the claim.

At fixed $h$, $P$ decreases with $R$ since the unsquared integrand divided by $R$ is $v+(1-v)/R$, $v=f(bt)/f(b)$. Consequently two endpoint comparisons suffice for the rectangular design tolerances in the [protocol](protocol.md). The certificate encloses $b$ by integer square roots and uses

$$\mathrm{asinh}(b)=2\,\mathrm{atanh}\sqrt{(1-h)/(1+h)},\qquad \arctan b=2\arcsin\sqrt{(1-h)/2}.$$

Each series uses 64 positive terms and a geometric tail with ratio bounded by the squared argument. The rational checks give $0.24999<h<0.25001$, $0.249993750\le u\le0.250006251$, $3.872818105\le b\le3.873148600$ and $0.999950343\le s\le1.000049659$ s using monotonicity of $J$ in both positive inputs. These bounds cover input widths. They have no sampling-probability interpretation.

## How the inference fails under a change of assumptions

The alternative profile uses $G=(1-p)g(z)+p g(z/d)$ and $H=(1+k u G)^{1/k}$, including the exponential limit. The second pair has half-spacing $da$ and share $p$ of the central **potential** $U$. Its mass share is $pd/(1-p+pd)$. The total mass and geometry can change in this scan. The late angular test fixes total mass. Ideal neutral records assume universal metric clocks even when electric coupling differs. An actual atomic instrument would need its extra response calibrated.

Set $w=u/(1+ku)=(1-R^k)/[k(1-G(b))]$, using $-\ln R$ for the numerator divided by $k$ at zero. Let $I$ be the average squared $H/H_A$ on the ray. Then

$$
 s=\frac{T}{2bH_A I},\quad
 P=\frac{2I w [-bG'(b)]}{R^{1+k}},\quad
 C_y=\frac{w(1-p+p/d^2)}{s^2 H_A^2}.
$$

A bracket search followed by 48 bisections finds one match. No claim of exhaustive roots is made for a mixture. The separate scans compare 64 and 256 Simpson panels, and check the echo again at 2,048 panels. Brain recomputes the signed ratio and acceleration from the fitted parameters. The maximum absolute discrepancies are below $3\times10^{-16}$ and $3\times10^{-17}$ s⁻¹ respectively. The maximum echo change is $5.16\times10^{-12}$ s.

| Distributed experiment | Result for held-out $C_y$ relative to 0.128 s⁻² |
|---|---|
| D1, $d=1,1.05,\ldots,5$, $p=0,0.025,\ldots,1$, $k=1$ | 201 equivalent controls and 3,120 nontrivial mixtures. All mixtures raise compression by at least 0.00001762 s⁻². Largest refinement change 9.06 × 10⁻⁹ s⁻². |
| D2, one pair, $k=0,1/512,\ldots,2$ | One control and 1,024 alternatives. Compression ranges from 0.12301107 to 0.13412936 s⁻². Nearest alternative misses by 0.00001081 s⁻². Largest refinement change 7.03 × 10⁻¹¹ s⁻². |
| D1 follow-up, $k=0,1/8,\ldots,7/8$, $p=0.1,0.2,\ldots,0.9$ | Refit $d$ between 1 and 2 at 128 panels. All 72 agree within 4.4 × 10⁻¹² s⁻² after solving the first three records again at 1,024 panels. |

For example $k=0$, $p=1/2$, $d=1.296501759$, $u=0.222131058$, $s=0.942069462$ s and $b=4.114305842$ mimic all four. This fit was sought after seeing the separate scans. The numerical changes are refinement diagnostics. The [solar test](README.md) independently excludes the unscreened universal electric interpretation of this example.

## What a local three-axis instrument distinguishes

For a static metric with spatial metric $\gamma=H^2\mathbf1$, two initially comoving free probes measure the compressive tensor $C_{\hat i\hat j}=c^2(D_{\hat i}D_{\hat j}N)/N$, with $D$ the spatial covariant derivative evaluated in the local orthonormal frame. This follows by using $\Gamma^i_{tt}=c^2N\gamma^{ij}\partial_j N$ in geodesic deviation. With $x=\ln H$ its trace is

$$
 \mathrm{tr}\,C=c^2\frac{\Delta_\gamma N}{N}
 =-\frac{c^2}{H^2}\Delta x,\qquad
 \Delta x=-k|\nabla x|^2
$$

in a patch where $\Delta U=0$. The second identity follows by differentiating $U=(e^{kx}-1)/k$. Since the squared support in light units is $c^2|\nabla x|^2/H^2$, the quotient equals $k$. The receiver B has nonzero support. For the target the sum is $15/289^2$ s⁻², while the exponential example gives zero. At A both numerator and denominator vanish. A general source term, rotation or other metric can invalidate this diagnostic. Source-free here excludes material sources but permits a nonzero electric field.

D2 directly differentiated $N,H$ along three axes using four receiver locations, 11 mass splits between perpendicular pairs and 65 values of $k$ from 0 to 2. At steps 0.004, 0.002 and 0.001 in units of $a$, the largest absolute errors in the recovered parameter across the 2,860 configurations were 0.00029533, 0.00007385 and 0.00001848 or less. This is a geometric test. It is not a measurement of a charged astronomical system.

## Even the full axial tidal tensor misses angular structure

Arrange $n\ge 4$ equal balanced sources at radius $a$ in the $XZ$ plane with total mass length $a/4$, $s=1$ s and $k=1$. Compare with $2n$ at the same total length and radius. Every axial point has the same distances to all sources. The gradient and Hessian there depend on angular moments only through degree two. Uniform polygons have zero first moments and second moment $\mathrm{diag}(1/2,1/2)$ in that plane. Therefore $H$ and its first two derivatives agree on the axis. All axial records above, including the transverse tidal eigenvalues, agree exactly. Higher spatial derivatives need not.

Aim two symmetry rays from A in the plane, one toward a vertex and one at angle $\pi/n$. Place static receivers so A sees the **same echo time** on both. The directions are related by a rotation for the doubled polygon, so that its contrast is identically zero. For the smaller polygon the second ray goes through a gap. These are reflection planes with a second reflection in the source plane, so the radial rays stay straight. The protocol assumes known alignment, immediate reflections and negligible test masses.

Write $q$ for radial coordinate divided by $a$ in this section, $w=1/5$, $F=H/H_A=1+w(G-1)$ and $G$ for the angular mean of $(1-2q\cos\theta+q^2)^{-1/2}$ over the sources. Subscripts $+,-$ denote the vertex and gap rays. Let $v,q$ be the two receiver radii. They obey

$$ Q=\frac{T}{2sH_A}=\int_0^v F_+^2 dr=\int_0^q F_-^2 dr,\qquad \Delta R=F_+(v)-F_-(q).$$

A positive series controls the equal-time comparison. Expand the two factors $(1-qe^{\pm i\theta})^{-1/2}$ using $a_j=\binom{2j}{j}/4^j$. The polygon average keeps indices differing by multiples of $n$. Rotation by $\pi/n$ reverses the odd multiples. Thus $D(q)=G_+(q)-G_-(q)$ has positive terms of degree at least $n$ and

$$4a_n q^n\le D(q)\le \frac{4a_n q^n}{(1-q^2)(1-q^{2n})}.$$

For $Q\le1/2$, define $B=2a_n Q^n/[(1-Q^2)(1-Q^n)]$. This bounds the nonconstant angular harmonics in either direction and is at most $Q^2/4$ for $n\ge4$. The angular mean starts with $1+Q^2/4$ and is bounded above by $1+Q^2/[4(1-Q^2)]$ because $a_j$ decreases. The same inequalities hold at each smaller radius. Therefore both $F$ are at least one, $v<q\le Q$, and $F_\pm(r)\le 1+E(r/Q)^2$ with $E=w[B+Q^2/(4(1-Q^2))]$. Integration gives $q\ge Q/(1+2E/3+E^2/5)$.

Finally $D(r)\le D(q)(r/q)^n$ and $0\le G_+'(r)\le (1-Q)^{-2}$ by the positive vertex series and the distance bound. Subtract the time integrals to get $q-v\le2w(1+E)QD(q)/(n+1)$. Moving the vertex receiver inward thus costs at most a fraction $2w(1+E)Q/[(n+1)(1-Q)^2]$ of $wD(q)$. The code subtracts this loss from the lower estimate. This step avoids treating an unobserved coordinate radius as a measured radar distance.

D1 summed the individual fields with 64 decimal digits and inverted the time integral at 24 and 96 panels. Every one of its 16 fine results lies inside D2’s rational bounds. The greatest relative change was $2.92\times10^{-5}$ or less. At one second the four-source contrast is 0.00587195 with bounds [0.0049229, 0.0066711]. For 32 sources the contrast is $1.33\times10^{-14}$. On D2's 7,625 design points, a hypothetical $10^{-18}$ absolute threshold is exceeded at 3,251, out of reach at 4,344, and undecided by these bounds at 30. This counts designs, with no probability attached. For 32 versus 64, through 0.73 s on this grid the contrast falls below that threshold. From 0.75 s to 1.25 s it exceeds it.
