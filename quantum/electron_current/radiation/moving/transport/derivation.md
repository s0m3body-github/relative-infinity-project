# From individual motion to the motion of the pair

[Result and reproduction](README.md) · [First forecast](../transport-protocol.md) · [Stability forecast](stability-protocol.md) · [Two-frame forecast](transfer.md)

## State and intervention

Use continuous time in the lattice frame, $c=\hbar=1$ and one spatial dimension. Masses are positive. Restrict parameters to compact sets with positive binding separated from threshold and with bounded momenta as $h\to0$. Set $K(p)=L(hp)/h$, using the [three registered symbols](../transport-protocol.md). The origin of the pitch unit is the initial total bare mass. Never rescale the pitch when perturbing a mass.

With spectator momentum $k$, define $a^2=m_1^2+K(P-k)^2$, $b^2=m_2^2+K(k)^2$, $D=a+b$, $f^2=D/(2ab)$ and $W=D^2-E^2$. Both constituent energies are positive. The reference bubble has the two time orderings

$$
\Pi_h(E^2,P)=\int\frac{dk}{2\pi}\frac{f^2}{W}
=\int\frac{dk}{2\pi}\frac{1}{4ab}
\left(\frac{1}{D-E}+\frac{1}{D+E}\right).
$$

All finite-pitch integrals cover one zone. This measure equals the zone average divided by $h$. In the reduced problem $D^2-\lambda|f\rangle\langle f|$ the eigenvalue is $E^2$ and $\chi\propto f/W$. Set $1/\lambda=\Pi_h(M^2,0)$ for $M=m_1+m_2-B$. The function increases strictly with $E^2$ below threshold. Keeping only the forward ordering, with its own rest calibration, gives 1.39975257 for the example in the [opening table](README.md#why-fit-the-energy-and-then-perturb-it).

The earlier [constant-form-factor contact](../bound.md) used $D$ as the kinetic operator. Its inverse problem is exact. A prescribed subthreshold $E_*(P)$ forces $w=(D-E_*)^{-1}$, the strength $1/\langle w\rangle$ and the state $w/\sqrt{\langle w^2\rangle}$ in the zone average. Holding the fitted function fixed during a mass change leaves no freedom in the derivatives. This excludes additional momentum harmonics of that one multiplier as a repair. Mass-dependent vertices and different propagators lie outside the argument.

Write $N_h=\partial_{E^2}\Pi_h$. At fixed bare coupling,

$$
\partial_{m_i}E=\frac{1}{EN_h}\int\frac{dk}{2\pi}
\left(\frac{D f^2m_i}{\omega_i W^2}+\frac{m_i}{4\omega_i^3W}\right),
\qquad \partial_\lambda E=-\frac{1}{2E\lambda^2N_h}.
$$

Freezing $f$ removes the second mass term at rest and in motion. For any internal input $x$ with nonzero rest response set $C_x=\partial_x E/\partial_x M$. Exactly,

$$
U_x=\frac{EC_x}{M}-1=\frac{\partial_x R}{\partial_x M^2},
\qquad R=E^2-M^2-P^2.
$$

Replacing $P^2$ by $K(P)^2$ preserves the derivative identity but changes the dispersion comparison. The point reference at matched speed uses the lower branch of $\partial_p\sqrt{M^2+K(p)^2}=\partial_P E$. All probes are at fixed momentum before making that comparison.

## The high-momentum contribution

Let $S=M^2$ and use the continuum pole integral $\Pi(S)$ in the [forecast](../transport-protocol.md). Covariance of the reference makes the continuum moving-minus-rest bubble vanish at $E^2=S+P^2$. Subtract that **whole-line** zero from the finite-zone difference. The missing tails matter.

Use centered momenta $P/2\pm k$ and average over the two signs of $k$. A periodic shift is allowed since the squared symbols are periodic. Put $t=h|k|$, $v=L'(t)$ and $l=L(\pi)$. At fixed $t>0$ the moving-minus-rest integrand, before the integration measure, starts with $h^5 P^2 G_L(t)$. Expanding the factors $D$, $ab$ and $W$ gives

$$
G_L=\frac{1+v^2}{16L^5}-\frac{3L''}{32L^4},
\qquad G_t=\frac{1}{8t^5}.
$$

For example, dropping masses only in this coefficient and writing $H=hP$, the dimensionless sum is $2L+H^2 L''/4$ and the product is $L^2+H^2(LL''-v^2)/4$ through this order. The mass-only terms cancel when subtracting the rest integrand. The coefficient from $\partial_{E^2}\Pi_h$ at rest is $1/(16L^5)$.

For $L_6=t-5t^7/7168+O(t^9)$ the differences of both coefficients from their continuum counterparts are integrable at zero. Thus

$$
A=\frac1\pi\left[\int_0^\pi(G_L-G_t)\,dt-\int_\pi^\infty G_t\,dt\right].
$$

Write $16G_L=(1-v)(1+5v)/L^5+(L^{-4})'-(3/2)(v/L^4)'$. The lower endpoints cancel in the difference and $v(\pi)=0$. Integrating the residue coefficient in the same way yields

$$
A=\frac{l^{-4}+\int_0^\pi(1-v)(1+5v)L^{-5}\,dt}{16\pi},
\qquad
T=\frac{\int_0^\pi(1-v)L^{-5}\,dt-l^{-4}/4}{16\pi}.
$$

**A restriction on spatial improvement alone.** For a smooth odd symbol with periodic squared dispersion, $L=t+O(t^7)$, $L>0$ on $(0,\pi]$, $0\le v\le1$ and $v(\pi)=0$, the displayed formula forces $A>0$. Higher accuracy at the origin alone cannot remove the fourth-order error for this unfiltered bubble. The conclusion depends on the slope restriction and the choice of interaction.

### Control of the expansion

Here is the estimate behind the matching argument. On a bounded momentum interval the positive gap permits uniform Taylor expansion. The difference between the sixth-order and continuum integrands there is $O(h^6)$. On the remaining interval write $z=1/|k|$ and factor $|k|^{-3}$ out of the integrand. Each dimensionless energy uses $L(t(1\pm Pz/2))/t$ with its removable value at zero. For small enough $z$ these factors stay away from zero uniformly up to $t=\pi$. After averaging, the moving-minus-rest difference starts at $z^2$ and is even in $z$.

After subtracting the displayed $z^2$ coefficient, the **difference of remainders** between the spatial and continuum expressions is bounded by a constant times $|k|^{-7}\min\{(h|k|)^6,1\}$. This follows by Taylor expansion through $z^3$ with bounded fourth derivative. At small $t$ the symbols and their required $z$ derivatives differ by $O(t^6)$, which supplies the small factor also in the remainder. The bound integrates to $O(h^6\log(1/h))$. The continuum remainder beyond the zone contributes $O(h^6)$. The same expansion works with one mass or $S$ derivative within the stated gap. It gives

$$
\Pi_h(S+P^2,P)-\Pi_h(S,0)=A P^2 h^4+O(h^6\log(1/h)),\quad
N_h(S,0)=N+T h^4+O(h^6\log(1/h)).
$$

Here $N=\Pi'(S)$. For the fourth-order symbol $L=t-a_4t^5+O(t^7)$, $G_L-G_t=15a_4/(8t)+O(t)$ and $a_4=3/640$. The logarithmic coefficient becomes $9/(1024\pi)$. The subtracted remainder after dividing by $h^4$ has an integrable $|k|^{-3}$ bound at large $k$ and a pointwise limit. This gives a constant term after removing the logarithm and permits the slope test. These are asymptotic arguments. The numerical work supplies no interval enclosure for the remainder at a specified pitch.

### Motion and three rates

Solve first for the small shell shift. The energy coefficient is $-A/N$. To differentiate with respect to a mass at fixed coupling use $\partial_{m_i}S=-\Pi_i/N$ in the continuum, with the subscript denoting a partial derivative at fixed $S$. The binding perturbation varies only $S$. The resulting limits for the original unequal pair are

| Reading divided by $P^2h^4$ | Prediction for $L_6$ | Computed at $P=1,h=1/256$ |
|---|---:|---:|
| $R$ | −0.00004964808 | −0.00004965499 |
| $U_{m_1}$ | 0.00007953146 | 0.00007954913 |
| $U_{m_2}$ | 0.00002100115 | 0.00002099951 |
| $U_\lambda$ | 0.001903098 | 0.001903170 |

The analytic coefficients for the last three rows are $A(N'-NN_i/\Pi_i)/N^2$ for either mass and $AN'/N^2$ for the coupling. Adding $Ah^4\kappa^2$ to the inverse coupling cancels the leading shift along the whole nearby family, so also its derivatives. Here $\kappa(P)=2\sin(hP/2)/h$. This explains why a successful derivative test is stronger than fitting one moving spectrum.

## Current from the charged propagators

Take unit charge on the first constituent. With continuous time, gauge the hopping differences by link phases before integrating out the relative energy. The divergence of a spatial link current uses $\kappa(q)$ with the reference point at the link midpoint. The charged line contributes $c^2-a^2$ to its contracted vertex for $c=\omega_1(P'-k)$. Use $q=P'-P$, $\omega=E'-E$. An inverse coupling $J(E^2,P)$ contributes the subtraction $J(E'^2,P')-J(E^2,P)$ to the total contraction. A spatial term therefore also carries current. The filtered neutral leg has no charge.

One way to perform the energy integration is to Fourier transform each Euclidean propagator in time. The two independent relative times $x,y$ give a factor proportional to

$$
\frac{\exp[-a|x|-c|y|-b|x+y|+Ex+E'y]}{8acb}.
$$

The temporal insertion after integration by parts is $a\,\mathrm{sgn}(x)+c\,\mathrm{sgn}(y)$. Splitting into the two equal-sign regions and four opposite-sign regions avoids subtracting nearly equal poles. For each $\sigma=\pm1$ set

$$
u_\sigma=(a+b-\sigma E)^{-1},\quad
v_\sigma=(c+b-\sigma E')^{-1},\quad
X_\sigma=u_\sigma v_\sigma,\quad
Y_\sigma=\frac{u_\sigma+v_{-\sigma}}{a+c+\sigma\omega}.
$$

Sum $X_\sigma+Y_\sigma$ for the spatial kernel and $\sigma[(a+c)X_\sigma+(a-c)Y_\sigma]$ for the temporal one. Integrate both with weight $g(hk)^2/(8acb)$ and the zone measure, multiplying the spatial kernel by $c^2-a^2$ for its divergence. For $g=1$ this is the unfiltered case. The resulting contraction is the difference of the bubbles. This also follows by canceling one charged propagator at a time. The code [computes both insertions](model.py) before comparing them. On the external poles the added inverse-coupling terms give $\omega J^0-\kappa(q)J^1=0$.

For an inverse coupling $J=\lambda^{-1}+h^4[(A-T)\kappa^2+TE^2]$, subtract $h^4T(E+E')$ from the temporal insertion and add $h^4(A-T)\Delta\kappa^2$ to the spatial divergence. Use the external normalization $\sqrt{(N_i-h^4T)(N_f-h^4T)}$ and divide the temporal current by $E+E'$. The symbol $N_i$ here denotes the incoming pole derivative. For a purely spatial interaction the temporal subtraction vanishes.

In the Breit frame the unnormalized temporal kernel divided by $2E$ reduces to $(a+c+2b)/[2b(a+c)WW']$. Its leading high-momentum term is the same $1/(16L^5)$ as the residue. Therefore after spatial pole matching the normalized charge error is $h^4T(1-F)/N+o(h^4)$. A temporal correction cancels it. This calculation alone says nothing about other roots of the inverse response.

## Stability of the spatial replacement

At rest the temporal model has $H(s)=\Pi_h(s,0)-\Pi_h(M^2,0)-h^4T(s-M^2)$ for $s=E^2$. The [second study](records/stability.json) found $H(0)<0$ at all five pitches. As $s\to-\infty$, $H$ diverges positively. Since $H''>0$ below threshold, the negative zero has $H'<0$. This instability concerns the extrapolation of the low-energy expression to an exact law.

Two diagnostics have distinct meanings. For a propagator proportional to $1/H$, the opposite slopes give opposite residues, the ghost-like feature. Negative $s$ at rest gives an exponentially growing solution. The subtraction is linear in $E^2$ in a nonpolynomial inverse bubble. A general higher-time-derivative instability does not follow just from that power. A perturbative expansion around the massive pole need never use the extra root. The [fresh check](stress/transverse/runs.md) also explains why there is no independent transverse pressure diagnostic in this dimension.

Replace that term with the neutral filter $g(t)=1-\alpha\sin^6(t/2)$ and a spatially hopping coupling $\lambda_P=\lambda-\lambda^2 h^4 A_g\kappa(P)^2$. Retain the same rest calibration procedure with the filtered weight. The [stability forecast](stability-protocol.md) defines the two convergent integrals. In the added integrals one must keep the spectator momentum fixed. Expanding $L(t-hP)$ with the other momentum at $t$ gives $(1+7v^2-3LL'')/(16L^5)$ in place of the centered $G_L$. Using the centered coefficient without translating the filter would give a different answer. The integrals give

$$
\alpha=0.14744485991091,\qquad A_g=0.00039730314852143.
$$

The smaller root makes $T_g=0$. The filter is a polynomial in the cosine, so it has range three sites. The coupling has range one site. Varying $\lambda$ differentiates both powers in $\lambda_P$. Charge transport includes the difference of the exact reciprocals $1/\lambda_{P'}-1/\lambda_P$.

**Positivity for every translation momentum.** At zero squared energy the bubble is

$$
\Pi_g(0,P)=\frac12\int_0^\infty du\int\frac{dk}{2\pi}
\frac{e^{-ua}}{a}\,\frac{g(hk)^2e^{-ub}}{b}.
$$

For each $u$ this is a circular convolution. Both functions are nonnegative, even and decrease with distance from zero on the half zone. In particular $0<\alpha<1$ and $L_6'\ge0$. Write the functions as integrals of indicators of their superlevel sets. Each set is a centered arc. Two such arcs overlap most when their centers coincide. Integrating gives $\Pi_g(0,P)\le\Pi_g(0,0)<\Pi_g(M^2,0)=1/\lambda$. The last strict inequality uses $M>0$ and the gap. Cauchy–Schwarz gives

$$
|\langle gf,\chi\rangle|^2\le\Pi_g(0,P)\langle\chi,D^2\chi\rangle.
$$

Since $\lambda_P\le\lambda$, the operator $D^2-\lambda_P|gf\rangle\langle gf|$ is strictly positive. A repulsive $\lambda_P$ can only increase the quadratic form. The conclusion is conditional on the coefficient signs above and the stated scalar sector. It excludes the negative mode even between the numerical sample points. It does not imply a causal many-body completion.

## Dependency inventory

The [two-channel extension](stress/clock/README.md) uses the [versioned clock and neutral-sector assumptions](../../../../../simulator/lab/specs/assumptions.v2.json). It adds conversion, a switched receiver, a prescribed environment, a local branch approximation and a direct neutral density calculation. The clock contrast, differential response and composition controls are [separate contracts](stress/clock/runs.md). No earlier assumption has been removed.

This extends the [baseline inventory](../../../../../synthesis/consolidation/world/relational/inventory.json) for the present comparison. The original measured cases retain their inputs.

| Item | Supplied assumption or result |
|---|---|
| Dynamics | Two scalar bands, continuous time, periodic space, translation symmetry, a separable bubble and a stable subthreshold rest state. The continuum field theory supplies covariance. |
| Preparation | Charged and neutral masses, binding energy at rest, momentum or transfer, pitch and choice of law. One rest calibration per regulator and quadrature. |
| Corrections | Spatial averaging and pair hopping are new interaction assumptions with coefficients from the regulator. The temporal alternative fails as an exact dynamics. |
| Instrument | A classical external gauge probe, link coupling, normalized elastic states and infinitesimal parameter changes. No detector, radiative decay or physical clock transition is simulated. |
| Possible simplification | The scalar comparison needs no fitted moving dispersion or separate moving clock factors. No physical input has been retired from the universal simulator. |

The scalar construction follows [Batiz and Gross](https://arxiv.org/pdf/nucl-th/9803053). Related work on [restoring Galilean invariance on a lattice](https://arxiv.org/abs/1902.01295) also treats motion-dependent artifacts of lattice interactions in a different setting. [Lüscher and Weisz](https://www-library.desy.de/preparch/desy/postpr/1984/desy84-018.pdf) discuss the more general concern about positivity of improved lattice actions. The negative root and positivity argument here use the displayed scalar equations. The proposed coefficients and tests are offered for review without a priority claim.
