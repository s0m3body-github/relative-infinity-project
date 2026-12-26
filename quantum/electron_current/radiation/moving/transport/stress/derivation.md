# Stress, a signed zero and the response of an interval

[Findings](README.md) · [Data and reproduction](records/README.md) · [Contributed analysis](reference/RI_stress_note.pdf) · [Original charge and transport model](../derivation.md)

## Which quantities are fixed by the model?

Take a charged scalar and a neutral scalar in one spatial dimension. Use continuous time, metric $\eta=\mathrm{diag}(1,-1)$, $c=\hbar=1$ and relativistically normalized continuum states. Both time orderings enter the same contact bubble. We use the positive, isolated pole of this truncation. No claim about the full interacting vacuum follows from its spectrum.

The scalar bound-state construction and the need to vary the interaction have precedents in [Batiz and Gross on charge](https://arxiv.org/pdf/nucl-th/9803053) and [their gravitational calculation](https://arxiv.org/pdf/nucl-th/9908050). The reduction to one tensor is kinematic, also used in [Ji, Liu and Zahed, Eqs. 78–80](https://arxiv.org/pdf/2010.06665). Scalar improvement terms and their physical interpretation are discussed by [Hudson and Schweitzer](https://arxiv.org/pdf/1712.05316). The numerical mass choices, regulator and interventions here are specific to this experiment. We have no priority claim.

### Fields before the energy integral

One way to specify the vertices is to write a quadratic scalar action for each leg, with time kinetic term $|\partial_t\phi_i|^2$, spatial operator $K_i^2$ and mass operator $V_i$. Introduce a pair field $d$ with the charge of the first leg. In the interaction part of the Lagrangian use

$$
d^\dagger J+J^\dagger d-d^\dagger\Lambda^{-1}d,\qquad
J=\phi_1(g\phi_2).
$$

Eliminating $d$ gives $J^\dagger\Lambda J$. Keep just the constituent bubble in the inverse pair propagator. Gauge the first leg and pair differences with the same unit charge, including the pair hop, before doing the energy integral. The neutral filter carries no electric charge. This gives the [earlier link-current check](../derivation.md#current-from-the-charged-propagators). The present electric control uses its continuum temporal matrix element. We have not simulated a combined electromagnetic and gravitational background.

For $g_{\mu\nu}=e^{2\sigma}\eta_{\mu\nu}$ the two-dimensional scalar kinetic term is independent of $\sigma$. In the continuum choose squared masses $m_i^2 e^{2\sigma}$ and local coupling $\lambda e^{2\sigma}$. Allow also $-\xi\partial_x^2\sigma$ in each static mass operator. This equation fixes the sign and normalization convention for $\xi$. Both metric choices have exactly the same matter action at $\sigma=0$. The metric variation of that action can still differ.

## Stress from a boundary term

Put $S=M^2$, $y=Q^2$, $E^2=S+y/4$, $\bar p=(E,0)$ and $q=(0,Q)$, so $q^2=-y$. At nonzero $Q$, conservation of a symmetric total tensor forces $T^{01}=T^{11}=0$. Thus $T^{\mu\nu}=2\bar p^\mu\bar p^\nu G(Q)$, with the forward value obtained by continuity at a positive gap. We check the cancellation without setting either constituent stress to zero.

For active mass $a$ and spectator $b$, let

$$
\Delta(z)=a^2z+b^2(1-z)-S z(1-z),\quad
L=\int_0^1\frac{dz}{\Delta(z)}=4\pi\Pi,\quad L'=\partial_S L=4\pi N.
$$

The rest condition is $1/\lambda=\Pi$. Define $t=z(2u-1)$, $A=S+b^2-a^2$ and
$D=b^2-Az+E^2z^2-yt^2/4$. The scalar insertion is

$$
I_a=\frac{1}{2L'}\int_{-1}^1dt\int_{|t|}^1\frac{dz}{D^2}.
$$

In the two-dimensional triangle the shifted quadratic loop contributions in the symmetric scalar vertex cancel. With incoming active momentum $(1-z)\bar p-(1+t)q/2$ and outgoing momentum greater by $q$, the mixed entry is odd in $t$. For the spatial entry an exact derivative removes the volume integral,

$$
\frac{(1-z)^2E^2+y(t^2-1)/4-a^2}{D^2}
=\partial_z\left(\frac{1-z}{D}\right).
$$

Consequently the active contribution is $-\int_0^1(1-z)dz/(\Delta L')$. Exchanging the masses replaces the weight $1-z$ by $z$ in the same integral. The two legs give $-L/L'$ at every $Q$. The contact insertion $-\eta^{\mu\nu}L/L'$ contributes $+L/L'$ to the spatial entry. Omitting it violates the conservation test even if the elastic mass was fitted. The two pieces depend on the decomposition.

Tracing the vertex gives $2a^2$. Including the contact and the transverse improvement gives

$$
E^2 G_\xi=\sum_{a,b}(a^2+\xi y/2)I_a-L/L',\qquad
\delta T^{\mu\nu}=\xi(q^\mu q^\nu-\eta^{\mu\nu}q^2)\sum_{a,b} I_a .
$$

Here and below the sum runs over the two ordered assignments of the masses. At zero transfer $\sum a^2 I_a=S+L/L'$ follows by inserting $\Delta$ in the numerator. The charge reading weights the first leg's integrand by $1-z$, which gives unity at zero transfer. Changing $\xi$ preserves this charge, the total gravitational mass and the stress cancellation.

## What does a change of curvature coupling measure?

Contracting the improvement with $q_\mu$ gives zero identically. Its contribution to total four-momentum is a surface term for localized states with vanishing boundary terms or a periodic cell. Once the metric action and renormalization prescription are specified, its metric variation is fixed. Two choices of $\xi$ describe different responses to an external source even when their flat-space actions agree. See [Callan, Coleman and Jackiw](https://doi.org/10.1016/0003-4916(70)90394-5) and [Hudson and Schweitzer](https://arxiv.org/abs/1712.05316).

In the Breit frame $q=(0,Q)$ conservation at $Q\ne0$ sets both $T^{01}$ and $T^{11}$ to zero. A spin-zero decomposition would measure only $G=A+Q^2D/(4E^2)$ in $T^{00}$. With a second spatial axis, $T^{22}$ supplies an independent [pressure form factor](transverse/scalar.md). Improvement can shift that D-term. Even a theory with no adjustable improvement can have a nonzero D-term from its matter and field stresses.

In four spacetime dimensions the relevant question is which gauge-invariant local operators the action admits. Within a power-counting renormalizable basis, $R$ can multiply a dimension-two bilinear such as $H^\dagger H$. Multiple scalars can allow mixed bilinears, and a singlet without a sign symmetry may even allow [linear curvature couplings](https://arxiv.org/abs/1903.11546). For minimally coupled Dirac and Maxwell fields, $R\bar\psi\psi$ and $RF_{\mu\nu}F^{\mu\nu}$ have dimensions five and six. An effective theory can admit them. Counting scalar species alone cannot decide the number of coefficients. Matching a composite requires a specified microscopic theory, including its response to the metric. See the [fermion control](transverse/coulomb.md).

The [pressure interpretation](https://arxiv.org/abs/1805.06596) has experimental context. The [proton analysis of deeply virtual Compton scattering](https://www.nature.com/articles/s41586-018-0060-z) infers pressure with assumptions about the extraction and extrapolation, [challenged by Kumerički](https://www.nature.com/articles/s41586-019-1211-6). It supplies no calibration for $\xi$ here. A tidal estimate based on size squared times a Riemann component also differs from a Ricci-scalar coupling. For example, the Schwarzschild vacuum exterior has $R=0$ and nonzero tides. A terrestrial shift would need an actual background, state, operator and readout.

## Why the number of zeros can change

For $\xi=0$ the two mass terms decrease strictly with $Q>0$ and tend to zero by dominated convergence at fixed gap. The numerator decreases from $S$ to $-L/L'$, proving one zero. For $\xi=1/2$, using $T^{00}+T^{11}$ leaves instead

$$
G_{1/2}=\sum_{a,b}\int\frac{dt\,dz}{2L'D^2}
\left[(1-z)^2+\frac{yt^2}{4E^2}\right]>0.
$$

The two results concern the continuum elastic response with the specified source. A vanishing *linear* coefficient permits higher-order splitting. Neither result assigns a signed mass to the body.

### A closed expression

For $|a-b|<M<a+b$, set $v=a^2+b^2-S$ and $K=4a^2 b^2-v^2$. Completing the square gives

$$
L=\frac{2}{\sqrt K}\operatorname{atan2}(\sqrt K,v),\qquad L'=\frac{2-vL}{K}.
$$

Let $z_c=A/(2E^2)$ and $D_c=K/(4E^2)+b^2 y/(4E^2)$. The divergence in $(z,t)$ of $(z-z_c,t)/D$ equals $2D_c/D^2$. The two sloping edges contribute $2z_c L$, and the vertical edge gives $2(1-z_c)H_a$, where

$$
H_a=\frac{\operatorname{asinh}(Q/(2a))}{(Q/2)\sqrt{a^2+y/4}},\qquad H_a(0)=1/a^2 .
$$

Thus

$$
I_a=\frac{A L+(S+a^2-b^2+y/2)H_a}{(K+b^2y)L'},\qquad
F=(1-z_c)I_{m_1}-\frac{L-H_{m_1}}{2E^2L'} .
$$

The second identity follows by integrating $\partial_z(1/D)$ on the charged triangle. It uses that leg's $z_c$. The [decimal implementation](edges.py) uses the branch $v<0$ and no numerical triangle quadrature. This derivation followed the [panel integration](continuum.py). The [second forecast](challenge.md) records which results were already known.

### A distinct intermediate behaviour

For fixed masses and $Q\to\infty$ the edge formula gives

$$
y L' I_a = \frac{2\ln(Q/a)+A L}{b^2}
+ O\left(\frac{\ln Q}{Q^2}\right).
$$

Every fixed positive $\xi$ therefore gives a positive numerator at sufficiently large $Q$. At $\xi=1/32$, linear interpolation between the two calculated responses at $Q=3$ gives a negative value. Together with the positive forward value this requires **at least two** crossings. The edge formula and quadrature locate them at about 2.96301 and $3.73260\times10^{14}$. There is no inference of two experimentally accessible zeros.

More generally, on $Q>Q_\star$ define $r(Q)=-2E^2G_0/(y\sum I_a)$. It is positive, continuous and tends to zero at both ends of this interval. Hence it attains a positive maximum $\xi_c<1/2$. For $0<\xi<\xi_c$ the intermediate value theorem guarantees at least two zeros. For $\xi>\xi_c$ there are none. At $\xi_c$ the response touches zero at a maximizer. This argument needs no claim about the number or nondegeneracy of maximizers.

As $\xi\downarrow0$, the outer branch escapes to large $Q$. Balancing the displayed leading term with $L$ yields the [logarithmic estimate](challenge.md). In particular $\ln Q$ grows as $L/(\xi\sum b^{-2})+O(1)$. The calculations at $1/64$ and $1/128$ test that asymptotic formula within the mathematical model.

### Weak binding from the same edges

At fixed $Q>0$ and $B=a+b-M\to0^+$, $K\sim8ab(a+b)B$ and $L^{-1}\sim\sqrt K/(2\pi)$. Divide the minimal numerator by $L/L'$. Its limit is $Q_0^2/Q^2-1$ with $Q_0^2=2(a+b)\sum a^2/b$. Its first change is the term proportional to $H_a/L$ in the edge formula. The simple root and the expansion in $\sqrt B$ give the [coefficient forecast](challenge.md). Here $Q_0=\sqrt{6.5}$ and

$$
Q_\star=Q_0+1.79152982\sqrt B+O(B)
$$

in units of the original total bare mass. Take the continuum limit first. Setting the gap to zero in a finite box defines a different calculation.

## From the source to a finite ring

Use the [original symbol and filter](../derivation.md), actual pitch $h=2\pi/(nQ)$ and length $\mathcal L=Rnh$ with even $n,R$. The first trial holds coordinate pitch fixed while applying the source. It leaves $K$ and $g$ fixed in site units. With $l=\lambda e^{2\sigma}$ the interaction is $\Lambda=l-A_g h^4 l\kappa^2l$. The minus sign suppresses the high-momentum hop. Varying both endpoint factors, including the contact itself, is essential.

### Linear calculation

Write $P=Q/2$, $B_P=A_g h^4\kappa(P)^2$, $J_P=(\lambda-\lambda^2B_P)^{-1}$ and $N_h=\partial_{E^2}\Pi_h$. Let $H_{i,h}$ be the active squared-mass insertion. With spectator momentum $k$, use $a,c$ for the active energies at $-P-k,P-k$, $b$ for the spectator energy and

$$
f(a,b)=\frac{1/a+1/b}{2[(a+b)^2-E^2]}.
$$

Integrate $[f(a,b)-f(c,b)]/(c^2-a^2)$ over the full zone with measure $dk/(2\pi)$. Multiply by $g(hk)^2$ for the first active leg or by $g(h(-P-k))g(h(P-k))$ for the second. The [zone calculation](response.py) uses a symmetrized expression regular at $a=c$. The two diagonal poles are degenerate. The linear coefficient of the off-diagonal inverse pair kernel is

$$
U_h=\sum_i (m_i^2+\xi Q^2/2)H_{i,h}-\lambda(1-2\lambda B_P)J_P^2.
$$

The harmonic of the conformal exponential has coefficient $\epsilon$ at $+Q$, while that of the source itself has coefficient $\epsilon/2$. Expanding the pole gives $\delta E^2=\pm\epsilon U_h/N_h$, with the upper sign on the even wave. Therefore the signed energy difference divided by $\epsilon E_h$ has limit $U_h/(E_h^2 N_h)$. In the continuum $H_{i,h}\to N I_i$ and the contact term tends to $\Pi$. The two-state argument requires $Q>0$. The separate uniform control uses the diagonal pole.

### Direct spectral calculation

The [finite-field solver](spectrum.py) evaluates neither the insertions nor $G$. For each Bloch fraction $j/R$ choose spectator and active sectors $j/R$ and $1/2-j/R$. Diagonalize both full $n$ by $n$ spatial operators. In each sector use the product of the charged wave and the filtered neutral wave. In a Fourier basis write each product as the cyclic convolution $v_{\alpha\beta}$ of two unit-normalized eigenvectors, without the length factor. Then

$$
\Pi_\sigma(s)=\frac{1}{\mathcal L}
\sum_{j,\alpha,\beta} v_{\alpha\beta} v_{\alpha\beta}^\dagger
\frac{1/a_\alpha+1/b_\beta}{2[(a_\alpha+b_\beta)^2-s]} .
$$

This retains both time orderings. Harmonic $j$ of the total momentum is reflected to $-1-j$. Project $\Lambda^{-1}-\Pi_\sigma(s)$ onto the two reflection eigenspaces before locating either pole. Below the first free threshold the kernel decreases in quadratic-form order. We test for a bracket, the first zero in each parity, the next eigenvalue's separation from zero and the residual. This identifies the doublet connected to the flat pair. The labels stay fixed even when the energy ordering reverses. Half-period translation interchanges the parities at opposite source signs. The signed splitting is odd in $\epsilon$ for isolated analytic branches.

For each positive magnitude $e$ take $D(e)=[(E_e-E_o)(e)-(E_e-E_o)(-e)]/(2eE_{\rm flat})$ with doublet mean $E_{\rm flat}$ at zero source. The estimate $[4D(e/2)-D(e)]/3$ cancels the leading quadratic error. We compare successive estimates, box lengths, pitches and the independently calculated zone value. Agreement to these tolerances gives a convergence check without a rigorous rounding enclosure. Translation invariance is broken by the prescribed source. It can supply momentum. There is no closed source dynamics here.

### Static stability

For the specific cosine let $d=|\epsilon|$ and
$c=e^{-2d}-|\xi|Q^2 d/\min_i m_i^2$. If $c>0$, the scalar spatial operators dominate $c$ times their flat versions. Thus at imaginary frequency each positive resolvent is at most $c^{-1}$ times its flat counterpart evaluated at $\omega/\sqrt c$. Integrate the tensor product at zero external energy and project with the unchanged contact and filter. The frequency substitution gives the bound $\Pi_\sigma(0)\preceq c^{-3/2}\Pi_{\rm flat}(0)$. At fixed imaginary frequency the two flat factors are even and nonincreasing out to the zone edge. Represent them as mixtures of centred arcs. Their circular overlap is maximal at zero total momentum, also for the finite Fourier grid.

The code checks positivity of $\Lambda$ in the measured sector. For the full ring a sufficient condition follows by factoring out $l^{1/2}$ on both sides, since $4A_g h^2\lambda e^{2d}<1$ over the stated range. The hop is subtracted so $\Lambda\preceq\lambda e^{2d}I$. For the optional inverse correction of coefficient $C$ it suffices to check

$$
e^{-2d}/\lambda-|C|h^2(e^{2d}-1)-c^{-3/2}\Pi_{\rm flat}(0,0)>0.
$$

Put $C=0$ when absent. In the bare minimal case this recovers the note's sufficient condition $\lambda e^{5d}\Pi_{\rm flat}(0,0)<1$. This bound concerns positivity of the reduced static squared-frequency operator. It gives no general stability theorem for time-dependent metrics, radiation or a microscopic vacuum.

## Which calibration does the field probe?

By dimensional rescaling, with the dimensionless stencil fixed, $hE$ depends on $m_i h$, $\lambda h^2$ and $Ph$. The uniform-source derivative therefore equals $E-P\partial_PE+h\partial_h E$ at fixed bare parameters. The [uniform checks](records/stress.json) keep $\lambda$ fixed for the pitch derivative. A second fit at every displaced pitch would lose this term.

For the minimal bare pole the rest integrand has leading tail $1/(4|K|^3)$. Set $v=L_6'$, $\ell=L_6(\pi)$ using the spatial symbol $L_6$, distinct from the integral $L$. Subtract the continuum tail including the region outside the zone. Changing variables in the $v/L_6^3$ part gives

$$
C=\frac1{4\pi}\left[\int_0^\pi \frac{g(t)^2-v(t)}{L_6(t)^3}\,dt-\frac{1}{2\ell^2}\right].
$$

The subtraction is integrable at zero since $g^2-v=O(t^6)$. On any fixed compact momentum interval with a positive gap the inner error is $O(h^6)$. In the tail the next mass or energy dependent term scales as $|k|^{-5}$ with a relative difference bounded by a constant times $\min((h|k|)^6,1)$ after centring and even averaging. Integrating gives $O(h^4)$. Insertions and the pole derivative start at that faster tail. The spatial contact derivative equals $\lambda^{-1}+O(h^8)$ at fixed $P$. Thus the rest inverse coupling retains $C h^2$ and the leading minimal error is $-Ch^2/(E^2N)$. A simple root shifts by $C h^2/(E_\star^2 N G'_0(Q_\star))$. Holding proper pitch fixed would change the question.

Adding $C h^2(1-e^{-2\sigma})$ to the inverse kernel cancels the displayed source shift. The initial pole is unaffected. For a clock interval formed with strengths $f\lambda_h$ the shifted inverse input is instead $(\Pi(S_0)+Ch^2)/f$. Solving for each moving pole gives the additional state shift in the [final forecast](pitch.md). This is why the two interventions were tested separately. The clock proxy uses a **signed difference of energy splittings** divided by the flat interval. Normalizing each splitting separately and then subtracting would give a different observable.

These conclusions rely on separate external calibrations, a fixed charge assignment and the stated metric completion. A lapse-only test at finite pitch requires specifying a separate variation of the kinetic and interaction operators. In a second spatial direction the transverse stress would need its own prediction. Neither extension follows from the trace calculation alone.
