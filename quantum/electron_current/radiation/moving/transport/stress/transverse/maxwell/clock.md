# Review of the bound clock and a second kind of zero

The [subsequent switched test](../../clock/dressing/receiver.md) separates lapse and strain at this transfer. It also checks the effect of preparing the field gradually and records the cost in clock cycles.

[Study](README.md) · [Microscopic action](action.md) · [Original bound clock](../../clock/README.md) · [Spectra and error separation](runs.md)

**A field can raise both levels by the same amount and leave their interval unchanged to first order.** This happens in the scalar model at a different transfer from the zero of the single-pair response. It can happen even when both individual *fractional* responses are close to one.

## What the original experiment establishes

The [free evolution](../../clock/clock.md) uses one Hermitian contact matrix with two eigenchannels. Its 0.01 mixing changes a single binding calibration into two poles. The earlier comparison between preparations alone did not demonstrate a clock. Coherent preparation and a switched receiver in the doublet supply a record. In the rest frame the continuum period is 8775.220338. The [archived readout](../../clock/records/beat.json) has minimum full-area contrast 0.9997893 and maximum disturbance about 0.50. Identity and blank controls lose the useful fringe. External timing, repeated preparations and fresh blanks matter. An isolated phase variable or a fitted pole difference would overstate what a single receiver measures.

For a uniform source let $\alpha_i=\partial_X\log M_i$, and let $A,R$ be the fractional derivatives of the mean mass and gap. Exact algebra gives

$$
 R-A=\frac{2M_1M_2}{M_2^2-M_1^2}(\alpha_2-\alpha_1).
$$

A small differential acceleration is a weak test of the clock when the gap is small. In the [held and released calculation](../../clock/records/fall.json), freezing the conversion gives $\alpha_1=1.00073620$, $\alpha_2=0.99927495$ and $R=-0.99997916$. The held phase uses an ideal reference. The released packet uses a slowly varying local mass. Their agreement with the work identity is a consistency check across two approximations. It does not show simultaneous free fall, transmission and readout by one isolated apparatus.

## Test at nonzero spatial transfer

Take the static conformal perturbation $\sigma(x)=\epsilon\cos Qx$ in laboratory time. Set $a=0.20$, $b=0.80$, $M_0=0.98$, $\eta=0.01$ and $\lambda_0^{-1}=\Pi(M_0^2)$. In channel $j=+1$ (lower, 1) or $-1$ (upper, 2), $\Pi(S_j)=1/\lambda_j$ with $\lambda_j=\lambda_0(1+j\eta)$ and $S_j=M_j^2$. The [action](action.md) fixes the insertions. For momentum $\pm Q/2$ write $E_j^2=S_j+Q^2/4$, $N_j=\Pi'(S_j)$ and use the [normalized leg triangle](../../derivation.md#stress-from-a-boundary-term) $I_i$,

$$
 E_j^2 G_j =
 \sum_{i=a,b}(m_i^2+\xi_{i,j}Q^2/2)I_i(S_j,Q)
 -\left(1+\frac{\rho_jQ^2}{2\lambda_j}\right)\frac{\Pi(S_j)}{N_j}.
$$

Indeed the inverse contact varies by $-\delta\lambda_j/\lambda_j^2$, and the derivative of the inverse pole with respect to squared energy is $-N_j$. The factor of two in the metric variation cancels the factor of two converting a squared-energy change to an energy change. The periodic perturbation has Fourier amplitude $\epsilon/2$. The even and odd standing waves have opposite shifts. Their signed difference per unit $\epsilon$ is $U_j=E_jG_j$. Define the interval response

$$
 \mathcal B(Q)=\frac{U_2-U_1}{E_2-E_1},\qquad
 \mathcal A(Q)=\frac{U_2+U_1}{E_2+E_1}.
$$

These use the **moving** gap and two parity splittings. They concern a static spectroscopy protocol. A phase-sensitive receiver evolving in this periodic field would be another experiment. The symbol $\mathcal B$ has no connection to the Coulomb $D$-term. There is no independent transverse axis in one space dimension.

At zero transfer $I_i=\partial S_j/\partial m_i^2$ at fixed strength. Homogeneity gives $\sum m_i^2 I_i-\Pi/N_j=S_j$, so $G_j(0)=\mathcal A(0)=\mathcal B(0)=1$. This is a forward limit. At $Q=0$ itself there are no distinct opposite momenta to split.

### The two zeros are distinct

Set $\xi_a=\xi_{b,j}=\xi$ and $\rho_j=0$. The old transfer $Q_0=2.59951690178$ makes the **unsplit** minimal response vanish to the quoted accuracy. At the same transfer the two eigenchannels have different responses.

| Transfer and coupling | $G_1$ | $G_2$ | $\mathcal A$ | $\mathcal B$ |
|---|---:|---:|---:|---:|
| $Q_0$, minimal | −0.00002357 | +0.00002239 | −0.00000059 | +0.17353516 |
| $Q_0$, $\xi=1/2$ | +0.08794737 | +0.08512981 | +0.08653840 | −10.55326249 |
| Interval zero, $\xi=1/2$ | +0.97983172 | +0.97911677 | +0.97947412 | 0 |

At the new zero both $U_j$ are approximately 0.960337963 and the flat moving gap is 0.000715675589. The perturbation is therefore visible to a measurement of either level against an external reference. The **difference** is blind at first order. Even the minimal-coupling interval is distinguishable there. Its 1536-site derivative is about +0.04001 against −0.00003655 for the half-coupled model. A zero of one record cannot license removal of the field from the physical state.

The [original lapse and strain spectra](../../clock/records/interval.json) provide an additional check at $Q_0$. With 48 sites per period the minimal lapse and strain readings were +0.17353516 and −0.00001999. Their sum recovers the finite-grid conformal reading +0.17351517. Freezing the contact changes the strain result to −1.70298132. The small strain in the consistently varied model shrinks under refinement. The new zero was tested for the combined conformal perturbation only. Separate lapse, strain and frozen-contact spectra at the new transfer remain untested.

### What the sign certificate proves

For an active mass $u$ and spectator $v$ put $t=S-u^2-v^2$, $d=4u^2v^2-t^2$,
$L=4\pi\Pi=2(\pi-\arctan(\sqrt d/t))/\sqrt d$ and $L'=(2+tL)/d$. Here $t,d$ are positive. With $x=Q/(2u)$ the [edge reduction](../../edges.py) gives

$$
 H_u=\frac{\operatorname{asinh} x}{u^2x\sqrt{1+x^2}},\qquad
 I_u=\frac{(S+v^2-u^2)L+(S+u^2-v^2+Q^2/2)H_u}{(d+v^2Q^2)L'} .
$$

Use $H_u(0)=1/u^2$. The subthreshold poles are isolated, $L'>0$, the denominators are positive, and $E_2>E_1$ at every finite transfer in this test. Hence $\mathcal B$ is continuous. The [192-bit Arb check](interval.py) encloses each invariant using the original [pole bracket](../../clock/response/certificate.py), then encloses the interval on a decimal transfer grid. The [record](results.json) under **results → continuum → bracket** gives

| Exact $Q$ | Enclosed $\mathcal B$ rounded outward |
|---:|---:|
| 0.06032937499016 | $[2.62989,2.62990]\times10^{-13}$ |
| 0.06032937499017 | $[-2.56897,-2.56896]\times10^{-14}$ |

Both $G_j$ remain positive throughout the closed bracket. The intermediate value theorem gives **at least one** interval zero inside. The displayed midpoint is a numerical test input. The separate parameter integral gives $7.76\times10^{-13}$ there. Floating-point cancellation to exactly zero in one formula carries no proof. No uniqueness, finite-amplitude cancellation, finite-lattice zero at that same momentum, or insensitivity to other perturbations follows.

## Can the microscopic attraction generate the clock law?

The [source archive](../../clock/records/source.json) answers a different question. For the two charged species the unmodified direct density ladder has positive static margin 0.702557 and a massive pole at 0.397763. Thus $\lim_{k\to0} k^2V_{si}(k)=0$ for both levels. The ratio of residues is undefined. The artificially critical multiplier 3.361991 supplies a massless pole. Beyond it the static stability control fails.

* In the [source-driven experiment](../../clock/response/experiment.md), tuning gives signed clock-to-mean ratios −15.008166 and −35.294059 at masses 0.20 and 0.35. The sudden receiver reads −15.012078 and −35.305313. Attraction alone does not set the clock sign. The stationary mass measurement supplies the denominator. The receiver supplies only the beat.
* The [equal-mass sign and three-composition obstruction](../../clock/response/derivation.md) apply to the stated density insertions. Signed, level-specific coefficients shared across compositions still miss by at least 8.51367565% and 8.48761131% respectively, to displayed precision. Within four common microscopic slopes the determinant for 0.20 and 0.35 is about −0.02102. Exact unit responses require $(1,1,1,0)$. The condition number near 255 limits inference from noisy data. The result fixes first derivatives within that family.
* The [finite-distance test](../../clock/response/README.md#a-match-at-one-distance) even allows one clock to match while another fails. It projects onto an elastic doublet with held centres. The full relative-wave readout instead uses a long-wavelength static source. The nine earlier pitch failures and their [refinement](../../clock/response/refined.json) remain relevant. Neither is a retarded source-to-clock evolution with support recoil and field energy included.

The missing physical step is a stable interaction that generates its own response on the receiving binding operator and carries the energy and stress of that interaction into the source. The imposed metric supplies a benchmark for that step. Scaling the contact by hand would assume the required vertex. A successor should retain the signed interval, the two-composition receiver, the equal-mass blind-mean control and the supercritical instability on their original calibrations.
