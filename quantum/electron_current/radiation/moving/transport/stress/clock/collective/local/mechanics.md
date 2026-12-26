# Can we launch the interior wave without preparing its field?

[Study](README.md) · [Initial plan](protocol.md) · [Constant spring plan](uniform.md) · [Chain](chain.py) · [Mode calculation](uniform.py)

The [earlier breathing layer](../cavity/source.md) had one displacement. Every part had to know the net force. Each new face responds only to its own restoring force, the strain of its neighboring links and the fields on its two sides. There are two separate problems. Can a source oscillate without radiating in the common channel? How can it get into that state?

## A reciprocal local law

Keep the previous material calibration, radius 8 and compact normalized radial profile $g$. For $6<r<10$ let $X(r,t)$ be a displacement variable. The excess radial number is $-(gX)'$ and its current is $g\dot X$. Their local continuity equation is an identity. There is no flux at the two ends. With radial fields $u_\mu$, use

$$
 \ddot u_\mu-u_\mu''+\mu^2u_\mu=BX,\quad BX=-\frac{(gX)'}r,\qquad
 C\ddot X-(T X')'+K X = g\sum_\mu\beta_\mu(u_\mu/r)' + f .
$$

Here $\beta_\mu=7\gamma c_{s\mu}^2$, $\gamma=0.001$, $T=C/4$, $C=\lambda M_s g$. With $y=(r-8)/2$, the earlier [affine flow](../cavity/support.md) needs local inertia $M_s g^2/(P-Xg')$ for uniform displacement. Bound its ratio to $M_sg$ by $(13/12)(1-y^2)/(1-0.78|y|)$ for $|X|\le0.12$. The maximum is $\lambda=(13/6)/(1+\sqrt{1-0.78^2})$. This uniform multiplier costs more than the earlier spatially varying lower bound. For spatially varying displacements the term $gX'$ can change positivity. Use only the linearized theory here.

The energy includes mechanical kinetic, local spring and link terms, field energies with weights $\beta_\mu$ and interaction $-\sum_\mu\beta_\mu u_\mu BX$. Integrating by parts gives $B^*u=g(u/r)'$. In a local accounting put the interaction density at the face as $-\sum_\mu\beta_\mu gX(u_\mu/r)'$. Differentiation gives

$$
 \partial_t e +\partial_r\left[-T X'\dot X-
 \sum_\mu\beta_\mu\dot u_\mu\left(u'_\mu+gX/r\right)\right]= f\dot X .
$$

Each spring exchanges momentum with its support. The laboratory holds the equilibrium profile fixed. The action supplies a strain stress $TX'$ and an energy flux. It does not derive the anchor stress, a boost law, a closed momentum balance for the whole apparatus or the coupling of every stored energy to gravity. The previous second harmonic and competing energy locations remain separate tests.

## Discrete stability and the outgoing zero

Use field nodes $r_j=jh$, zero end values, faces $r_{j+1/2}$ and a difference of adjacent face currents divided by $h r_j$. Thus $\sum_j h r_j(BX)_j=0$ for arbitrary face displacements. In the reaction use the transpose with the same weights. Use the harmonic mean of neighboring inertias divided by four for the strain coefficient. The following identity follows by telescoping the diagonal terms. Extend $u/r$ finitely to the origin.

$$
 \sum_j h(\Delta_h u)^2 =
 \sum_j h r_j r_{j+1}[\Delta_h(u/r)]^2 ,
$$

where $\Delta_h$ is the forward difference per length. Complete the square in this gradient for each field. A lower bound on the relaxed pinning per unit inertia is

$$
 \min_i\left[\frac{K_i}{C_i}-
 \frac{g_i^2\sum_\mu\beta_\mu}{C_i r_j r_{j+1}}\right]
$$

for face $i$ joining nodes $j,j+1$. The [finest mesh](springs.json) gives at least 0.31814. This is a sufficient bound. With no pinning, a uniform nonzero displacement costs zero strain and drives a nonzero static field. Minimizing the quadratic field energy gives a strictly negative direction. The [computed Rayleigh values](retuned.json) at pitch 1/32 range from −0.00001853 to −0.00001075. Removing the anchors requires a different law or additional material.

The outgoing inverse matrix of the discrete radial field at frequency $w$ is

$$
 G_{\mu,jl}=\frac{h^2\sin(k r_<)e^{ik r_>}}{\sin(kh)},\qquad
 2\sin(kh/2)=h\sqrt{w^2-\mu^2}.
$$

Take the outgoing or decaying branch. At zero frequency in the common channel this is $h r_<$. Substitution on the diagonal gives the unit jump. The one propagating channel has zero exterior amplitude when $\sum_j (BX)_j\sin(k r_j)=0$. With uniform $X=1$ the first zero gives $w=0.56405587849$ on the finest grid. The errors against the earlier continuum root at pitches 1/8, 1/16 and 1/32 are 0.00010502, 0.00002625 and 0.00000656. Select each $K_i$ from the local force equation at this root.

| Prepared velocity through time 128, pitch 1/32 | Maximum common peak at 30 divided by peak at 2 over eight specimens |
|---|---:|
| Locally selected rate and uniform displacement | $7.08\times10^{-14}$ |
| Inertia-weighted mean rate, same displacement | $8.06\times10^{-7}$ |
| Increase the bare squared frequency by $(1.05^2-1)w^2$ | 0.22310 |
| Single rate and adjusted displacement | $7.61\times10^{-13}$ |
| Single rate from the lower local shared specimen, each optimal profile | $7.60\times10^{-5}$ |

## How a single rate can work

Use mass-normalized coordinates. Let $D$ map a normalized mechanical vector to the physical radial drive and $L_T$ denote the strain matrix. Eliminate the field at frequency $w$. Minimize the real symmetric matrix

$$
 H(w)=L_T-\sum_\mu h\beta_\mu D^T\Re(G_\mu)D .
$$

Call the lowest eigenvalue $e(w)$ and the vector $v(w)$ with positive overlap with uniform motion. Solve the open-channel zero for $D v(w)$ near the old frequency. Then $K_i/C_i=w^2-e(w)$ everywhere. The omitted imaginary part is proportional to the outer product of the sine vector with itself in that one open channel. It kills the selected drive exactly at the zero. Check the reconstructed fields in the **full** equations. This is a numerical construction at the selected pitches. The semi-infinite Green solution is truncated far into the decaying tails for evolution.

The [first elimination](adaptive.json) missed the $h$ multiplying $\beta_\mu$. A vanishing sine overlap survived this mistake. At pitch 1/32 the residual of the joint equation reached 0.000720. Both field legs contribute $\sqrt{h\beta_\mu}$. Restoring those factors reduced the maximum residual to $5.10\times10^{-13}$. The normalized displacement varies by 0.00001468 to 0.00002432 across the layer. The shift of the root relative to the **same grid** is between −$1.04\times10^{-8}$ and +$1.55\times10^{-8}$. The absolute mesh shift is larger. The comparison tests a mechanism, without claiming a continuum frequency at this precision.

## Work and a finite preparation

For coordinates $z$ with kinetic mass one, step $d=h/2$, and the symmetric coupled operator $L$, update $z_{n+1}=2z_n-z_{n-1}+d^2(f_n-Lz_n)$. The exactly paired energy and external work are

$$
 E_{n+1/2}=\tfrac12\|(z_{n+1}-z_n)/d\|^2+\tfrac12 z_n^TLz_{n+1},\quad
 E_{n+1/2}-E_{n-1/2}=f_n^T(z_{n+1}-z_{n-1})/2.
$$

The row-sum bound $d^2\|L\|_\infty<4$ and positive stiffness suffice for positivity. The finite update has one-link dependence per step. Its strict numerical front can travel two radial units per unit time. This discretization supplies no relativistic signal-speed proof. The wall is at $160+\lceil t_{\rm drive}/2\rceil$ with the probes inside. The common propagating waves have group speed at most one on the empty line. Weak lattice precursors and finite-wall effects should be distinguished from actual exact zeros. Project the same two-step energy onto the unit joint eigenvector to measure the loaded fraction. This projection is a diagnostic available to the calculation alone.

Apply equal acceleration to the selected faces. With $N$ steps near an integer number of periods, take $\sin^2(\pi n/N)\cos[\theta(n-N)]$ where $\theta=2\arcsin(dw/2)$. The [pulse comparison](loads.json) adjusts one overall amplitude to give net work 0.00005. The table uses the upper local shared source, force confined to $7<r<9$ and pitch 1/32. The exterior peak covers **the entire launch**. The ratios use the interior peak after release and an exterior peak either after release or starting 47 units later.

| Periods | Projected fraction | Exterior peak | After release | After 47 |
|---:|---:|---:|---:|---:|
| Impulse | 0.95142203 | 0.00114665 | 0.67559 | 0.01986 |
| 2 | 0.99996946 | 0.00094723 | 0.54611 | 0.000138 |
| 8 | 0.99998944 | 0.00031991 | 0.12884 | $2.15\times10^{-6}$ |
| 16 | 0.99999459 | 0.00016256 | 0.02125 | $2.67\times10^{-8}$ |

The sixteen-cycle launch takes 178.234375 time units. Gross positive work is 0.00005000005745 and the actuator takes back about $5.74\times10^{-11}$. The projected fraction counts energy, while the peak ratios compare amplitudes in one channel. They answer different questions. Over all confined launches the maximum change in fraction from pitch 1/16 to 1/32 is 0.000128. The joint experiment [transfers a single actuator](comparison.md) without energy renormalization and uses the constant rate. Its target oscillator need not have an exact trapped mode, so it receives no credit for the projected fraction above.
