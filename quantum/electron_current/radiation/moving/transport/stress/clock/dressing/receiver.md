# What the receiver sees after the field changes

[Study](README.md) · [Binding input](binding.md) · [Canonical matrix](components.py) · [Full spectra](spectra.json) · [Receiver records](readings.json) · [Switching bounds](switched.json)

At the [continuum interval zero](../../transverse/maxwell/clock.md) the two stationary level shifts are equal to first order. A sudden perturbation also excites internal waves. A receiver can read their interference even if the change of stationary frequency vanishes. We separate this effect from the spatial regulator error, then bound it using a finite preparation time.

## Separate metric perturbations

Keep the clock in the original one-dimensional laboratory frame. For $ds^2=e^{2A}dt^2-e^{2B}dx^2$ take $A=\epsilon a\cos Qx$ and $B=\epsilon b\cos Qx$ with $(a,b)=(1,0),(0,1)$ or $(1,1)$. Here $a,b$ label metric amplitudes. Keep the two scalar masses $m_1=0.20,m_2=0.80$ and the calibrated doublet. Static linear curvature with the [chosen sign](../../transverse/maxwell/action.md) gives $\sqrt{|g|}R/2=-\partial_x^2 A$. Only the lapse gets the extra leg insertion $\xi a Q^2$.

Let $\mathcal B$ be the signed even-minus-odd **interval** splitting per unit perturbation, divided by the unperturbed moving gap. The conformal result is the sum of lapse and strain to first order. For an independent spectral check, solve the [two full parity problems](../../metric.py) for minimal lapse, minimal strain, their combination and strain with fixed contact. Use the earlier half-coupled conformal spectra on each grid. Reconstruct the improved lapse by adding the difference between improved and minimal conformal splittings to the minimal lapse. The independent derivative below includes curvature directly.

| $Q$ relative to midpoint | Minimal lapse | Improved lapse | Strain | Frozen strain | Improved conformal |
|---:|---:|---:|---:|---:|---:|
| 0.90 | +0.199839 | +0.169622 | −0.005119 | −1.728791 | +0.164502 |
| 1 | +0.040043 | −0.00000014 | −0.00415031 | −1.728302 | −0.00415045 |
| 1.10 | −0.126192 | −0.178026 | −0.003432 | −1.727936 | −0.181458 |

These are 144-site, four-period results. The [first failed test](../../transverse/maxwell/runs.md) used 96 sites. In the new central calculation at 96 sites the strain derivative is −0.00928229 and the improved lapse derivative is about $-4.1\times10^{-7}$. At 1536 sites they are approximately $-3.66\times10^{-5}$ and $1.6\times10^{-10}$. The finite-pitch effect is concentrated in strain. In the continuum its vanishing follows from conservation of longitudinal stress at nonzero static transfer. Freezing the contact breaks that cancellation.

## Which modes can affect a first derivative?

Start in a coherent standing wave at total momenta $\pm P$, $P=Q/2$. The new detector acts on the material channel and a blank bit. Its gate is uniform in the centre coordinate and therefore preserves total momentum at zero source. The perturbation changes momentum by $\pm Q$. The only first-order paths that can interfere with the initial sectors in a bit probability connect $+P$ to $-P$ or the reverse. The $\pm3P$ paths are orthogonal at this order, including for a perturbation during the pulse. A spatially resolved detector, a second scattering, or a later return could distinguish them. This is a restriction on one derivative. It gives no general equivalence of physical states.

Use $n$ sites per period, $r$ periods, pitch $h=2\pi/(nQ)$ and length $L=nrh$. Each exchange channel keeps **all** $nr$ neutral momenta $k$. Label the positive sector by $(P-k,k)$ and the negative sector by its reflection. Write $e_i$ for the original lattice one-body energies and $f$ for the neutral filter. In the positive sector the flat squared generator is

$$
 H_0^2=\operatorname{diag}(e_1+e_2)^2-\lambda_P\,v v^t,
 \qquad s=\sqrt{(1/e_1+1/e_2)/(2L)},\quad v=f s,
 \qquad \lambda_P=\lambda(1-\lambda\,{\rm hop}(P)).
$$

The [symbol, filter and hop](../../rule.py) are unchanged. Each grid has one rest calibration at the original 0.20 and 0.80 masses. Both levels and the 0.35 receiver use it. Each contact includes its $1\pm0.01$ multiplier.

Here are the first-variation rules used to construct the matrix $D$ with the Fourier coefficient $1/2$ of the cosine factored out. For each active leg connect an outgoing momentum $p$ to $p-Q$ with spectator unchanged. A prime denotes the incoming value. Set $d=a-b$. The time weight is $e^{B-A}$, the spatial link weight $e^{A-B}$ and the volume factor $e^{A+B}$. Canonically normalize by the inverse square root of the time weight on both sides of the one-body operator. For link symbol $K(p)$ the energy insertion is then

$$
 \delta e=\frac{(a+b)m^2+\xi aQ^2+
 d[K(p)K(p-Q)+(e^2+e'^2)/2]}{e+e'}.
$$

Use the unwrapped argument of the staggered link symbol. Its sign across a zone edge includes the half-cell phase. The free squared-energy insertion is $(e_1+e_2+e'_1+e'_2)\delta e$. Differentiating the inverse energies and the square root in $s$ gives $\delta s=-\delta e/[2L e e'(s+s')]$. The contact vector receives the outgoing filter times $\delta s+d\,s'/2$ from each active leg. This orders the time-weight normalization before the original neutral filter. Different ordering is another regulator.

Differentiate the rank-one contact including both vectors and $\delta\lambda_P=(1-2\lambda\,{\rm hop}(P))\delta\lambda$. For the consistent metric $\delta\lambda=(a+b)\lambda$. The frozen control sets it to zero. For the [microscopic field](binding.md) set $d=0$, replace the mass insertion by $\gamma_{sf}$, and apply the continuum **fractional** contact change to the finite calibrated contact. Use the same lower 0.20 source and two-species catalogue on both receivers.

In each parity the first-order squared generator is $H_0^2\pm\epsilon D/2$. We use its positive square root. This is a choice of positive-energy pair dynamics, with the canonical flat representation kept fixed across switching. The stationary branch prediction for a normalized bound vector $u$ of energy $E$ is $u^t D u/(2E)$ for the signed splitting. Differencing the two levels and dividing by the moving gap gives $\mathcal B$. Only the derivative is compared with the full periodic problem. The reduced finite-amplitude continuation lacks the higher total momentum sectors.

## Reading the receiver bit

For each exposure prepare the two levels with relative phase $0,\pi/2,\pi,3\pi/2$ on independent copies. A sudden experiment starts with the flat bound modes. A dressed experiment prepares the perturbed bound modes. Compare an immediate read and a separate read after $T=\pi/[2(E_2-E_1)]$ in laboratory time, calibrated on the flat moving gap. Both use a fresh degenerate bit initially in state 0, the channel projector $P_A$ and a one-unit gate with Hamiltonian $H\otimes I+(\pi/2)P_A\otimes\sigma_x$. Define

$$
 V=\tfrac12\big[\exp(-i(H+\pi P_A/2))-\exp(-i(H-\pi P_A/2))\big],
 \quad O=V^\dagger V .
$$

The probability of reading 1 on the bit is $p=\langle O\rangle$. The calculation uses these ensemble probabilities. An individual read supplies just one binary outcome. Infer the phase advance from the argument of $C(T)C(0)^*$ with $C=(p_0-p_\pi)+i(p_{\pi/2}-p_{3\pi/2})$. No input label or computed energy is supplied to the bit. The external preparation phases are used to combine multiple readings. The mean energy change is obtained from the separate stationary calculation. Identity coupling or a blank pulse destroys the fringe. The read is invasive.

For dressed states the same gate factor multiplies both fringes. Its phase cancels exactly, leaving the level difference. For the sudden state the two evolving waves contain other relative modes. The [120 tests](readings.json) compare ten drives, three transfers and four grids. The minimum fringe was 0.9999579 and the maximum norm or gate-work residual was below $1.4\times10^{-14}$. Both the stationary and dressed estimates agreed with the finite derivative within $2.19\times10^{-6}$. **Every sudden reading missed the original $10^{-5}$ test.** The largest absolute difference was 0.02470434. Direct propagation and the independent linear derivative agree within $2.19\times10^{-6}$.

| Central transfer, 192 sites and four periods | Dressed | Sudden |
|---|---:|---:|
| Improved conformal | −0.00233786 | +0.00127981 |
| Improved lapse | −0.00000038 | +0.00454809 |
| Strain | −0.00233846 | −0.00326926 |
| Frozen strain | −1.72739728 | −1.72749870 |

The same gate reads the induced neutral interaction. At this transfer the continuum clock-to-mean ratios are −18.87535 and −42.14830. The 192-site dressed readings divided by the stationary means are −18.88055 and −42.16250. Resolution of a near-zero **metric** signal does not make the **neutral** source universal.

## Switching with a controlled error

The [follow-up](switch.md) holds the physical gate and flat preparation fixed. Turn on the static perturbation with a known envelope $f$ over $0\le t\le R$. Hold it constant thereafter. Allow an extra common wait $w\ge0$ before the first exposure. The second exposure is on another identically prepared system after $w+T$.

In branch $j$ let the internal excitation gap be $\omega_{jk}=E_{jk}-E_{j0}>0$. The even-parity energy perturbation follows by differentiating $H^2$,

$$
 h_{jk}=\frac{\langle jk|D_j|j0\rangle}{2(E_{jk}+E_{j0})},\qquad
 F(x)=\int_0^1\frac{d f(Ru)}{du}\,e^{-ix(1-u)}\,du .
$$

Integration of the first-order evolution gives excited amplitude relative to the ground phase, per unit perturbation,

$$
 \frac{h_{jk}}{\omega_{jk}}\left[F(\omega_{jk}R)e^{-i\omega_{jk}w}-1\right].
$$

The constant piece cancels between exposures. Variation of the common gate acting on the two unperturbed levels also cancels from the phase difference. The diagonal energy shifts give the stationary result. The remaining two sets of coefficients are

$$
 c_{1k}=\frac{h_{1k}}{\omega_{1k}}\frac{O_{1k,20}}{O_{10,20}},\qquad
 c_{2k}=\frac{h_{2k}}{\omega_{2k}}\frac{O_{10,2k}}{O_{10,20}}.
$$

Use real eigenvectors for the two real symmetric generators. The first branch contributes the conjugated oscillatory factor, the second the direct one. The fringe uses the conjugate of the matrix element, so its phase has the opposite sign. Each oscillatory difference has magnitude at most two. The factor of two for even-minus-odd gives the uniform bound

$$
 |\mathcal B_{\rm read}-\mathcal B_{\rm stationary}|
 \le\frac{4}{T(E_2-E_1)}\sum_{j,k>0}|c_{jk}|\,|F(\omega_{jk}R)|.
$$

Here the sum takes both branches and their excited modes. For a step $F=1$. The [effect-matrix reconstruction](switch.py) recovers the first sudden derivative within $5.71\times10^{-10}$ across the grids. The old calculation propagated the derivative through the gate directly.

The linear rise gives $F=e^{-ix/2}\operatorname{sinc}(x/2)$ with $\operatorname{sinc}(y)=\sin(y)/y$. For $f(Ru)=(1-\cos\pi u)/2$,

$$
 F=e^{-ix/2}\frac{\pi^2\cos(x/2)}{\pi^2-x^2},\qquad F(\pi)=-i\pi/4 .
$$

The calculation uses shifted sinc functions at the removable point. Direct integration on nine inputs agrees within $1.8\times10^{-14}$ for both shapes.

| Rise time in flat cycles | Largest linear bound | Linear misses | Largest cosine bound | Cosine misses |
|---:|---:|---:|---:|---:|
| 1/16 | 0.01059 | 120 | 0.004968 | 120 |
| 1/4 | 0.003139 | 120 | 0.0002766 | 102 |
| 1 | 0.0008160 | 111 | 0.00001730 | 39 |
| 4 | 0.0002106 | 104 | 0.000001045 | 0 |

A cancellation at a single time would be misleading. For a quarter-cycle cosine rise the largest signed magnitude at zero additional wait is only $2.75\times10^{-6}$ or less, yet 102 bounds exceed the criterion. A missed bound is inconclusive about any particular wait. For the four-cycle rise an independent check uses only $\omega_{\min}$ and the sum of absolute weights. Since $\omega_{\min} R>\pi$, one can replace every $|F|$ by $\pi^2/[(\omega_{\min}R)^2-\pi^2]$. Even this looser bound stays below $3.35\times10^{-6}$ on all tested grids.

These are analytical first-order bounds evaluated with numerical spectra. There is no interval enclosure of eigensolver roundoff, finite-amplitude remainder, infinite-volume limit, timing noise, receiver sampling cost or source propagation. The additional four cycles are a real preparation cost within this protocol.
