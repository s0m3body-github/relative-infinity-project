# Reading an unfinished comparison

**Relative Infinity™ · [Time and information](cost-time.md) · [Outward calculation](velocity.py) · [Forecast](velocity-protocol.md)**

Why can one compute the exact number of missing calibration symbols from a small set of velocity bounds? The essential fact is that a faster response at one instant cannot put the gains out of order later in this particular apparatus.

## Ordering the velocities

Fix a probe with threshold $g$, driver speed $v$, dimensionless time $u=\lambda(g)T$ and barrier ratio $m=A(s)/A(g)$. Write $d=-\dot r/v$. The measured probe speed is $v(1-d)/2$. At entry $d=1$. The [energy equation](cost-time.md) gives, during contact,

$$
(d')^2=(1-d^2)(m-1+d^2).
$$

Here the prime denotes a derivative in $u$. Initially $d$ decreases. For $m<1$ it reaches $\sqrt{1-m}$ at $\mathcal K(m)$, rises back to one at $2\mathcal K(m)$ and then stays there. At $m=1$ it tends to zero. For $m>1$ it decreases through zero to $-1$ and stays there.

The first time a decreasing branch reaches $d$ is
$$
I_m(d)=\int_d^1\frac{dz}{\sqrt{(1-z^2)(m-1+z^2)}}.
$$
This decreases with $m$ wherever both branches reach that level. Hence on the decreasing branches, the larger $m$ has smaller or equal $d$ at common time. For two increasing branches, the return time to the same $d$ is $2\mathcal K(m)-I_m(d)$, increasing in $m$. That gives the same order. Only the smaller $m$ can already be on the rising branch while the larger is still descending, because the pass minimum time increases with $m$. In this case the existing order can only widen until one branch ends or the other begins to rise. The free continuations at $1$ and $-1$ preserve the order. The velocity is thus nondecreasing in sampled gain for every fixed time and every station. The argument includes the turning orbit without extending a periodic mathematical solution beyond physical separation.

## From ordering to an exact alphabet

Sort the true gains. For common sampling uncertainty $[-\delta,\delta]$ the possible noiseless records for rank $i$ form a coordinatewise ordered curve, from vector $L_i$ at the lower sample to $U_i$ at the upper sample. Each point has a closed sup-norm error box of radius 0.1. All tested bands for distinct ranks are disjoint in sampled gain. For ranks $i<j$,

$$
\text{a common record exists}\quad\Longleftrightarrow\quad
\max_k (L_{j,k}-U_{i,k})\le0.2.
$$

Necessity follows from order. For sufficiency, both endpoint samples are physically possible and the coordinatewise midpoint works. Every intervening rank admits this **same** record, since its noiseless velocities lie between the endpoints. This uses the full output error box and one sampled gain per history. It does not choose a different gain for each probe.

Let the largest such consecutive block have $b$ ranks. They need $b$ different supplementary symbols. A symbol equal to the true rank modulo $b$ suffices, since no two ranks $b$ or more apart can share a record. In particular a certificate needs only

1. One block of length $b$ whose endpoint velocity differences are at most 0.2 at every probe, with a singleton accepted immediately.
2. One separating probe for each pair of ranks exactly $b$ apart. The ordering covers all wider gaps.

This replaces exhaustive pair comparisons and makes the extra message independent of the noise realization. The receiving decoder still has to identify the compatible rank from the record and symbol.

## Integer certificate

The [floating comparison](supplement.py) and the proposal routine in [velocity.py](velocity.py) suggest a block and probes. Only the following inequalities decide whether to accept the witnesses.

Use integer units $10^{-80}$ with floor and ceiling division. Bound $\pi$ by Machin's identity with 64 terms and the next alternating term for each arctangent. For the operating angles use the sine series through degree 65 with the next term bounding the remainder. Square and divide outwards for $m$ and use integer square roots for $v$. Exact comparisons of rational sample and threshold determine the branch.

For a short initial argument $h=2^{-48}u$ take $y=\operatorname{sn}^2(h\mid m)$. The function $s_0=\operatorname{sn}$ starts with value zero and slope one, with $s_0''=-(1+m)s_0+2ms_0^3$. For $h\le 0.1$ and $0<m<2$ this gives $h-h^3\le s_0(h)\le h$. Indeed while $0\le s_0\le0.1$ it is concave and $s_0''\ge-3h$, keeping it positive and below the tangent through that interval. Square these bounds.

The [Jacobi addition formulas](https://dlmf.nist.gov/22.8) give the following three expressions, with parameter $m$ equal to the square of the modulus. They also follow by differentiating the doubled solution with the same initial conditions.

$$
\operatorname{sn}^2(2h)=\frac{4y(1-y)(1-my)}{(1-my^2)^2},\qquad
\operatorname{cn}(2h)=\frac{1-2y+my^2}{1-my^2},\qquad
\operatorname{dn}(2h)=\frac{1-2my+my^2}{1-my^2}.
$$

On this real branch $d=\operatorname{dn}(u\mid m)$, including $m>1$ where it equals $\operatorname{cn}(\sqrt m\,u\mid1/m)$. A pass reaches its halfway time at the first zero of cn. Reflection reaches its halfway time at the first zero of dn. Starting below that time, doubling can at most reach the first exit. If the doubled argument has reached halfway and a further doubling remains, the final velocity is the appropriate free velocity. Otherwise continue with outward bounds for the new square. On the final in-contact step use $vmy(1-y)/(1-my^2)$ for the probe velocity. Any indeterminate halfway sign or unsafe denominator invalidates that check. Equality of gain and threshold is excluded here and treated analytically in the [delay argument](cost-time.md).

The recorded block indices and probe indices are zero-based. The upper block spread and lower separating gap in the [packet](observer-velocity.json) are integers in the stated units. A missing separating gap means the block already covers the whole catalogue. The calculation bounds the ideal reduced dynamics and specified measurement errors. It does not certify the floating trajectories of a larger world or the accuracy of real manufactured apparatus.
