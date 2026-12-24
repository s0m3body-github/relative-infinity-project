# Does each speed occur only once?

*Computer-assisted proof for review · [Integer table](data/speed.json) · [Speed verifier](speed.py) · [Integral verifier](band.py)*

## 1. The derivative to test

The 267 sampled speeds increase. A finite list alone leaves open a turn between samples. Here we enclose the root and its implicit derivative on 64 continuous intervals. This also supplies a quantitative check on the [profile integral](coefficient.md).

Use the [original contour certificate](../certificate.md). In its variables $z=a+ih$ and $y=\cos\theta$ write $F(z,y)=A(z)+yB(z)$. Track the **positive** height root, whose reflected partner gives the rightward velocity $b=\tanh h$. The original count isolates exactly one simple root in $0.19<a<0.30$, $0.045<h<0.105$ for the whole cosine interval. At this root

$$
\frac{dz}{dy}=-\frac{B}{F_z},\qquad
-\frac{dh}{dy}=\frac{\mathrm{Im}(B\overline{F_z})}{|F_z|^2}.
$$

Since the cosine decreases on the phase interval, a positive right-hand side proves strictly increasing speed. The count identifies each enclosed zero with the same branch.

**Inputs.** Split $[-0.981,-0.831]$ into 64 equal closed intervals. Two additional narrow intervals enclose the true endpoint cosines by nested square roots. The original sampled values suggest centres $z_0$ only. The argument checks each stored centre and works regardless of its source. Each has $0.239\le\mathrm{Re}\ z_0\le0.250$ and $0.064\le\mathrm{Im}\ z_0\le0.084$.

Rescale $z=z_0+Rw$ with $R=0.016$. The 16 sample points $|w|=1$ lie strictly inside the original small-box bounds. In the larger disk $|w|\le4$, the real part of $z$ is between 0.175 and 0.314 and the absolute imaginary part is at most 0.148. The Hermitian growth exponent of the normalized generator is bounded by

$$
\tfrac12|\mathrm{Im}\cos(z/2)|\le\tfrac12(0.157)\sinh(0.074)<0.007.
$$

This uses nonnegative real part of $\sin z$. Unitary conjugation on the individual packets handles every real $|y|\le1$. Thus $|F|\le e^{0.224}<2$ on the larger disk. The same bound holds for $B$ as half the difference at $y=\pm1$.

## 2. Turning integer samples into analytic bounds

Use the original packet normalization, integer scale $10^{24}$ and second-order midpoint matrix at spacing $1/n$. At the new spacings, the bump argument uses $(8n)^2/[(8n)^2-j^2]$ for odd half-grid indices $j$. Spectral coordinates are integer multiples of $10^{-15}$. The half-angle is still represented exactly. The original small-box prefix bound improves since the total defect bound decreases and the per-step reserve still fits. In [certificate §3](../certificate.md#3-bounds-at-the-computed-nodes) replace 256 by $n$ in the telescoping estimate. The transfer error is less than

$$
e^{0.128}\left(\exp[32(0.5/n^2+3\cdot10^{-7})]-1\right)+10^{-10}.
$$

| Steps per unit | Use | Upper bound reserved |
|---:|---|---:|
| 512 | 64 coarse intervals | 0.000085 |
| 1,024 | Two coarse endpoints | 0.000030 |
| 2,048 | 64 fine intervals | 0.000016 |
| 4,096 | Two fine endpoints | 0.000013 |

Let $c_k(y)$ be the Taylor coefficients of $F(z_0+Rw,y)$ at zero. Cauchy gives $|c_k|\le2/4^k$. For each $0\le k<6$ the 16-point average with weights $\exp(-2\pi i j k/16)$ returns $c_k$ plus the coefficients with indices $k+16,k+32,\ldots$. The total alias error is at most $2/(4^{16}-1)$.

Nested square roots put each coordinate of a unit direction within $2\cdot10^{-12}$ of its stored rational. Weight error is below $3\cdot10^{-12}$ in modulus. The node moves by less than $5\cdot10^{-14}$ in the physical coordinate. Cauchy bounds the derivative in that neighbourhood by 43, so the displacement and weight errors together cost less than $10^{-9}$. Add $10^{-8}$ to the mesh reserve to cover these and aliasing. Denote the result by $e$.

The table contains the two complex coefficients $A,B$ at each node, scaled by $10^{24}$. Evaluate the affine combination before applying the error budget. The bound $e$ holds for every $y$ in the interval. It also bounds the error in the transformed $B$ alone by taking the half-difference. All transforms of stored values use exact rational arithmetic.

## 3. Existence, orientation and margins

Let $f_k,g_k$ be the computed coefficients at the panel midpoint for $F,B$ respectively. If the panel half-width is $q$, the true errors are bounded by $e_k=e+q|g_k|$ for $F$ and $e$ for $B$. For radius $s\le0.100$ in the rescaled coordinate take

$$
L=2(s/4)^6/(1-s/4),\qquad L'=L(6/s+1/(4-s)).
$$

These bound the omitted series and its derivative throughout the disk. Compare with $f_1 w$ by Rouché’s theorem. The verifier retains a radius satisfying

$$
s|f_1|>|f_0|+e_0+se_1+\sum_{k=2}^5(|f_k|+e_k)s^k+L .
$$

This disk contains exactly one zero for every parameter in the panel. It is well inside the counted rectangle. On it, radii for $F_w$ about $f_1$ and for $B$ about $g_0$ are

$$
r_f=e_1+\sum_{k=2}^5 k(|f_k|+e_k)s^{k-1}+L',\qquad
r_g=e+\sum_{k=1}^5(|g_k|+e)s^k+L .
$$

The lower bound $m=\mathrm{Im}(g_0\overline{f_1})-|g_0|r_f-|f_1|r_g-r_fr_g$ is positive. Consequently $-dh/dy\ge Rm/(|f_1|+r_f)^2$. Square-root intervals enclose complex moduli.

| Mesh | Largest physical radius | Rouché surplus at least | Sign margin at least | Lower bound on −dh/dy |
|---:|---:|---:|---:|---:|
| 512 | 0.000432 | 1.0796 × 10⁻⁷ | 0.00040779 | 0.09219 |
| 1,024 | 0.000080 | 4.9580 × 10⁻⁶ | 0.00041588 | 0.09555 |
| 2,048 | 0.000256 | 1.5452 × 10⁻⁷ | 0.00041476 | 0.09532 |
| 4,096 | 0.000032 | 1.0185 × 10⁻⁶ | 0.00041763 | 0.09632 |

The reported margins are rounded down. The main 2,048-step panels cover the entire interval, including both ends. The narrow endpoint runs improve the length estimate. A second implementation using full matrix products regenerated all 2,112 integer evaluations. Both implementations share the analytic error assumptions.

## 4. An enclosure for the integral

For a root disk use its coordinate extrema to enclose $c=\tan(a/2)$ and $\kappa=\cosh h\sin a$ by $[c_-,c_+]$ and $[k_-,k_+]$. For displacement $0<d\le1$ the following bounds suffice.

$$
H(d)\le\tfrac{10}{3}c_+\tanh(k_+ d/2),
$$

$$
H(d)\ge\tfrac53[2(u-u^3/3)-4c_+k_+e^{-47k_-}],
\qquad u=c_-\tanh(k_-d/2).
$$

For the upper bound drop the opposing edge increment. The largest increment of $f$ over a length $d$ is centred at zero by the monotonicity of $f'$. Use $\arctan x\le x$. The lower bound tests that centred position and pays for the opposite edge as in the [two-edge proof](coefficient.md). The code uses alternating trigonometric series, positive exponential sums with an upper geometric remainder where needed, and rational outward rounding. It checks both strict comparisons with 0.02 on a displacement grid of step 0.00001.

Project each disk onto a speed interval by taking hyperbolic tangents of the height extrema. Split the outer interval enclosing $V$ at all such boundaries and the two inner endpoint bounds. For each resulting slab $[p,q]$, take the smallest lower resolution $d_-$ and largest upper resolution $d_+$ among all panels covering its interior. Every actual speed there has a covering panel. For a lower sum include only slabs guaranteed inside $V$. For an upper sum include them all. The respective contributions are

$$
\frac{q-p}{(1+q)d_+},\qquad \frac{q-p}{(1+p)d_-}.
$$

| Quantity | Coarse enclosure | Fine enclosure |
|---|---|---|
| Initial speed | [0.065309437, 0.065468754] | [0.065357232, 0.065420959] |
| Final speed | [0.082244472, 0.082371606] | [0.082276256, 0.082339823] |
| All resolutions | [0.39092, 0.41683] | [0.39132, 0.41628] |
| Integral | [0.038528352, 0.039484650] | [0.038776385, 0.039235489] |

Both sums use 129 slabs. From the review directory run **python3 speed.py** to regenerate the table, then **python3 band.py**. The option **python3 speed.py --quick** trusts the archived nodes and checks the subsequent inequalities. Run **python3 ../verify.py** separately for the original spectral count. The integral measures the cost of the limiting translated profiles under the specified reporting law. Its identification with the full label limit has a [separate analytic condition](uniform.md).
