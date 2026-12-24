# How much does a moving receiver's starting position matter?

*Conditional result for independent review · [Rational verifier](dilation.py) · [Bounds for every disk](data/dilation.json) · [Numerical probes](data/dilation-probes.json)*

**Update.** The [strict convexity argument](curvature.md) sharpens the ratio below to **greater than 2.0000012 and at most 2.0922**, subject to the same scattering assumptions. The two independent enclosures are retained here for comparison.

Take two identical receivers moving at the same exact speed inside the outgoing velocity range. Start one at the origin. Shift the other so that it eventually tracks the centre of its matched pulse. **The first needs between 1.93 and 2.10 times as many preparation labels in the long-time limit.** The shift changes which pairs can share a label. For the aligned receiver, departures at equal speed differences to the left and right give the same limiting history. At the origin, even rescaling one of the speed differences cannot hide the direction.

This comparison assumes the [spectral certificate](../certificate.md), [strictly monotone speed](speed.md) and [uniform aperture limit](uniform.md), including the continuous displacement with the [corrected normalization](norming.md). The last analytical step remains under review. The calculation bounds constants in a mathematical model. It gives no onset time or experimental error estimate.

## 1. One label for a whole history

Use the compact three packets with phase in $[13\pi/16,15\pi/16]$, charge 2.4 and laboratory signal speed one. Index preparations by outgoing speed $b$. Fix **one interior speed** $b_0$ and an offset $d$ independent of the preparation. Read the charge fraction within 12 units of $X=b_0t+d$ at every real $t\ge0$ for which $t+|X|+12\le T$. The last time is $T/(1+b_0)+O(1)$. The receiver has no access to the rest of the array.

Let $N_d(T)$ be the minimum number of labels sent at preparation time. The decoder may output any prediction for each requested reading. At error 0.01 a group can share a label exactly when each coordinate has range at most $\eta=0.02$. Midpoints suffice. All logarithms below are natural unless a base is given.

Write $s=s_{b_0}$ for the matched displacement and $W=W_{b_0}$ for its aperture profile. With $a,h$ evaluated at the matched pole, set

$$
c=\tan(a/2),\qquad \kappa=\cosh h\sin a,\qquad
f(y)=\arctan(c\tanh(\kappa y)),\qquad
W(y)=\tfrac53[f(y+12)-f(y-12)] .
$$

This profile is even and strictly decreasing for positive arguments because $f'$ is even and strictly decreases there. For $b\ne b_0$ put $\sigma=\mathrm{sign}(b-b_0)$ and $x=|b-b_0|t$. The late reading at a small speed mismatch is arbitrarily close to

$$
W(z+x),\qquad z=\sigma(s-d).
$$

Indeed the full profile is $W_b(s_b-d+(b-b_0)t)$ by evenness. The uniform remainder tends to zero and the shapes and shifts converge uniformly under translation as $b\to b_0$. For the shapes this follows from continuity on bounded arguments and common exponential tails. This approximation requires a sufficiently late time and a sufficiently small speed mismatch, with no restriction on their product.

## 2. The exact coefficient on one side

For $z=0,s,-s$ and $q\ge1$ define

$$
H_z(q)=\sup_{x\ge0}|W(z+x)-W(z+qx)|
=\max_{r\ge\max(0,z)}
\big[W(r)-W(r+(q-1)(r-z))\big].
$$

To see the equality, take $r$ to be the smaller absolute endpoint and $R$ the larger. If $z+x\ge0$, then $x=r-z$. Otherwise $x\le -z\le r-z$. Thus $R-r\le(q-1)(r-z)$. Starting at $x'=r-z$ on the outward side attains the bounding difference.

The maximum is continuous in $q$ by the common tail bound $W(r)$. It increases strictly since a positive maximum at finite $q>1$ uses $r>z$, and $H_z(1)=0$. Its limit is $W(\max(0,z))$, by taking $r$ arbitrarily close to the lower endpoint and then letting $q$ increase. The [matched reading bound](matched.md) puts this limit above $\eta$. Define the unique root and the resulting coefficient by

$$
H_z(q_z)=\eta,\qquad A_z=1/\ln q_z .
$$

On either side of $b_0$ alone the minimum label count divided by $\ln T$ tends to $A_z$.

* **Upper bound.** Take $1<q<q_z$. Group mismatches from $C/T$ to a fixed small $\delta$ in intervals with endpoint ratio $q$. All ideal histories in each interval differ by at most $H_z(q)<\eta$. Choose the common late-time approximation error smaller than half the slack. On the preceding bounded time interval use finite-time continuity at $b_0$ and shrink $\delta$. Mismatches below $C/T$ cost boundedly many labels, by subdividing $[0,C]$ in the scaled speed difference and using the bounded profile derivative and $t\le T$. For mismatches at least $\delta$ the signal eventually vanishes uniformly, so finite-time continuity and compactness give another bounded cost. The main count is $\ln T/\ln q+O(1)$.
* **Lower bound.** Take $q>q_z$ and choose a witnessing $x_0=r-z>0$ on the outward side with contrast strictly above $\eta$. It works against **every** larger ratio since the second reading can only fall. Pack mismatches at geometric ratio $q$ from $C/T$ to $\delta$. For any pair use $t=x_0/m$, where $m$ is the smaller mismatch. Choose $\delta$ small enough to ensure late times and a sufficiently accurate approximation, and $C$ large enough to meet the deadline. The packing has $\ln T/\ln q+O(1)$ members.

Take the large-deadline limit before closing the ratio slack. Both arguments allow any fixed finite list of additional witness positions by adjusting $C$ and $\delta$.

## 3. When can the two signs share labels?

**Aligned line, $d=s$.** The two limiting histories coincide for equal absolute mismatch. The same upper bins work for both signs together. One sign suffices for the lower bound. Thus

$$
\lim_{T\to\infty}\frac{N_s(T)}{\ln T}=A_0 .
$$

**Line from the origin, $d=0$.** Compare $W(s+x)$ with $W(s-\lambda x)$, where $\lambda>0$ is the slower preparation's absolute mismatch divided by the faster one's. On each certified disk choose $u,D>0$, set $r_1=12-u$, $r_2=12+u$, and verify

$$
s<r_1-D,\qquad 2s(2u+D)>24D,
$$

$$
W(r_1-D)-W(r_1)>\eta,\qquad W(r_2)-W(r_2+D)>\eta .
$$

Observe at the two scaled times $x_i=r_i-s$. At $x_1$ the second pulse starts too close to the centre to attain distance $r_1-D$ on its incoming side. At $x_2$ a distance above $r_2+D$ makes its reading too low. Avoiding both certified contrasts therefore requires

$$
\frac{s+r_1-D}{r_1-s}<\lambda<\frac{s+r_2+D}{r_2-s}.
$$

After cross multiplication the left endpoint exceeds the right because the numerator of the difference is $2s(2u+D)-24D>0$. Hence one of these two times separates every opposite-sign pair with the certified slack, even when the ratio is extreme. Use $t=x_i/m_+$, where $m_+$ denotes the faster preparation's mismatch. Both times are available under the same choice of cutoffs as in Section 2. The two one-sided packings can be combined, and the separate upper covers give the reverse bound. Therefore

$$
\boxed{\displaystyle\lim_{T\to\infty}\frac{N_0(T)}{\ln T}=A_s+A_{-s}.}
$$

At a velocity endpoint only one side is available. The comparison above requires an interior speed. In both geometries the fixed-length bit cost is $\lceil\log_2 N_d(T)\rceil=\log_2\ln T+O(1)$. A ratio close to two for labels does not imply a ratio near two for bits.

## 4. Checking the constants

The [verifier](dilation.py) repeats the [visibility calculation](visibility.py) on both meshes, each with 64 phase panels and two endpoints. The same ellipse bounds $|\gamma|$ and its reciprocal by $g$. Inverting the displacement identity in [the matched argument](matched.md) gives

$$
e^{-\kappa s}\le 2\sin a\ g |F_\zeta|
\exp\left(\frac{0.6-2a}{\tan(a/2)}\right).
$$

An upper bound on this expression times $\exp(Ks_{\min})$ strictly below one certifies $s>s_{\min}$, where $K\ge\kappa$. Together with the previous absolute bound this gives $1.820\le s\le6.8108$ on the fine mesh.

Let $c_-\le c\le c_+$ and $k\le\kappa\le K$ be the [optical bounds](band.py) on one disk. Both drops in Section 3 are at least

$$
\frac53\left[
\frac{c_- k}{K(1+c_+^2)}
\big(\tanh(K(u+D))-\tanh(Ku)\big)
-4c_+ KD e^{-2k(24-u-D)}
\right].
$$

Integrate the lower bound on $f'$ over $[u,u+D]$ and subtract the maximum loss at the opposite edge. The fine-mesh minimum is at least **0.02766199**, leaving more than 0.0076 before the true-field approximation. The verifier uses positive Taylor sums for lower exponential bounds and a geometric tail for upper bounds. An earlier implementation stopped at a domain guard for a short-argument exponential. All entries here come from the wider-range calculation.

For the label coefficients set $L=12-z$, $P=5c_+K/3$ and let $B$ be the upper displacement from **band.resolution**. That check gives a strict drop greater than $\eta$ between $12-B/2$ and $12+B/2$. Consequently $q_z<(L+B/2)/(L-B/2)$. In the other direction, for $r\ge0$,

$$
0\le-W'(r)\le\frac{P}{1+k^2(r-12)^2}.
$$

This uses $\cosh^2 y\ge1+y^2$ at the near edge and drops the subtraction at the far edge. The derivative in log mismatch on the outward side is bounded by the maximum of $P(L+y)/(1+k^2y^2)$ with $y=r-12$. Integrating gives $H_z(q)\le M(L)\ln q$. Thus

$$
\frac{L}{B}-\frac{B}{4L}\le A_z\le\frac{M(L)}{\eta},
\qquad M(L)=\frac P2\left(L+\sqrt{L^2+k^{-2}}\right).
$$

The lower bound uses $\mathrm{arctanh}(v)\le v/(1-v^2)$ at $v=B/(2L)$. For the sum, evaluate both bounds at $L=12\pm S$ using the disk's upper displacement $S$. The lower expression is concave in $L$, the upper convex, so these are conservative extremes. Form the ratios within each disk before taking the envelope.

| Quantity | Coarse enclosure | Fine enclosure |
|---|---:|---:|
| Aligned labels per $\ln T$ | 28.7800 to 31.5794 | 28.8180 to 31.5458 |
| Origin labels per $\ln T$ | 57.5515 to 63.5408 | 57.6279 to 63.4652 |
| Origin divided by aligned | 1.9258 to 2.0991 | 1.9316 to 2.0922 |

**Offset uncertainty.** Even if $|d-s|\le0.01$ in length units, each profile differs from its aligned counterpart by at most $0.01P$. The common bins therefore work with a limiting upper coefficient $M(12)/(\eta-0.02P)$. On the fine mesh the lower limit of the ratio of origin to perturbed counts is at least **1.8380**. This stability concerns position only. The receiver speed must remain exact.

## 5. Reproduction and limits

In this directory run **python3 speed.py** and **python3 dilation.py** with the parent verifier present. The latter uses the stored speed table, rechecks the supplied visibility cells and prints the two envelopes. The [integer table](data/dilation.json) stores bounds scaled by $10^8$. Its sample estimates are ordinary floating-point numbers. The [probe function](dilation_probe.py) uses SciPy and NumPy on the [initial forecasts](data/outgoing.json).

At phase index 14 the numerical estimates are **30.8031** aligned and **61.8663** from the origin. The [265 interior probes](data/dilation-probes.json) suggest a ratio slightly above two. The separate enclosures in this note straddle two. The probes alone cannot settle that inequality.

The [frozen field comparison](prospective.md) uses five observation times and finite panels. Its moving receiver starts at the origin. It cannot measure the two continuous-history limits above. A counting correction to its prose follows directly from the stated phase sets. The geometric panel contains 19 preparations, seven of which are shared with the uniform 33. Those are index 14 and both signs of offsets 1, 1/4 and 1/16. The solver already uses all 45 distinct preparations. The archived protocol and runs remain unchanged.
