# A pair can share a prediction even when the family saves no labels

*Companion to [the two-interval covering theorem](offsets.md) · [Rational replay](one_unit.py) · [Witnesses and bounds](data/one-unit.json)*

Take the receiver one model length behind its matched centre. Fix any exact interior speed from the certified interval. For a one-percentage-point error, the limiting templates satisfy two strict inequalities.

1. For a slower-to-faster mismatch ratio of $13/11$, the maximum reading difference is **at most 0.018639594**, below the compatibility threshold of 0.02.
2. The width of the compatible log-ratio interval is **at least 0.000593520 smaller** than the shorter same-side capacity on the fine spectral mesh.

Together these imply that some opposite departures can share a prediction, while separate encoding achieves the optimal leading label count for the whole family. Under the [uniform aperture assumptions](uniform.md) that count is $(1/U+1/V)\ln T+o(\ln T)$ with $U,V$ as in [Section 1](offsets.md#1-from-the-receiver-to-two-intervals). The statement also holds one unit ahead, with the directions exchanged.

The strict margin in the first test persists for sufficiently small actual speed mismatches of this ratio. On a fixed early interval use continuity at the matched preparation. Thereafter use uniform approximation by the templates. This does not provide a numerical onset or an equality of finite-deadline counts.

## 1. One common ratio

Write $c=\tan(a/2)$ and use $W$ from the [profile formula](dilation.md). The [spectral boxes](matched.md) imply $c<0.127$ and $0.235<\kappa<0.253$. For $v\ge0$,

$$
0\le -W'(v)\le P\,\mathrm{sech}^2(0.235|v-12|),
\qquad P=\tfrac53(0.127)(0.253).
$$

Indeed the near edge derivative bounds the difference of the two edge derivatives. Take $x$ equal to the faster mismatch times laboratory time, $\lambda=13/11$, and distances $r=1+x$, $R=|1-\lambda x|$. The reverse triangle inequality gives $|r-R|\le |2-(\lambda-1)x|$.

On each of the 2,048 cells $[l,u]$ of width $1/64$ in $[0,32]$, both distances lie in

$$
[A,B]=[\min(1+l,\max(0,\lambda l-1)),\ \max(1+u,\lambda u-1)] .
$$

Set $t=0.235\max(0,12-B,A-12)$. Bound the difference by $P$ times the maximum endpoint width, divided by $(1+t^2/2+t^4/24+t^6/720)^2$. This uses the positive series for $\cosh$. For $x\ge32$ both distances exceed or equal 33. The profile is then at most $(10/3)(0.127)\exp(-2(0.235)21)$ by the arctangent Lipschitz bound and the hyperbolic tangent tail. The largest bound occurs on cell 493, numbering from zero.

## 2. Two readings limit every possible ratio

For each disk choose four distances $r<p<12<R<B$ with

$$
W(r)-W(p)>0.02,\qquad W(R)-W(B)>0.02 .
$$

Testing the first pulse at $x=p-1$ and $x=R-1$ shows that every compatible ratio satisfies

$$
L=\frac{r+1}{p-1}<\lambda<\frac{B+1}{R-1}=H .
$$

For the first test the other distance must exceed $r>1$ and hence must have passed the centre. The second distance must be smaller than $B$. Each witness is chosen by a numerical search. The verifier uses only the stored integer distances, in units of $10^{-4}$, and rational inequalities.

Specifically, let $c_-,c_+$ and $k,K$ enclose $c,\kappa$. For either pair $v<w$ above let $a_0,b_0$ be the smaller and larger distances of the two arguments from 12. The drop is bounded below by

$$
\frac53\left[
\frac{c_- k}{K(1+c_+^2)}
\big(\tanh(Kb_0)-\tanh(Ka_0)\big)
-4c_+K(w-v)e^{-2k(12+v)}
\right].
$$

This integrates the near edge derivative and subtracts an upper bound on the loss at the opposite edge. The rational exponential estimates are those of the [two-position calculation](dilation.md#4-checking-the-constants).

Set $t=H/L>1$. The cross width $2h$ is at most $\ln t\le(t-1/t)/2$. The [log derivative bound](dilation.md#4-checking-the-constants) gives

$$
V\ge \frac{0.02}{M},\qquad
M=\frac{5c_+K}{6}\left(13+\sqrt{169+k^{-2}}\right).
$$

Compare these two bounds **on the same disk** before taking the minimum. The independent extrema of the two columns would lose the conclusion.

| Mesh | Smallest certified profile drop | Minimum lower bound on $V-2h$ |
|---|---:|---:|
| Coarse | 0.020000003 | 0.000359068 |
| Fine | 0.020000016 | 0.000593520 |

The [verifier](one_unit.py) uses the 64 continuous panels and two endpoints on both meshes. Run **python3 speed.py** first to regenerate the spectral transfers, then **python3 one_unit.py** to check all 132 rows. Bounds in [the table](data/one-unit.json) use a scale of $10^9$ except the four stored distances. This check is conditional on the spectral input and the analytical argument linking the profiles to field measurements.
