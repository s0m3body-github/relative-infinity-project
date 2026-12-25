# Which preparation grid should a coherent receiver use?

**Mathematical manuscript supplement · 25 December 2026 UTC** · [Assumptions](receiver-paper.md) · [Frozen tests](grid-forecast.md) · [Evidence](grid_results.json)

## A one-copy guarantee

In the ideal receiver the difference from a common calibration, divided by $2\lambda Jt$, tends to $z=(-ph,p^2)$ at release, with $h^2=p(1-p)$. Use both signs at each interior occupation. Uniform occupation spacing has [exact minimum maximum-norm gap](resolution-review.md) $\sqrt{M-1}/M^2$. The loss near zero reflects the chosen preparations.

Set $p_j=(j/M)^{2/3}$ so $\|z_j\|_2=j/M$. The reverse triangle inequality and $\|x\|_2\le\sqrt2\|x\|_\infty$ give a gap of at least $1/(\sqrt2M)$ between distinct radii. For the two signs at the same radius the horizontal gap is $2(j/M)\sqrt{1-p_j}$. Concavity gives $1-p_j\ge2(1-j/M)/3$. For $1\le j<M$, $j^2(M-j)\ge M-1$, so this pair clears the same bound. Any grid of this type has a minimum gap at most the length of one branch divided by $M$. The change improves the rate to order $1/M$.

**Sharper design after the forecast.** A separate Codex derivation identifies $p_j=\sqrt{j/M}$ as an even simpler guarantee of $1/M$ by vertical spacing and the conjugate gap. Its [equal-chord argument](grid-review.md) gives the candidate optimum $7\sqrt7/(16M)-O(M^{-3})$ and a different optimization with unknown continuous positive gain. The proof uses the maximum norm, both signs, a common gain for the calibrated problem and variable gain across competing hypotheses for the interval problem. It is a proposed proof for specialist review. Only the radius and original uniform designs have the finite-time single-copy comparison below. No optimality claim for the tested radius choice.

## Two copies and a positive unknown coupling

The swap sends $(p,h)$ to $(1-p,-h)$. In the coherent receiver the scaled slope difference is $(-h,2p-1)$. Doubling its first coordinate gives a unit circle. For known nonzero signed current, define $D=(2\operatorname{Re}\Delta Z,\operatorname{Im}\Delta Z)/(2Jt)$ with original minus swapped record. In the limit
$$
\lambda=\|D\|_2,\qquad p=(1+D_y/\lambda)/2,\qquad h=-D_x/(2\lambda).
$$
This includes $p=0,1$. At zero gain or current the direction is unavailable. If the sign of the coupling is unrestricted, the difference alone admits an antipodal ambiguity. The two full records can contain further information. Unknown current magnitude confounds the coupling.

The shortest arc among $2M$ points on a circle spans at most $\pi/M$. Thus the greatest attainable minimum Euclidean chord in these coordinates is $2\lambda\sin(\pi/(2M))$, attained by uniform angle. That optimum concerns the processed Euclidean receiver. Per-coordinate errors in four raw observations define another metric. With raw error $e$ per quadrature per copy the vector perturbation is at most $\delta=\sqrt5 e/|Jt|$. Its norm changes by at most $\delta$. Normalizing vectors can change each recovered state coordinate by at most $\delta/\|D_{\rm centre}\|_2$ if $\delta<\|D_{\rm centre}\|_2$. Add finite-time bias and calibration error separately. The bound explains why shortening the sample time can make inversion worse.

## Numerical challenge

The [two solvers](grid.py) tested both rotation signs at times $1/256,1/128,1/64$. Fourier 64 with 16 steps was the centre, with three additional solutions including [a separately implemented stencil](grid_fd.py). The following values use $+\pi/24$ at the first time and $\lambda=1/3$. The single-copy column divides a lower estimate for the new raw gap by an upper estimate for the old gap.

| Number of preparations | Conservative ratio | Minimum raw radius-grid gap | Minimum raw gap for two angle-grid copies |
|---:|---:|---:|---:|
| 16 | 2.2928 | 0.0000867563 | 0.0001684433 |
| 32 | 2.9984 | 0.0000415400 | 0.0000792674 |
| 64 | 4.2460 | 0.0000211476 | 0.0000364546 |
| 128 | 5.8646 | 0.0000104122 | 0.0000177639 |

The original uniform-occupation minimum for 128 labels was 0.00000177542, below twice the allowed raw error of a millionth. The radius design crossed the threshold at the same time and pulse. The old grid also resolved at the later sample $1/128$. Each comparison uses points from a common nested library.

Across the positive settings, the first-time two-copy noiseless estimates had maximum absolute errors below 0.00147 in coupling, 0.00180 in occupation and 0.00405 in signed $h$. Both signs passed the registered decisions, including abstention at zero coupling. At time $1/64$ the upper tested coupling gives an $h$ error around 0.01617. A larger raw gap and a more accurate leading-order inverse are different goals. This experiment used known simulation inputs for scoring. The [earlier blind test](active-findings.md) had a different receiver and scoring task.

## What changes with an oscillator

The coherent observer receives interference between components. The original oscillator instead couples to a sum of within-component bilinears. The latter is exactly invariant to the phase sign even with a swapped copy. Neither the circular reconstruction nor the spacing theorem can license a sign prediction on that instrument. [New physical receiver comparison](closed-record.md)
