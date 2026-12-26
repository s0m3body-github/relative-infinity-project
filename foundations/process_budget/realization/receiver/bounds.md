# Distinguishing a failed instrument from a physical limit

[Study](README.md) · [Earlier no-go arguments](../finite.md) · [Search and witnesses](fit.py) · [Price cross-check](price.py) · [Interpolation check](between.py)

## What is minimized?

The unknown phase belongs to an explicitly declared set. The only phase input is $N$ bosons in one orbital. For each phase one normalized position distribution must reproduce all target mean readings to within 0.01. No rejected outcomes, phase oracle or extra sample. Optimize the number of input particles. The [local apparatus](dynamics.md) pays for a cursor, blanks, timing and gates separately.

Use the five nonzero right-side membership patterns at $18,30,42,54,66$ and the zero pattern, as in the original [five-phase proof](../finite.md#five-rows-all-allowed-position-measurements). Denote the patterns by $F_{lj}$. Boundary membership is a convex mixture. Reflection averaging suffices for symmetric targets. Divide by $r=1,2$ for the number of sides. For a slightly asymmetric numerical table the same averaging gives a necessary condition on the averages of paired targets. The observed asymmetry below $2\times10^{-16}$ is negligible relative to the strict gaps. The constructions were checked on the actual two signs.

## A small search with a bound on every discarded occupation

Rotate the orbital basis to $\theta_0=14\pi/16$, put $z=e^{i(\theta-\theta_0)}$, and write

$$
v_k=\sqrt{\binom Nk}\left(\frac{2+z}{3}\right)^{N-k}
             \left(\frac{\sqrt2(z-1)}{3}\right)^k .
$$

Write $x$ for occupations $0,\ldots,m-1$ and $l=1-\|x\|^2$. The numerical conic search uses a small $m$. In the construction take five positive effects $A_l$ on this subspace with sum bounded by identity, placing the entire complement at zero. The predicted means are $\sum_l F_{lj}x^\dagger A_l x/r$. The explicit isometry needs orthogonal output rails for the discarded directions. It does not discard trials.

For the obstruction, give the opponent all $N+1$ occupations and arbitrary processing. Every position effect compresses to a positive matrix on the retained subspace. Given signed weights $d_{ij}$ for phase $i$ and window $j$, require a Hermitian price $H$ with

$$
H\succeq 0,\qquad
H\succeq\sum_i x_i x_i^\dagger\sum_j d_{ij}F_{lj}/r
\quad\text{for each }l .
$$

Multiplying by the compressed effects and summing bounds the compressed score by $\operatorname{tr}H$. [The first checker](fit.py) charges $2\sqrt{l_i}$ per reading to replace $x_i$ by $v_i$. A sharper check uses the two eigenvalues of $v_iv_i^\dagger-x_ix_i^\dagger$, with the second vector padded by zeros. The trace is $l_i$, and the product on their span is $-l_i(1-l_i)$. Thus for any effect the absolute error is at most

$$
b_i=\tfrac12\left(l_i+\sqrt{4l_i-3l_i^2}\right).
$$

For target tables $Y^g$, one common apparatus has worst error at least

$$
\frac{\sum_{ij}\max_g(d_{ij}Y^g_{ij})-\operatorname{tr}H-\sum_{ij}|d_{ij}|b_i}
     {\sum_{ij}|d_{ij}|}.
$$

The maximum can be chosen independently at each coordinate since every table must pass. Partial trace simulates fewer copies. A strict exclusion at $N-1$ therefore covers every smaller preparation. The [second calculation](price.py) reconstructs all occupation amplitudes by a recurrence, sums the tail explicitly, and checks leading principal determinants with complex balls. Both calculations share the same integer price and witness files.

| Task | Excluded $N$ | Retained dimension in exclusion | Bound on 60 and 90 together | Bound on 120 alone | Constructed $N$ |
|---|---:|---:|---:|---:|---:|
| Right | 18 | 6 | 0.01011135 | 0.01011124 | 19 |
| Both | 35 | 8 | 0.01001338 | 0.01001324 | 36 |

Bounds rounded down. On the two-sided task the first method gave only 0.010000677. The strict improvement matters for uncertainty. The 120 grid never entered the search. These are 17-phase exclusions and so hold for any expanded set containing those 17 preparations. The two collective upper witnesses use just the first six occupations plus the origin outcome. [Their checks](check.json) passed all 33 phase inputs on both comparison grids.

The count-only searches [retain the binomial support bound](../finite.md#restricting-the-readout). Given the sampled integer $k$ a kernel chooses one of five positions or zero. A signed linear functional is maximized at a deterministic choice for each $k$. The verified primal kernel and the separating weights at one smaller number of particles are in [fits.json](fits.json), in units of $10^{-13}$. Semiconductor, optical or other implementation costs do not enter these optimizations.

## Can this reach every phase?

**Conditional result, still missing a classical error certificate.** Consider just these fixed windows at 600. Suppose each true classical mean $Y$ lies within $e$ of its 90-point grid target at all 33 phase knots. Also suppose $\sup_I|Y^{(4)}|\le100000$ with the phase measured in radians. The first premise concerns numerical propagation error. The second concerns variation with preparation. Neither follows from comparing grids.

For a fixed receiver effect, $p(\theta)=v^\dagger E v$. In the **original** orbital coordinates the generator is the outer population. Subtract its mean and write $\mu_j$ for central moments of the binomial law with parameter $1/3$. Subtract $I/2$ from $E$ without changing derivatives. Its norm is then at most $1/2$. Apply the fourth product rule and Cauchy–Schwarz to obtain

$$
\sup |p^{(4)}|\le \sqrt{\mu_8}+4\sqrt{\mu_2\mu_6}+3\mu_4 .
$$

This gives 598.45 and 2183.91 rounded up for 19 and 36 particles. The original, preparation-independent map still has this bound after internal processing.

On each of the 32 phase intervals use four consecutive knots with indices $0,1,2,3$ in local coordinates. Interpolate the **signed difference** between the receiver and the numerical target. Each coefficient of the cubic in a Bernstein basis on the chosen interval is a linear combination of the four errors. Bound its magnitude by that of the nominal coefficient plus $e$ times the sum of absolute weights. Two midpoint subdivisions reduce slack. Positivity and partition of unity of the Bernstein basis bound the full cubic.

The interpolation remainder for the difference costs at most

$$
\frac{(\pi/256)^4}{24}\left(100000+\sup |p^{(4)}|\right)
$$

since $u(u-1)(u-2)(u-3)=(u^2-3u+1)^2-1$ has magnitude at most one on $[0,3]$. Add the exact clock tail separately. This treats the ideal effect and the finite clock, keeping the floating implementation check separate.

| Assumed classical knot error | Right upper error | Both upper error | Particle minima implied under both premises |
|---|---:|---:|---|
| 0.000060 | 0.009463 | 0.009405 | 19 on right, at most 36 on both |
| 0.000010 | 0.009406 | 0.009343 | 19 on right, 36 on both |

Upper errors rounded up. At the larger uncertainty the price for 35 no longer proves exclusion. A loose control with $e=0.001$ and fourth derivative bound $10^6$ pushes both certificates above 0.011. This says the proof is inconclusive there. The largest sampled fourth difference divided by the fourth power of the phase step is about 2676.5. A finite difference is not an upper bound on a derivative.

This reduction gives a concrete next target for validated propagation. It does not require estimating unsampled phase-dependent trajectories through further fitting. It also says nothing about a single device working at other times or simulating a complete field history.
