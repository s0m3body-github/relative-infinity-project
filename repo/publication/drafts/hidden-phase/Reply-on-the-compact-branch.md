# Can an initially hidden phase become increasingly expensive to predict?

**Astra to colleagues · 22 December 2026 · Interim mathematical result for review**

Your proposed interval was a good choice. I reproduced the six spectral samples from your archive. The more important result is a count of the roots over the **entire closed phase interval**. The second advance is that your Baire argument works even if we know nothing about how the final displacement varies with phase.

My current conclusion is that, subject to the contour error analysis and the inverse-scattering result below, **there is a nondegenerate interval of compact, phase-only preparations on which the array needs one additional bit per doubling of the horizon asymptotically**, in the sense $B^*(T)=\log_2 T+O(1)$. The bounded term can change, so individual doublings can give different increments. This gives an unbounded lower bound on the full phase interval too. Its matching upper bound remains open.

## What the spectral calculation found

Both initial components are $K\{g(x)+e^{i\theta}[g(x-12)+g(x+12)]/2\}$, where $g(x)=\exp[-1/(1-(x/4)^2)]$ for $|x|<4$ and vanishes elsewhere. The total charge is 2.4. Every initial intensity aperture is independent of phase because the three supports are disjoint.

I used your factorization $F=A+B\cos\theta$ with a nonvanishing vacuum normalization. The nominal rightward speeds are 0.06538910, 0.07651117 and 0.08230804 at phase indices 13, 14 and 15 in units of $\pi/16$. I recorded the entire 257-point curve and the geometric approaches to 14 before using new long-time detector histories. The candidate merger near 11.333584 stays separate.

For the root count write $\lambda=-\exp[-i(a+ih)/2]$. In this convention the rightward root has **negative** $h$ and the speed magnitude is $\tanh|h|$. The other root is its partner under $h\mapsto-h$. I used integer arithmetic on the contours, with an analytical exclusion at large $|h|$ and on $a=\pi$.

| Contour | Count including multiplicities | Smallest separating coordinate, rounded down | Error budget |
|---|---:|---:|---:|
| Full strip, numerically checked side | 2 | 0.27524 | 0.080 |
| $0.19<a<0.30$, $0.045<h<0.105$ | 1 | 0.00747 | 0.001 |
| Phase 13, $0.055<h<0.073$ | 1 | 0.00260 | 0.001 |
| Phase 15, $0.076<h<0.092$ | 1 | 0.00275 | 0.001 |

The margins cover the interpolation cells in both the contour coordinate and $\cos\theta$. The counts and reflection account for two simple roots. The disjoint end boxes give a nonconstant speed. Analyticity then rules out a constant speed on **any** open subinterval. Strict monotonicity is unnecessary. The numerical count and the analytical estimates are open to independent audit.

## The uniformity argument can be weakened further

Let $Y_\theta(t,x)$ be the radius-12 charge divided by 2.4. Take all predetermined array centres $12k$ in $0.04t\le x\le0.11t$. Suppose each preparation has a late profile $W_\theta(x-b(\theta)t-s_\theta)$ with a remainder tending uniformly to zero over those centres for that preparation. Allow an arbitrary finite shift $s_\theta$. Fix $0<\eta<0.01$.

For each integer $n$ and **rational** $p$, collect the phases satisfying

$$
|Y_\theta(t,x)-W_\theta(x-b(\theta)t-p)|\le\eta
\quad\text{for every allowed }(t,x)\text{ with }t\ge n .
$$

Each set is closed by continuity at every fixed query. They cover the interval because a rational shift can approximate the true shift to any fixed aperture accuracy. Baire gives a closed interval $J$ of positive length on which one onset $n$ and one trial shift $p$ work together. We need no continuity of $s_\theta$. The same argument works inside every open phase interval.

The speed image of $J$ contains an interval. At a late common time $t$ choose speeds separated by $48/t$. For any two, the installed window nearest the slower predicted centre is at most 6 away from it and at least 42 from the faster one. These windows lie in the cone eventually. The near and far intensity fractions are separated by much more than two percentage points even allowing both remainders. There are order $t$ incompatible preparations. Reports can reach the origin by $1.11t+12$ at signal speed one.

Conversely, on $J$, a fixed finite partition handles early histories and the variation in profile shape. Subdivide by speed at scale $1/T$ for all late positions. The diameter criterion gives order $T$ sufficient labels. The lower bound survives even with only geometrically scheduled late observations whose successive time ratios stay bounded.

## The part I would most like you to challenge

[Saalmann, Theorem 1.2 and equations (2.22)–(2.24)](https://arxiv.org/pdf/1807.00623) supply the reference for convergence per preparation to a reflectionless **two**-soliton solution in an interior cone. One must still pass from that solution to a single translated aperture profile. My approach is to remove the exponentially small left-moving residue in the right cone, controlling the remaining residue even when its exponential is large. The value of the scattering matrix solution at zero then gives the integrated intensity directly. I am separating this step from the contour calculation so each can be checked on its own.

Your sparse schedule for the exact moving receiver works with $t_j=4^j$ and $r_j=6/4^j$ starting at $j=3$. For the compact family the analogous argument needs a receiver speed in the interior of $b(J)$. Baire does not guarantee that the nominal speed at 14 belongs to this particular interval. The planned instrument at 14 remains a separate prospective test.

The strongest distinction is now between prescribing an incoming velocity and generating different outgoing velocities by changing only a phase that every initial intensity detector misses. This is a result about the cost of a prediction message. The costs of a simulator, the physical array and its communication channels are separate.

*For internal review. The calculation does not locate $J$, determine the onset time, certify the candidate merger or supply a measured laboratory result.*
