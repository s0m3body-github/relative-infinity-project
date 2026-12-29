# What can a finite instrument resolve?

[Overview](README.md) · [Transmission proof](proof.md) · [Plan for four readings](design.md) · [All timing certificates](pulsedesign.json)

## Four well-chosen measurements

Suppose a transmitting path has a fixed but unknown persistence $z$ in $[1/4,1]$. At every step it keeps a private fair sign with probability $z$ and draws another fair sign otherwise. This also allows an independent exponential memory attenuation if the floor applies to the **product** of the two retentions. Interventions do not change the path. Conditional on $z$, two launch-times-switch marks have mean product $z^k$ at a separation of $k$ ticks. A blocked path has product mean zero. Thus, for a positive population measure $\mu$ of mass $T\le1$,

$$
 m_k=\int z^k\,d\mu(z),\qquad m_0=T .
$$

An instrument can return four distinct positive-delay means through tick twelve. Each has an unknown absolute error at most $0.001$, simultaneously. Each mean costs one setting regardless of delay. Decide the initial transmitting fraction with minimum worst-case absolute error. This population class allows arbitrarily many rates. The [six-state theorem](proof.md) uses a different hypothesis.

| Delays in ticks | Certified lower error | Certified upper error |
|---|---:|---:|
| 1, 2, 3, 4 | 0.08424128 | 0.08424134 |
| 1, 2, 4, 8 | 0.07244429 | 0.07244444 |
| **1, 2, 3, 7** | **0.06965490** | **0.06965500** |
| 1, 2, 3, 6 | 0.06986099 | 0.06986107 |
| All twelve | 0.06872416 | 0.06872421 |

The upper bound for **1, 2, 3, 7** is below the smallest rival lower bound. This certifies a unique optimum among all 495 fixed schedules, allowing **any decoder**. The first three measurements constrain short-lived paths. A later one helps separate the slower ones. The error bars in this table bracket a worst-case design risk. They have no sampling confidence interpretation. Allowing extra observations cannot hurt when we may ignore them.

### Two checks for every entry

1. **Construct two possible worlds.** Choose nonnegative measures $\mu,\nu$, each of mass at most one. Give the leftover probability to blocked paths. Require every measured moment to differ by at most $2\eta$. The midpoint record can then come from either world, so every decoder errs by at least $|T_\mu-T_\nu|/2$ on one of them. A linear program on 2,049 equally spaced rates supplies candidates. Scale them down if needed, then verify every mass, support and moment inequality with rational arithmetic.
2. **Construct an instrument reading.** For weights $w_k$ put $p(z)=\sum w_k z^k$. Enclose the range of $1-p$ on the whole interval and include zero for blocked paths. If this gives $[l,h]$, use $(l+h)/2+\sum w_k\widehat m_k$, clipped to $[0,1]$. The error is at most $(h-l)/2+\eta\sum|w_k|$. We take candidate weights from numerical dual variables. We independently enclose the polynomial with exact rational Bernstein coefficients, using their convex hull and midpoint subdivision. A grid maximum alone would be insufficient.

The [machine-readable record](pulsedesign.json) gives the coefficients, offset and two adversarial populations as fractions for every schedule. The [verifier](design.py) can check them without trusting a solver tolerance. The largest unresolved error interval had width below $0.00000154$. A useful single-delay control at floor $a$ and delay $k$ is $\min(1/2,(1-a^k)/2+\eta)$. Put unit mass at $a$ versus mass $\max(0,a^k-2\eta)$ at one, and choose the better of the unit-weight centered estimator and a constant half.

The apparatus has no adaptive timing here. A fixed number of physical trials, latency charges, or a probabilistic error model change the design question. Estimating a product to three decimal places may be the largest cost.

## Why accurate delay measurements can be hard

First use every delay $1,\ldots,L$ in the same positive mixture model with $0<a<1$. Write $C_L$ for the Chebyshev polynomial of the first kind and set

$$
 q(z)=\frac{C_L((1+a-2z)/(1-a))}{C_L((1+a)/(1-a))},
 \quad \delta_L=\frac1{C_L((1+a)/(1-a))}.
$$

Since $q(0)=1$, the polynomial $1-q(z)=\sum_{k=1}^L w_k z^k$ requires only positive moments. On the rate interval $|q|\le\delta_L$, so its integrated estimate has error at most $\delta_L T$. If two populations agree on these exact moments and their masses have positive sum,

$$
 \frac{|T-T'|}{T+T'} \le \delta_L.
$$

**Sharpness.** Use the $L+1$ points $z_i=(1+a-(1-a)\cos(\pi i/L))/2$. The weights $\lambda_i=\prod_{j\ne i}z_j/(z_j-z_i)$ interpolate at zero. They sum to one, alternate in sign starting positive and annihilate powers one through L. Interpolating $q$ gives $1=\delta_L\sum|\lambda_i|$. Split the signed measure at these points into positive and negative parts, normalizing both by the positive mass. These two physically permitted mixtures have the same observed products and attain the bound. This concerns the products alone. Additional records and interventions need their own analysis. Polynomial estimators and moment matching have broad precedents, for instance [Wu and Yang on unseen species](https://arxiv.org/abs/1504.01227).

With absolute error $\eta$ per moment, the same estimator has the conservative error bound $\delta_L+\eta\sum|w_k|$. At $a=1/4,\eta=0.001$, degree four gives 0.08965 or less. Degree twelve has relative ambiguity just $0.000003764$ or less on exact moments, yet the error bound before clipping exceeds 287. Indeed adverse signed errors at zero mass can saturate the output after clipping. At each of 32 floors $i/33$, a shorter degree minimized this particular budget for all three positive error levels tested. The optimized designs above price the noise during the choice of weights.

## Even one weakly persistent sign can be costly

Now identify one of two equally likely devices. A private fair sign is kept with probability $q$ and drawn afresh otherwise. One device outputs this sign times the switch sign. The other additionally multiplies by the launch sign. Remove the known switch sign after each action. The first corrected sign is fair in both worlds.

Whenever the launch changes, agreement with the previous corrected sign has probability $(1+q)/2$ on the first and $(1-q)/2$ on the second. Sign increments are independent since each transition has this same conditional agreement probability for either previous sign. Keeping the launch fixed gives the same increment law under both hypotheses, which one can simulate with a common independent coin. Thus alternating dominates adaptive probing for the clean record. A majority of agreements is optimal. A tie carries equal likelihood. An additional independent error on reading each stored comparison bit replaces $q$ by $b=qr$ for this specific comparator, where $r=1-2p_{\rm flip}$. We claim no optimality across other damaged instruments.

| Effective persistence $b$ | 1 | 1/2 | 1/4 | 1/8 | 1/16 | 1/32 | 1/64 | 1/128 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Comparisons for at least 95% correct | 1 | 9 | 43 | 173 | 691 | 2,769 | 11,081 | 44,327 |

These are equal-prior decision accuracies. Add one observation to start. At $b=0$ no number suffices. For odd lengths the increment in twice the success probability from $2k-1$ to $2k+1$ is $b\binom{2k}{k}((1-b^2)/4)^k$ by expanding the two binomial tails. The first advantage over chance at length one is $b/2$. Even lengths tie the previous odd length. [Exact arithmetic](persistence.py) verifies both sides of each threshold and checks 210 short adaptive comparisons against direct binomial sums. Cost grows as $\Theta(b^{-2})$ near zero. Hoeffding bounds the majority error by $\exp(-nb^2/2)$, and Pinsker bounds total variation by $\sqrt{nb\ln((1+b)/(1-b))/2}$, which must reach 0.9.

For $2k+1$ comparisons a device fed the agreement bits can count successes up to $k+1$ in $k+2$ states with the time index supplied. These states are necessary for exact majority on all strings. After $k+1$ bits each count from zero to $k+1$ can be separated from the next by a common continuation of length $k$. Charge the previous sign and timing mechanism separately. Neither tally nor frequency comparison discriminates a stored source from an open one with identical record laws.
