# Does the guarantee hold on the history that matters?

[Overview](README.md) · [Registered error test](errors.md) · [Circuit and bounds](risk.py) · [Returned data](countingrisk.json)

Allow a probability $\epsilon$ of missing the count tolerance b. Keep exact restoration of the intended pairs on every basis word, including failed counts. Keep all trials. Use the same single-use, isolated-partner [polynomial](bound.md) and even n. Three error conventions have different consequences.

## A meter can get better by doing less

**Average over uniform words.** Output $n/2$ without any contacts. The coherent return J is one, the report contains zero information, and the worst failure is one. The average failure is
$$
2^{1-n}\sum_{k=0}^{n/2-b-1}\binom nk.
$$
For $n=1024,b=128$ this is about $6.82\times 10^{-16}$. An extreme-word test rejects this device immediately.

**Per word.** Cover all counts with $g=\lceil (n+1)/(2b+1)\rceil$ reports. Put the first center at b, advance by $2b+1$ and pull the last center back to $n-b$ if necessary. A uniform blind choice covers each weight with probability at least $1/g$. Choose this option before the trial with probability
$$
t=\min(1,\epsilon/(1-1/g))
$$
and otherwise run the [exact ball meter](blocks.md). This requires a private selector, g-way report preparation, both physical routes and retention of their consequences. The observer never sees the word. The maximum failure is $t(1-1/g)$ and the coherent return is $t+(1-t)J_{\rm ball}$. Even a small fixed per-word allowance thus defeats the strict exponential ceiling. On the blind route the meter acquires no evidence.

At $n=1024,b=128$, the following compare achieved J with upper bounds. The upper bounds for nonzero error are conservative numerical evaluations of the analytic inequalities below. The gap is open.

| Maximum error probability per word | Achieved J | Upper estimate for the optimum, rounded up |
|---:|---:|---:|
| 0 | $8.80\times10^{-143}$ | $2^{-466}$ by the strict proof |
| $10^{-9}$ | $1.33\times10^{-9}$ | 0.01381 |
| $10^{-4}$ | 0.00013333 | 0.15218 |
| 0.01 | 0.01333333 | 0.35288 |
| 0.10 | 0.13333333 | 0.61749 |
| 0.75 | 1 | 1 |

**Zero failure** is stronger than both earlier tests. The proof using exact zeros applies only there. Allowing even a small error in the basis signal itself is another physical problem.

## The biased input test

Represent the final readout by an isometry to orthogonal report sectors. For $z\in[-1,1]$ the polynomial $F(z)$ is the mean of the unit meter vectors under independent flips with probability $(1-z)/2$. The actual mixed meter is $\rho_z=\mathbb E_z |m_x\rangle\langle m_x|$. It satisfies
$$
\rho_z\succeq |F(z)\rangle\langle F(z)|
$$
by positivity of covariance. In particular any projection of the mean has squared norm bounded by the probability of that event. This distinction between a vector mean and a physical mixture is essential.

Choose $2b/n<a<1$. For $z\ge a$ an answer at or above half is wrong unless the count reaches $n/2-b$. The latter probability is at most $\tau=\exp[-n(a-2b/n)^2/2]$. To see this, the log moment generating function of a centered Bernoulli has second derivative at most $1/4$ under every tilt. Bound it by $t^2/8$, multiply n such bounds and minimize the exponential Markov bound. Hence the high-report part of $F(z)$ has norm at most $\sqrt e$ on $[a,1]$, with $e=\epsilon+(1-\epsilon)\tau$. The low-report part has the same bound on the reflected interval.

### First estimate from a cut in the disk

Throughout the unit disk the vector polynomial is bounded by one, by the maximum principle applied to scalar projections. Cut the disk along $[a,1)$ and put
$$
w=\sqrt{\frac{a-z}{1-az}}.
$$
The domain becomes the right half of the unit disk. The diameter represents the two sides of the cut, and z = 0 goes to $\sqrt a$. The harmonic function equal to one on the diameter and zero on the curved boundary is
$$
1-\frac2\pi\arg\frac{1+iw}{1-iw}.
$$
The fraction maps the half disk into the first quadrant. Apply the maximum principle to the log modulus of each scalar projection of the high-report amplitude, with boundary bounds $\log(\sqrt e)$ and zero. The two boundary corners can be omitted by taking limits, or adding arbitrarily small positive logarithmic barriers there to the majorant. At zero, take the direction of the high component itself and then repeat for the complementary component. This gives
$$
J\le 2 e^{\,\omega(a)},\qquad \omega(a)=1-\tfrac4\pi\arctan\sqrt a,
$$
where e in the power is the failure bound defined above. For $b=n/8$, choose any fixed $a>1/4$ below one. **Any per-word failure budget tending to zero forces J to zero.** A constant positive budget gives a positive lower bound by the blind mixture.

### Second estimate from a single bias

Write $v=F(0), w=F(z)$ for real z strictly inside the disk. In the [ordered reflection representation](../imprint/sequence-results.md) the two paths take steps $Q_j$ and $Q_j+z(I-Q_j)$ respectively. Their inner product changes by the inner product of their two discarded components with a minus sign. Those components' summed squared norms are $1-J$ and $(1-\|w\|^2)/(1-z^2)$. Cauchy–Schwarz gives
$$
|1-\langle v,w\rangle|^2\le
\frac{(1-J)(1-\|w\|^2)}{1-z^2}.
$$
The same argument covers complex z using $|z|^2$. Expanding the squared distance and completing the square in $\sqrt{1-\|w\|^2}$ gives
$$
\|v-w\|\le\frac{|z|}{\sqrt{1-|z|^2}}\sqrt{1-J}.
$$
One of the two report components of v has norm at least $\sqrt{J/2}$. Test that one at its adverse bias $z=a$ or $-a$. Thus
$$
\sqrt{J/2}\le\sqrt e+\frac{a}{\sqrt{1-a^2}}\sqrt{1-J}.
$$
The implementation solves this scalar inequality and takes the smaller of the two estimates over 511 admissible a values. Every point supplies an upper bound. The search need not find the best a to be valid.

## When can J approach one?

This additional deduction followed the numerical comparisons. Keep $b=n/8$ through multiples of eight. If $J\to1$, the distance bound implies $F(z)-F(0)\to0$ for every fixed interior bias. Moreover $\rho_z-|F(z)\rangle\langle F(z)|$ is positive with trace tending to zero. Thus the actual report distributions for any fixed finite list of interior biases must converge to one another in total variation, even when the instrument changes with n.

Use four independent-input populations with flip probabilities $0.05,0.35,0.65,0.95$. For each population the frequency of flips lies within 0.02 of its mean with probability tending to one. A successful report divided by n must therefore lie within $0.02+0.125=0.145$ of that mean, up to a vanishing tail. The four report intervals are disjoint. A common limiting performance must satisfy
$$
4(1-\epsilon_n)\le1+o(1).
$$
Hence $\liminf\epsilon_n\ge3/4$ is necessary. It is also sufficient for an achievable return tending to one, by the blind mixture with g = 4. In particular, with a fixed budget the transition is exactly **75% permitted failure per word**. This says nothing about an observer needing to use the acquired result. At the threshold the device can ignore the physical computation entirely.

## A failed order check

The numerical challenge used 400 seeded complex reflection circuits and reversed each, with an additional unread factor and a separate read basis. It expanded 272,000 word entries and tested the unit circle, direct word sums and the inner-product inequality. The maximum residual was $3.11\times10^{-15}$. A separate implementation control asked each ten-circuit batch to exhibit an order change in J above 0.001 and a departure from the simultaneous XOR identity above 0.01. **Batches 31 and 55 missed the order target**, reaching only 0.00063809 and 0.00097607. The [archive](countingrisk.json) retains the order flag. The replay requires the identical failure.

The threshold for that diagnostic has no universal justification. For example take two real rank-one projections onto different lines with a blank along their angle bisector. The two ordered products have equal norm by reflection symmetry even though the projections do not commute. The two normalized projected states lie on different lines. A suitably oriented final test can separate them. A scalar probability of joint return alone cannot capture every trace of order.
