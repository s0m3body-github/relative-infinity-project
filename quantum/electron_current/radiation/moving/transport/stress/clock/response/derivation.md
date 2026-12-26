# What the binding interaction would have to change

[Clock readings](README.md) · [Frozen tests](protocol.md) · [Continuum enclosure](certificate.py) · [Independent quadrature and optimization](crosscheck.py) · [Neutral potential](source.py)

The supplied RI_clock_test note and Python checker proposed the equal-mass test, signed lower bound, tuned ratios and four-response determinant. The results below are conditional on the [two-channel pole model](../clock.md). The source is weak. All derivatives are taken at zero modulation with a nonzero splitting.

## 1. One calibration, three compositions

Use $b=0.80$, $\eta=0.01$ and $\lambda_j=\lambda_0(1+j\eta)$, with $j=+1$ for level 1 and $j=-1$ for level 2. Calibrate $\lambda_0$ only at $a=0.20$, $\eta=0$, $M=0.98$. For $S=M^2$ put

$$
 T(z)=z(1-z),\quad d(z)=a^2z+b^2(1-z)-S T(z),\qquad
 \Pi(S)=\int_0^1\frac{dz}{4\pi d(z)},\qquad
 \lambda_j^{-1}=\Pi(S_j).
$$

On the positive subthreshold branch $\Pi_S>0$. At fixed contact,

$$
 x=\partial_{a^2}\log M=\frac{\int z/d^2}{2S\int T/d^2},
 \qquad y=\partial_{b^2}\log M=\frac{\int (1-z)/d^2}{2S\int T/d^2}.
$$

The integrations here and below run from zero to one. The two constituents retain different charge labels when their masses coincide.

| $a$ | $M_1$ | $M_2$ | Period $2\pi/(M_2-M_1)$ |
|---:|---:|---:|---:|
| 0.20 | 0.979640692682 | 0.980356707217 | 8775.220338 |
| 0.35 | 1.138801197437 | 1.139208931808 | 15409.996703 |
| 0.80 | 1.596143325919 | 1.596288863412 | 43172.279299 |

The [Arb calculation](certificate.py) brackets the increasing pole equation with 100 dyadic bisections in $(S-a^2-b^2)/(2ab)$, checking each sign. It uses $4\pi\Pi=2(\pi-\arctan(\sqrt{d_*}/t))/\sqrt{d_*}$ with $t=S-a^2-b^2>0$, $d_*=4a^2b^2-t^2$. No tabulated mass is a starting guess. A separate calculation integrates over both signs of spectator momentum, solves for the pole and integrates the sensitivity formulas above. The largest differences were $1.0\times10^{-15}$ in mass and $2.91\times10^{-8}$ in period. These differences measure numerical agreement.

## 2. The equal-mass obstruction

Let $a=b=m$ and $0<S_1<S_2<4m^2$. Define $\mu(S)=\langle T\rangle_S$ using the probability weight proportional to $(m^2-ST)^{-2}$. Symmetry gives

$$
 x=y=\frac{1}{4S\mu(S)},\qquad
 \mu'(S)=2\,\mathrm{Cov}_S\left(T,\frac{T}{m^2-ST}\right)>0 .
$$

Indeed the second argument increases strictly with $T$. Twice the covariance is the mean product of the two differences for independent copies. That product is nonnegative and positive with nonzero probability. Hence $Sx$ decreases strictly.

Let $u,v$ be the two squared-mass slopes, identical across levels and of arbitrary sign. Then $U_i=(u+v)M_ix_i$. If $u+v=0$ both derivatives vanish. Otherwise the factor cancels and the [clock-to-mean ratio](README.md#reading-the-same-source-two-ways) satisfies

$$
 D+1=\frac{2(S_2x_2-S_1x_1)}
 {(M_2-M_1)(M_2x_2+M_1x_1)}<0 .
$$

This proves **$D<-1$** without expanding in the splitting. At this calibration $D=-2.75469067347742\ldots$. Changing the *upper* sum of weights by a factor $x_1/x_2=1.0003423983875\ldots$ can imitate $D=1$. The original neutral channel already distinguishes the two exchange labels. The equal-mass theorem alone cannot rule it out.

## 3. Even signed, level-dependent density weights fail across compositions

At one fixed level stack the three derivatives in vectors $\mathbf x,\mathbf y$. A common source requires $u\mathbf x+v\mathbf y=\mathbf 1$ after normalization. With $\mathbf c=\mathbf x\times\mathbf y\ne0$, every residual $\mathbf e$ satisfies $\mathbf c\cdot\mathbf e=\sum c_i$. Therefore

$$
 \min_{u,v\in\mathbb R}\|\mathbf 1-u\mathbf x-v\mathbf y\|_\infty
 =\frac{|\sum_i c_i|}{\sum_i |c_i|}.
$$

For the lower bound apply the triangle inequality. For attainment take $e_i=\mathrm{sign}(c_i)\sum c_j/\sum|c_j|$. Then $\mathbf 1-\mathbf e$ is orthogonal to $\mathbf c$ and belongs to the two-column span. The interval calculation verifies all three nonzero minors. A separate linear program using free signs recovers the optimal weights.

| Level | Optimal $u$ | Optimal $v$ | Worst fractional error | Error at 0.80 after exact fit to first two |
|---|---:|---:|---:|---:|
| Lower | −0.29191843 | 2.61240831 | 8.51367565% | +22.135531% |
| Upper | −0.29200173 | 2.61394747 | 8.48761131% | +22.098336% |

The optimal residual signs in order are $+,-,+$. The [earlier 84.5429% ceiling](../source.md#a-stronger-bound-on-positive-density-couplings) concerns a ratio for nonnegative weights on two compositions. This new percentage measures a different error. Any sum of exchanges acting through these same two receiving columns at fixed source and level remains in the span. Flavour dependence, a binding vertex or a new pole equation can change the conclusion.

## 4. The missing contact vertex

Write $p=\partial_X\log a$, $q=\partial_X\log b$, $\ell=\tfrac12\partial_X\log\lambda_0$, $r=\partial_X\log\eta$. In the [auxiliary-field action](../../derivation.md#fields-before-the-energy-integral) elimination gives $J^\dagger\Lambda J$. Variation of its coefficient gives $J^\dagger(\partial_X\Lambda)J$. In eigenchannel $j$ this is a source insertion on the interaction itself with fractional strength $2\ell+j\eta r/(1+j\eta)$. Varying the inverse pole gives

$$
 \delta S=\frac{-\Pi\,\delta\log\lambda_j-\Pi_{a^2}\delta a^2-\Pi_{b^2}\delta b^2}{\Pi_S},\qquad
 Z=-\frac{\Pi}{S\Pi_S}.
$$

Thus the row for $\partial_X\log M$ in the stated parameter order is

$$
 h_j=\left(2a^2x,\;2b^2y,\; Z,\; \frac{Zj\eta}{2(1+j\eta)}\right).
$$

Homogeneity gives $2a^2x+2b^2y+Z=1$. In particular the unscaled binding term has a calculable deficit in the response budget. At 0.20 the required $Z$ is −0.07435577 and −0.07177987 for the two levels. Scaling the constituent masses alone overshoots the mass target.

Form two rows $(M_1h_++M_2h_-)/(M_1+M_2)$ and $(M_2h_--M_1h_+)/(M_2-M_1)$ for mean and beat. Stack **mean, beat** at 0.20 followed by **mean, beat** at the second composition.

| Second composition | Determinant | Approximate condition number in the 2-norm |
|---|---:|---:|
| 0.35 | −0.02101780434174 | 254.7 |
| 0.80 | −0.12220067866588 | 121.0 |

The [enclosed matrices](results.json) are nonsingular. Within this common four-parameter family the exact unit right-hand side has the **unique** solution $(1,1,1,0)$. A noisy inverse need not be precise. These are first derivatives at the reference state. Finite exponential scaling realizes the slopes exactly by homogeneity, but the linear result alone does not determine higher derivatives.

In the direct ladder the exterior insertions are derivatives of constituent propagators. Iterating $C$ between these density insertions changes their weights. It generates no insertion on the receiving $\Lambda$. Letting the source rescale $\Lambda$ would supply the missing operator by hand. The problem of producing it dynamically from the same stable exchange therefore remains open. Any proposed successor must also include the energy and stress of the new interaction in its own source test.
