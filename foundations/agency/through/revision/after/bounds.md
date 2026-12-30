# Which histories must contain both effects?

[Overview](README.md) · [Earlier equal-weight calculation](../delay.md) · [Plans](plan.md) · [Numerical verification](review.json)

## The two scores

A preparation gives one local instrument and a distant station a joint quantum state of arbitrary dimension. Work conditionally on a classical prior fixed before the questions. This prior can specify the devices, the state, the record of earlier trials and an adversary's choice of strategy. Assume ordinary quantum predictions **within each component**. The first request $x$ and distant setting $y$ are independent fair bits independent of the preparation. Commit the first sign $R$. Give the local instrument a second request $z$ equal to $x$ with probability $q$, using an independent match draw after commitment. It answers $S$. No signals may pass between the two sites until both local actions and the distant sign $W$ are fixed. Score

$$
A=4\,\mathbb E[RW(-1)^{xy}],\quad
D=4\,\mathbb E[SW(-1)^{zy}],\quad
J=wA+(1-w)D .
$$

At $q=1/2$ the requests are independent. Each score is in the CHSH convention, with local ceiling two. The same distant sign must serve both scores. The first instrument may pass its entire state to the second. All strategies are allowed to know the chosen weight and match probability.

Put $a=w$, $b=(1-w)q$, $c=(1-w)(1-q)$ and $B=2\sqrt2$. For the distant measurements use reflections $B_0,B_1$ after dilation. The operators $P=(B_0+B_1)/2$ and $Q=(B_0-B_1)/2$ anticommute and their squares sum to the identity. Write $P_0=P$, $P_1=Q$, $t_x=\mathrm{tr}(\rho P_x^2)$ for the unconditional distant state $\rho$. Hence $t_0+t_1=1$. The [operator argument](../sharing.md#a-sharp-bound-for-the-whole-word) gives

$$
\mathbb E\langle uP_x+vP_{1-x}\rangle\le\sqrt{U^2t_x+V^2(1-t_x)}
$$

for local outcome-dependent real coefficients of magnitudes at most $U,V$. Square the operator and average using Cauchy–Schwarz. This works because summing over the instrument's outcomes restores the same distant state. The coefficient expectations use the corresponding conditional states.

## Three different kinds of access

**Keep the system.** The joint law of the first sign and the distant result is unchanged by the later choice of request. Evaluate the first contribution on the opposite-request ensemble and combine it with the opposite second contribution. The two coefficients have magnitudes $a,c$. The matching contribution separately has magnitude $b$. At fixed $x$, the score divided by four is at most

$$
H(t_x)=b\sqrt{t_x}+\sqrt{a^2t_x+c^2(1-t_x)}.
$$

Concavity maximizes the two-setting average at $t_0=t_1=1/2$, giving $T=B(b+\sqrt{a^2+c^2})$. Endpoints follow by continuity or by using the only request pair available. This proof rearranges expectations. The protocol keeps every trial.

A Bell state, distant axes $(Z\pm X)/\sqrt2$ and the [weak instrument](../delay.md#devices-that-reach-the-bounds) of strength $\eta=a/\sqrt{a^2+c^2}$ attain equality. Use any strength if both coefficients vanish. The full family gives

$$
A=B\eta,\qquad D=B(q+(1-q)\sqrt{1-\eta^2}).
$$

**Write a record before the second request.** Allow an arbitrary first quantum instrument, but require that all future connections to the distant result pass through a classical record. Include independent future randomness. Both possible later answers can then be specified together. The coefficients have magnitudes at most $a+b,c$, giving

$$
C(t_x)=\sqrt{(a+b)^2t_x+c^2(1-t_x)},\qquad
C_{\rm both}=B\sqrt{(a+b)^2+c^2}.
$$

Measure once along the normalized combination of the requested and other axes with coefficients $a+b,c$ and repeat the sign. This model allows any classical register size.

The [operator check](exchange.py) also fixes the first weak measurement. For fixed strength $\eta$, let $v=\max(\eta,q/\sqrt{q^2+(1-q)^2})$. A writer can achieve $D=B(qv+(1-q)\sqrt{1-v^2})$. On the Bell pair use the joint effects

$$
F_{rmn}=\frac{1+rm\eta/v}{8}
\left(I+mvD_x+n\sqrt{1-v^2}D_{1-x}\right)
$$

for signs $r,m,n$ and $D_0=Z,D_1=X$. Use zero for $\eta/v$ at $v=0$. They sum over $m,n$ to $K_r^2=(I+r\eta D_x)/2$. The instrument can first apply $K_r$, then measure effects $K_r^{-1}F_{rmn}K_r^{-1}$ on its support and keep $m,n$. Supply $m$ on a match and $n$ otherwise. For optimality, let $u$ be the mean absolute projection of the conditional distant Bloch vector along the requested axis after writing. Then $u\ge\eta$ by averaging signed projections against $r$. The mean absolute perpendicular projection is at most $\sqrt{1-u^2}$ by concavity. Maximizing over $u\ge\eta$ gives $v$. This fixed-strength calculation assumes the specified Bell apparatus.

**Preassign both first answers.** At the stated prior, the first answer for each $x$ is fixed, and later access is unrestricted. Write $m$ for the larger absolute distant marginal. Summing the two first-answer terms gives $A\le2m$. At fixed $z$ averaging over the earlier local request produces an effective quantum measurement, so the [CHSH marginal inequality](../../twins/information.md#a-common-input-bound) gives $D\le2\sqrt{2-m^2}$. Maximizing over $m$ gives $U=B\sqrt{w^2+(1-w)^2}$ for $w\le1/2$ and $U=2$ otherwise. Equality uses the state with amplitudes $\sqrt{(1\pm m)/2}$ on 00 and 11, distant axes $Z,X$, constant first sign and later axes proportional to $Z\pm\sqrt{1-m^2}X$.

At $q=1/2,w=1/3$, $U=C_{\rm both}=2\sqrt{10}/3$. A mixture chosen before the requests has the same upper bound. Yet the optimum kept instrument then has $A=2$. This explains why beating this first test alone cannot establish both Bell violations. If both requests are known early, the [word argument](../sharing.md) instead gives $B(q+(1-q)\sqrt{w^2+(1-w)^2})$ for exogenous requests.

## The best weight

Take $q=1/2$ for the rest of the derivation. The family attaining $T$ supplies the upper boundary for nonnegative scores. Each point has a supporting weight. Equivalently

$$
D\le\sqrt2(1+\sqrt{1-A^2/8}).
$$

Let $U_2=1+\sqrt2$ and $V_2=2\sqrt2\sqrt{1-(\sqrt2-1)^2}$. The boundary at $A=2$ is $(2,U_2)$ and at $D=2$ it is $(V_2,2)$. In the weight range where the optimum has both scores above two, the best mixture with at least one score at most two on every component reaches the greater of

$$
2w+(1-w)U_2,\qquad wV_2+2(1-w).
$$

Outside that range the unrestricted optimizer itself is such a component. Inside it, the difference between $T$ and either straight line is convex on the portion where that line is the active bound. The gap vanishes at the two outside endpoints. Its largest value must therefore be at the crossing

$$
w_*=(U_2-2)/(U_2+V_2-4)=0.4189940439\ldots
$$

This proves optimality for **absolute separation in weighted population means**. The registered comparison keeps the grid weight 0.419. We do not optimize sample size or a noise model here.

## A switch controlled by the first request

Suppose an apparatus must reduce all subsequent access to a classical record after request zero but is free after request one. The two settings need different bounds. The sharp score is

$$
2\max_{0\le t\le1}\{C(t)+H(1-t)\}.
$$

For equality choose distant axes $\sqrt t Z\pm\sqrt{1-t}X$. After zero use the record construction with coefficients $(a+b)\sqrt t,c\sqrt{1-t}$. After one use the weak instrument with strength proportional to $a\sqrt{1-t}$ in the normalized pair $(a\sqrt{1-t},c\sqrt t)$. Interchanging the two requests has the same maximum. The choice of the restricted request can depend on the preparation.

At weight 1/3 the maximizing $t=2/3$ gives 2.206267 for both scores. At 0.419 the maximum is 2.221700. As a check independent of the maximization, upper-bound each of the three concave square roots by its tangent at $t=3/5$ and maximize the resulting line at an endpoint. This gives less than 2.222299. The same check works at the continuous crossing by continuity with the explicit coefficients, or by the score's weight dependence bounded by eight times the weight change. Both bounds lie below the mixture limit. Thus adding this alternative leaves the best weight unchanged.

At 0.419 take the union of all three failures, with ceiling $N=2.2406639678\ldots$. The [verified calculation](review.json) has $T=2.2637433754\ldots$. At score $J>N$, at least $(J-N)/(T-N)$ of the preparation weight must fall outside the union, by averaging the two upper bounds. The statement concerns the chosen conditional quantum description. It does not specify which trials or locate the resource in a particular subsystem.
