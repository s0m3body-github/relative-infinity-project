# A different inequality sets the minimum

[Four-station model and Bancal bound](bancal.md) · [Exact inputs and verifier](attainment.py) · [Supports](attainment.json) · [Literature](literature.md#four-stations)

**The strongest relabelling of Bancal’s inequality can underestimate the minimum by a factor of 29.8 even when it is violated.** The example below is an ideal four-qubit experiment with Pauli measurements. The competing inequality comes from [Li, Hu, Deng and Scarani, Eq. 5](https://arxiv.org/pdf/2608.05271#page=3). [Steven W. Jones’s research memorandum and certificates](https://github.com/stevenwarejones/forced-signaling) already give the coefficient 8, the exact cluster minimum and its white-noise curve. We give a direct derivation in the fixed-marginal class, an explicit family of attaining completions and the comparison with the entire Bancal orbit.

## Transferring a correlation costs at most twice the variation

Use signs $A_x,B_y,C_z,D_w$ in $\{-1,+1\}$. Define

$$
\begin{aligned}
R &= \langle A_0(B_0+B_1)\rangle+\langle A_1D_0(B_0-B_1)\rangle,\\
L &= \langle C_0D_0\rangle+\langle A_0C_1D_1\rangle, \qquad T=R+2L .
\end{aligned}
$$

These six expectations use only the two kept tables. Write $\Delta_A(y,z,w)$ for the variation of $BCD$ across $x$ and $\Delta_D(x,y,z)$ for that of $ABC$ across $w$. Each is at most $\delta$. For every allowed completion,

$$
T\le 6+2\sum_{y=0}^1[\Delta_A(y,1,1)+\Delta_D(1,y,0)]\le 6+8\delta .
$$

To see this, put $\sigma_y=(-1)^y$. For each $y$ do two comparisons.

1. At $(x,w)=(0,1)$, replace $A_0 B_y$ by $B_y C_1 D_1$. The error in expectation is at most $1-\langle A_0 C_1 D_1\rangle$, twice the probability that the signs disagree. Transfer the latter triple to $x=1$ at cost at most $2\Delta_A(y,1,1)$.
2. At $(1,0)$, replace $\sigma_y A_1 B_y D_0$ by $\sigma_y A_1 B_y C_0$. This costs at most $1-\langle C_0 D_0\rangle$. Transfer to $w=1$ at cost at most $2\Delta_D(1,y,0)$.

At $(1,1)$, condition on the earlier signs $a,d$. For a deterministic late response the sum becomes

$$
d\,c_1(b_0+b_1)+a\,c_0(b_0-b_1)\le 2 .
$$

Exactly one parenthesis vanishes. Averaging over the shared variable and the earlier outcomes preserves the bound. Adding the four errors gives the result. The receiver can use a fixed parity event in each comparison. The proof never asks it to read the omitted input.

## Exact counterexample with a positive Bancal violation

In computational order $ABCD$ from $0000$ to $1111$, prepare this real amplitude vector divided by $\sqrt{203}$.

```text
-7  0  0 -7    -3  0  0 -3    -3  0  0  2     6  1 -1 -6
```

Every station measures $Z$ for setting zero and $X$ for setting one. Outcome bit zero denotes sign $+1$. The [enumeration](scope.py) uses all 16,384 allowed relabellings. Its 8,192 distinct Bancal forms give the following exact comparison.

| Quantity | Value |
|---|---:|
| Largest Bancal score $S_{\max}$ | $1431/203>7$ |
| Bancal floor $(S_{\max}-7)/16$ | $5/1624$ |
| Cluster score $T$ | $1367/203$ |
| Cluster floor $(T-6)/8$ | $149/1624$ |
| Minimum over all conditional local completions | $149/1624$ |

The last equality uses the [96-column support](attainment.json) and exact elimination against both complete kept marginals. This completion also keeps the $BC$ pair silent. The same minimum holds even when every pair must hide the change. All moments and weights are rational. To reproduce the maximum, substitute

$$
(A_1,A_0,-B_0,-B_1,C_1,C_0,D_1,-D_0)
$$

for $(A_0,A_1,B_0,B_1,C_0,C_1,D_0,D_1)$ in the original Bancal score. Giving the devices those names makes the unpermuted score exceed seven without changing the optimization problem.

The [threshold witness](attainment.json) has 106 columns. It certifies zero cost at white-noise visibility $6/T=1218/1367$. Mixing with the pure witness above that visibility and with uniform noise below it gives the exact curve $\max(0,\eta T-6)/8$. The discrepancy therefore persists over an interval with a positive Bancal violation.

**Only one** of the 8,192 distinct Bancal forms exceeds 7 for the pure state. At 5% white noise even its score falls to $27189/4060=6.696798\ldots$. The minimum is still $1613/32480=0.04966133\ldots$, about **4.97 percentage points**. The [exact count and noise check](test_ceiling.py) also compare both numerical programs at this visibility.

## A family with a closed-form answer

Let $r,v\in[0,1]$. Specify every nonconstant moment in the kept tables by

$$
\langle A_0 B_y\rangle=r,\quad
\langle A_1 B_y D_0\rangle=\sigma_y r,\quad
\langle C_0 D_0\rangle=\langle A_0 C_1 D_1\rangle=v
$$

and set all others in those tables to zero. This whole square has compatible no-signalling marginals. The quantum state below realizes a subset. Since $T=4(r+v)$, the bound gives

$$
\boxed{\displaystyle \delta_*=\tfrac12\max(0,r+v-3/2)}
$$

once we supply the matching upper construction.

Draw $a,d$ uniformly and independently. Put $k=\max(0,r+v-1)$ and $\ell=\min(k,1/2)$. Conditional on $x,w,a,d$, use the following means. Each entry with subscript $y$ uses that fixed setting.

| $xw$ | $\mathbb E B_y$ | $\mathbb E C_0$ | $\mathbb E C_1$ | $\mathbb E B_y C_0$ | $\mathbb E B_y C_1$ |
|---|---:|---:|---:|---:|---:|
| 00 | $ar$ | $dv$ | 0 | $adk$ | 0 |
| 01 | $ar$ | 0 | $adv$ | 0 | $dk$ |
| 10 | $\sigma_y adr$ | $dv$ | 0 | $\sigma_y ak$ | 0 |
| 11 | 0 | 0 | 0 | $\sigma_y a\ell$ | $d\ell$ |

For the first three rows, flip signs to make the nonzero single means $r,v$. The joint probability of signs $b,c$ is $(1+br+cv+bck)/4$. It is nonnegative since $r+v-1\le k\le 1-|r-v|$. Draw $C_w$ first, then both $B$ responses independently conditional on that sign. Give the other $C$ response an independent fair sign. Zero-mass branches require no choice.

In row 11, assign probability

$$
\frac{1+\ell[a(b_0-b_1)c_0+d(b_0+b_1)c_1]}{16}
$$

to each deterministic quadruple. The bracket is always $\pm2$. These are local response tables chosen before $y,z$. Summing out the omitted station gives variation $(k-\ell)/2$ on the four comparisons in the proof and zero on the others. Replacing $\ell$ by $k$ in the **pair means** gives a fully no-signalling extension for the whole square, though in general it lacks a local response table.

## The linear cluster and white noise

The [order comparison](../../../../foundations/present/answers/README.md) uses the same full projector table. It holds the settings and a private program fixed across schedules. The receiver bound below changes a setting and holds the two specified marginals fixed. At 80% visibility the two costs separate.

[When detector isolation is imperfect](tolerance.md), the minimum signal and the minimum distance from the complete target can differ. The same construction attains both bounds.

Use the linear cluster state $CZ_{AB}CZ_{BC}CZ_{CD}|+\rangle^{\otimes4}$ with the settings of [Li et al.](https://arxiv.org/pdf/2608.05271#page=3). The pairs at $A,C,D$ are $(X,Z),(Z,X),(X,Z)$. At $B$ use $(Z+X)/\sqrt2$ and $(Z-X)/\sqrt2$. Expanding the projectors gives precisely the kept moments above with $r=1/\sqrt2,v=1$. The [projector test](test_attainment.py) compares both full tables. The strongest Bancal score is only $4+2\sqrt2<7$. Nevertheless

$$
\delta_*=(\sqrt2-1)/4=0.10355339059\ldots .
$$

At visibility $\eta$, mix the entire distribution with uniform white noise. This gives $r=\eta/\sqrt2,v=\eta$, so the minimum is $\max(0,\eta(4+2\sqrt2)-6)/8$. The threshold $6/(4+2\sqrt2)$ agrees with the published inequality. The construction certifies zero cost below it for these full marginals. The ideal state reaches the maximum of $T$ in quantum theory because the two effective observables on $AD$ in $R$ are dichotomic, giving the CHSH bound $2\sqrt2$, and $L\le2$. Other inequalities may still force more signal. The [universal bound](ceiling.md) addresses that separate question.
