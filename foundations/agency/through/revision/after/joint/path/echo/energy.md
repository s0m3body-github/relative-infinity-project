# Can an energy limit cover a shared memory?

[Overview](README.md) · [Score](bound.md) · [Pulse models](returns.md) · [Calculation](energy.py) · [Evidence](energy.json)

## The physical boundary

Assume one isolated qubit passes once through each fresh uniform gate. Nothing touches that qubit between gates. The remaining apparatus may process a shared quantum memory, including references and previously returned light. At stage $i$ let $\mathcal A_{i,g}$ be the channel on this memory before the next gate-independent processing, for current setting $g$. Require two properties.

* After discarding **all** the returning optical modes at that stage, the remaining channel $\mathcal T_i$ is the same for every current $g$. A separate timing output, classical gate copy or other accessible setting record would invalidate this condition.
* On every memory input, the probability of at least one photon in those modes is at most $p_i$ for every $g$. A uniform mean occupation bound $\mu_i$ gives $p_i\le\min(1,\mu_i)$. This requires a bound on the channel on its whole admitted input space, including conditional states. The proof uses differences of states and thus also inputs on positive and negative spectral supports.

Later operations between these channels may be controlled by the local memory. They have no other access to current or earlier gates, the useful qubit, or the distant station. Hidden material carried from one stage to the next must also respect this model. A common oscillator initially independent of the choices can be part of the memory.

## Replacing one return by vacuum

Let $\mathcal V_i$ return the vacuum and apply $\mathcal T_i$ on the rest. The trace norm of $(\mathcal A_{i,g}-\mathcal V_i)$ applied to a state, including any external reference, is at most

$$
\kappa(p_i)=\sqrt{4p_i-3p_i^2}+p_i .
$$

Indeed purify the actual output and split it into orthogonal vacuum and nonvacuum pieces with masses $1-q,q$. Removing everything except the unnormalized vacuum block changes the density operator by a two-dimensional matrix with diagonal $0,q$ and off-diagonal $\sqrt{q(1-q)}$. Its trace norm is $\sqrt{4q-3q^2}$. Restoring the missing reference marginal in the vacuum block costs another $q$. Trace out unused systems and use monotonicity of $\kappa$ on $[0,1]$. The reference marginal is the required one because the reduced channels agree on every input.

The positive and negative parts of a Hermitian input now give the same bound times its trace norm. This is the step needed for composition. Completely positive trace-preserving processing contracts that norm. Write $\epsilon=\prod_i\kappa(p_i)$.

## Exchange as the only setting dependence

Average the memory operations at fixed net exchange to get channels $\mathcal F_0,\mathcal F_1$. Half their difference is the ordered composition of the half-differences at every stage, with the interstage processing in its original places. This follows by expanding the parity sign as the product of individual signs. In each half-difference subtract the same vacuum channel on both sides. Its induced trace norm on Hermitian inputs is bounded by $\kappa(p_i)$. Thus the composed half-difference has norm at most $\epsilon$.

In the [operator argument](bound.md) replace the field trace by the dual channel $\mathcal F_{z\oplus k}^*$ on $F_z$. The two $L$ operators are still contractions and the norm of their half-difference is at most $\epsilon$. For $d=0$ no second field parameter is needed. Consequently $\epsilon\le0.22$ suffices for the earlier three-term ceiling, even for this memory. One stage with $\mu\le0.01$ meets it. This conclusion requires that the signs of the permutation leave no separate trace.

## A return depending on any part of the operation

Let $\mathcal F_G$ denote the memory channel averaged conditional on the net signed operation and $\bar{\mathcal F}$ its unconditional average. Write each local channel as vacuum plus a difference. Fixing $G$ leaves any proper subset of the gate labels independent and uniform, because any one missing group element can complete the product uniquely. Every term with at least one vacuum factor therefore cancels in $\mathcal F_G-\bar{\mathcal F}$. This works for noncommuting maps and arbitrary intervening gate-independent processing. Each of the two remaining averages has norm at most $\epsilon$. Hence the complete trace-norm change on a state is bounded by $\min(2,2\epsilon)$.

Compare to an ideal switch with the gate-independent memory channel $\bar{\mathcal F}$. The qubit operation commutes with the memory processing. The first score is unchanged, and the product condition on $QB$ is preserved. The net gate stays uniform on both the match and mismatch groups, since $z$ is fair. Each translated sign product changes by at most the preceding norm bound. Increase the original ceiling by

$$
\min(2,2\epsilon)\,[\sqrt2(b+c)+d].
$$

For the second Bell class subtract $b(m+o)$ using the **actual** second score before making the comparison. Only $(c-b)o+dh$ then needs a correction. The displayed, larger allowance covers this case too. An argument moving the second Bell constraint itself to the ideal channel would require additional justification.

For independent prepared report states $\rho_{i,g}$ a separate, sometimes tighter bound uses $\delta_i=E_g\|\rho_{i,g}-\bar\rho_i\|_1/2$. Center at the mean field. The unconditional average of the all-difference term vanishes. By tensor multiplicativity the mean trace norm at fixed net gate, averaged over that gate, is at most $\prod_i(2\delta_i)$. This can replace $2\epsilon$ in the allowance. The [matrix calculation](labels.json) checks two stages and noncommuting state examples.

## The average-power failure

With probability 0.01 a common internal event enables **every** stage to return one photon in a mode labelling its exchange. Otherwise all returns are vacuum. Each mean is 0.01. The four-stage parity is readable with distance 0.01. Independent flags would give $10^{-8}$. Misusing the uniform-input formula would give a bound of 0.00191713. The bright conditional input violates its premise.

The [memory calculation](energy.json) also tests the positive case with a qubit processed by successive conditional rotations and reflections. The largest discrepancy in the cancellation identity was below $1.15\times10^{-16}$. These finite tests check the implementation. The inequalities above supply the guarantee.

## How much this assumption costs

Each row uses the same [conditional launch model](protocol.md) at 99% visibility and 99.9% delivery through each added stage. Count every default. The table gives a sufficient number of launches followed by the number of stages, choosing the smallest budget in the specified one-to-eight range. The last column needs independently justified distant noise and the original matched score. The first two use the old three-term score for all three noise laws.

| Uniform mean bound | Exchange alone | Any operation detail | Any detail, distant noise |
|---:|---:|---:|---:|
| 0.001 | 33,401,906 · 1 | 86,111,335 · 4 | 9,788,497 · 3 |
| 0.01 | 33,401,906 · 1 | 284,059,964 · 6 | 26,446,059 · 6 |
| 0.05 | 58,698,926 · 3 | No gap | No gap |

The exchange column uses only the preserved 0.22 ceiling. Some other designs may be better. A measured receiver error shows what one apparatus can recover. It cannot certify what every allowed receiver might recover.
