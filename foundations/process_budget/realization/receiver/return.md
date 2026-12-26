# Can we keep a record and give the signal back?

[Receiver](dynamics.md) · [Registered question](return-protocol.md) · [Physical controls](motion.json) · [Recovery matrices](recovery.py) · [Results](returns.json)

## The unmodified inverse

Let $U$ include the blank pointer, source and routing, with the path coordinate suppressed. Let $P_x$ select the physical position at the mark. On input $|\psi,0\rangle$ put $p_x=\|P_xU|\psi,0\rangle\|^2$. A flip through $\gamma$ leaves the flag bank in a superposition of vacuum and the orthogonal written state $|x\rangle$ for that branch. After the inverse the component on the original signal **and** blank pointer is the environmental vector

$$
\cos\gamma\,|0\rangle+\sin\gamma\sum_x p_x |x\rangle .
$$

Thus joint return fidelity is $\cos^2\gamma+\sin^2\gamma\sum_x p_x^2$. For a full mark this is the collision probability of the physical positions. The spectrum of individual colors at a given position is irrelevant. If all records are locally undone before retreat, the component has norm one. The clock moves to its far endpoint in either case. Complete reuse also requires a fresh or returning clock and blank flags.

The first four devices explicitly evolve the forward links, location marks, second controls and inverse links on the occupied sectors. They compare full marks, half-strength records in probability, no record and an inverse marker. The returned signal alone, blank color alone, joint overlap and retained flag populations are distinct [columns](motion.json). A bright detector may leave the cursor very far from its initial state. For the original 34-particle device, the joint return fidelity lies between 0.18737 and 0.29950 over its five design phases. Undoing the marks restored it to one within $6\times10^{-15}$.

## No arbitrary recovery can remove all disturbance

For two pure inputs with overlap magnitude $s$, purify the entire experiment, including any feedback that leaves the record available. Coherently tag the final recorded outcome if necessary. Let $V_i$ be the final pure vector and $\Pi_i$ project only the source onto its original input. Write $d_i=1-\|\Pi_i V_i\|^2$. The vectors $\Pi_i V_i$ factor into the original signals and unnormalized remaining states. Projection can only decrease each record component's norm. Therefore

$$
s=|\langle V_1,V_2\rangle|\le s\sum_x\sqrt{p_x q_x}+\sqrt{d_1}+\sqrt{d_2}.
$$

To see the last two terms, subtract the projected inner product in two steps, bounding each residual by Cauchy–Schwarz. This gives

$$
\max_i d_i\ge \frac{s^2}{4}\left(1-\sum_x\sqrt{p_xq_x}\right)^2 .
$$

Even one window suffices. If its two targets differ by $D$, the realized bounded means differ by at least $\delta=\max(0,D-0.02)$. Total variation is at least $\delta$. Cauchy–Schwarz on the sum and difference of the square roots of probabilities bounds the affinity by $\sqrt{1-\delta^2}$. The [numerical pairs](scores.json) keep both lower bounds. For the 34-particle preparation, retaining its actual position law forces at least 0.00747 signal infidelity on some input. Using only the required window tolerances still forces more than 0.00018. A record erased before return or an external input identifying the preparation changes this argument.

## Is reversal a good recovery?

Use an untouched reference register and the purification of the equal mixture of the 17 phases. With $X$ the matrix of columns $\psi_i/\sqrt{17}$ the input density operator is $\rho=XX^\dagger$. The return is scored against that same purification. No device learns the index. This is [Schumacher entanglement fidelity](https://arxiv.org/abs/quant-ph/9604023). The comparison belongs to the setting of [environment-assisted correction](https://arxiv.org/abs/quant-ph/0209025) and [classical feedback](https://arxiv.org/abs/quant-ph/0403092).

Let $K_x$ map the signal into all surviving modes for outcome $x$, so $\sum K_x^\dagger K_x=I$. Allow arbitrary recovery on these modes with a local copy of $x$. Keep the remote record untouched. The best possible entanglement fidelity for this instrument is

$$
F_{\rm best}=\sum_x\|K_x\rho\|_1^2 .
$$

Indeed for a conditional trace-preserving recovery with Kraus maps $R_{xa}$ its contribution is $\sum_a|\operatorname{tr}(R_{xa}K_x\rho)|^2$. Take a singular decomposition $K_x\rho=\sum_j s_j |u_j\rangle\langle v_j|$. For each $j$ the vector with entries $\langle v_j|R_{xa}|u_j\rangle$ over $a$ has norm at most one by completeness. The triangle inequality gives $(\sum_j s_j)^2$. A polar return taking $u_j$ to $v_j$ attains it. The simulated blocks have at most as many output modes as source basis states, so an isometry suffices. This optimality holds with the particular position measurement fixed.

For comparison, simply reverse and test the original signal with its reference **and the original work blank**. The squared overlap summed over record branches is $\sum_x[\operatorname{tr}(\rho K_x^\dagger K_x)]^2$. This is a more demanding blank condition than accepting arbitrary garbage. To compare like for like, the polar device leaves its work blank but exports an extra ticket containing $x$. The ticket is a physical copy, charged as such. It can equivalently occupy separate internal levels of the returning cursor. For the count receiver we also uncompute the Fourier contact with that same ticket allowance, so the work register is exactly restored at the nominal setting.

| 17-input receiver | Inverse with blank test | Count uncompute with ticket | Best with ticket | Mean individual fidelity of polar return |
|---|---:|---:|---:|---:|
| Collective, right | .43725 | — | .93579 | .97197 |
| Collective, both | .21307 | — | .89426 | .96020 |
| Count, right, 0 | .44015 | .54633 | .95739 | .99173 |
| Count, right, $-\pi/8$ | .44820 | .49989 | .95685 | .99170 |
| Count, both, 0 | .20261 | .44477 | .92359 | .98629 |
| Count, both, $-\pi/8$ | .20945 | .43975 | .92046 | .98874 |

The last column is an average of squared overlaps on individual states. Their relative phases can still be damaged. The first three columns use the purification. The average cannot replace that test.

**Material cost.** For the two-sided collective device the return uses 407 color levels with a ticket, up to 72 polar layers and 213 links including routing, inverse capture and separation. This fits the return half. Its 36-quantum input had only 97 outward colors. The branch rotations are applied explicitly in the [numerical return](return_path.py) and the inverse normalized shift is exact on this image. For counts, diagonal square-root amplitudes give the simple ticket operation. Implementing a general polar map additionally requires transferring occupation to the cursor and back. The tested schedule estimates 388 to 472 links on return, exceeding the 360-link half. The count polar column is a recovery benchmark with a compiled central map. We have no demonstration of that whole return at the original deadline.

The location register, the ticket and the clock endpoint all require maintenance. Running time backwards would remove the record as well. This is a bound on a specified source, measurement and recovery contract, with no claim about thermodynamic erasure cost.
