# Can an entire unpredictable record miss a memory?

[Overview](README.md) · [Prospective protocol](protocol.md) · [Physical game](play.md) · [Evidence](runs.md)

## Two controls that never reach the observer

One flight uses the [specified source](../integrate/decisions.md) for 12 periods. Repeat with fresh input spins and fresh signs. Only the source type persists. Its equal-prior alternatives are the particular 310-bit wiring and 312 independent signs. Before the new interaction their returned states in dimension $D=2^{316}$ are

$$
\rho_{310}=(I+P)(I+Q)/D,\qquad \rho_{312}=I/D.
$$

On one particular final qubit $L=L_0$, write $P=Z_L Z_R$ and $Q=X_L X_R$. Seven other sites contribute to $Z_R$, all 89 others to $X_R$. The two partner operators anticommute. Pair the positive and negative eigenspaces of $Z_R$ by $X_R$. In this basis $R$ is a qubit and the other 314 qubits are mixed spectators. This is a calculation device. A receiver must still obtain the physical factors it uses. On $LR$ the alternatives are a Bell pair and the maximally mixed pair.

Two additional spins start in $|++\rangle$. Their occupations $u,v$ control $Z_L^v$ followed by $X_L^u$. On each return leg the controls meet any phase marks first, then undergo one Hadamard each. No control is read. With the Bell input the output basis is

$$
|u,v\rangle=X_L^u Z_L^v|\Phi^+\rangle.
$$

Here $P,Q$ read the two signs and $X_L,Z_R$ toggle their bits respectively. For $n$ flights set $c_i=(u_i,v_i)$. The history amplitude, still carrying $|c_n\rangle$ on the returning spins, is

$$
2^{-n}(-1)^{\sum_{i=1}^{n-1} c_i\cdot c_{i+1}}.
$$

Each Hadamard transition supplies its factor of $1/2$ and the adjacent phase. Reversing the controlled contacts adds $\sum_i u_i v_i$ to the exponent, by Pauli anticommutation. Tracing the controls removes cross terms with unequal final labels. The 312 case stays maximally mixed for either order. To see this, trace the final controls first. Within each diagonal block the last controlled unitary leaves the fresh mixed pair invariant. Removing that pair and the last carrier-only channel repeats the argument backwards.

Every ordinary joint $P,Q$ history therefore has probability $4^{-n}$ in both cases. Immediate measurements give the same law since they commute with all later contacts. Prewriting independent uniform classical masks also suffices for that record. Removing the Hadamards but retaining the controls instead repeats a single label on the 310 input. This frozen control is distinguishable by ordinary signs.

## What another instrument finds

Let $m=n-1$. A single toggle at $i\le m$ changes the phase exactly by the neighbouring signs. Thus the following independent checks have eigenvalue $+1$ on the first-order 310 output, with missing boundary factors omitted.

$$
A_i=P_{i-1}X_{L,i}P_{i+1},\qquad B_i=Q_{i-1}Z_{R,i}Q_{i+1}.
$$

In reverse order multiply $A_i$ by $Q_i$ and $B_i$ by $P_i$. Each generator toggles a different sign bit. They commute, and their common positive subspace has dimension four on the $n$ effective pairs. Each final label contributes one orthogonal pure vector with weight $1/4$. The support test is optimal against uniform noise by comparing eigenvalues. Its equal-prior score is $1-1/(2\cdot4^m)$. A fresh replacement or a complete escaped measurement of the controls on each leg removes every such distinction.

With a known 310 input, discriminate **the orders** instead. At fixed last label the two pure states have overlap magnitude $2^{-m}$ because the average of $(-1)^{uv}$ per earlier label is $1/2$. Diagonalizing the difference of the two rank-one projectors gives success $(1+\sqrt{1-4^{-m}})/2$ on the released outputs. Even just $A_1$ on two flights gives 75% since its reverse-order mean vanishes. It needs one $X_L$ reading on the first and eight factors of $P$ on the second. Classical masks in either order yield the same mixture.

A fresh mark struck by controlled Z multiplies the corresponding off-diagonal by its Z mean $\lambda$. This is equivalent after discarding the mark to a sign flip with probability $(1-\lambda)/2$. Independent marks multiply the visibilities. In the commuting density expansion replace each $I+A_i$ by $I+\lambda_{i,u} A_i$, and similarly for $B_i$. [Direct gate evolution](flight.py) and an independent generator expansion agree for the tested cases in [flight.json](flight.json). These calculations use the sequential entanglement mechanism studied by [Schön et al.](https://arxiv.org/abs/quant-ph/0501096) and [Lindner and Rudolph](https://doi.org/10.1103/PhysRevLett.103.113602). The particular source comparison is a model calculation.

## How much local quantum storage can recover

Keep the same division of sites over all ideal flights and the order known. Each side may retain and jointly measure its qubits and send classical messages. Exclude extra shared entangled resources and quantum transmission across the division. Count how many of the eight common anticommuting sites lie on one side.

Let $N$ be the first $m$ rows of the adjacency matrix of the $n$-vertex path, and $G=NN^\top$ over the binary field. For an odd count the restricted $A$ and $B$ sets commute internally. Between them the matrix of anticommutations is $G$. On site $L$ the two strings have central X and identity and neighbouring Z and X. On each other critical site their centres are identity and the local $P$ letter, with neighbours the local $P,Q$ letters. Thus only shared neighbours contribute to the cross sign. In reversed order the two central roles switch on each critical site. Adjacent anticommutations within a family cancel in pairs. All other sites involve at most one axis. This proves the rule for any fixed grouping. For an even count all restrictions commute and the full support test is attainable.

Write $r=\operatorname{rank}G$. The rows of $N$ are independent by the rightmost occupied column of each. The perpendicular to the row space is spanned by the vector $1010\ldots$ starting at flight one. It lies in the row space exactly when its weight is even. Hence $r=m$ for odd $\lceil n/2\rceil$ and $r=m-1$ otherwise. All $A$ and the $B$ products from a kernel basis of $G$ give $2m-r$ independent checks commuting even at each individual site across flights. Local joint measurements and multiplying the reported signs attain

$$
S_{\rm odd}=1-2^{-(2m-r+1)} .
$$

For the upper bound partially transpose on the odd side. Each product of generators indexed by binary $a,b$ acquires sign $(-1)^{a^\top G b}$ times a linear character from the individual transposes. In a joint eigenbasis the eigenvalues relative to uniform are sums over $a,b$ of this sign times another character. Summing over $b$ leaves $2^m$ times a signed sum over at most $2^{m-r}$ solutions for $a$. Hence the transposed state is bounded above by $2^{2m-r}I/D^n$. For any allowed acceptance effect its partial transpose is positive. Its true acceptance $t$ therefore satisfies $t\le 2^{2m-r}f$ for false acceptance $f$. Maximizing $(1+t-f)/2$ with $t\le1$ gives the attained score. [Checks on physical sites](local.json) include both orders and the full partial-transpose spectra through ten flights.

**A plateau.** Four and five flights both yield $31/32$ across an odd division. The sixth allows another check. The unrestricted score increases on every flight. This comparison assumes coherent local retention, ideal contacts and access to all assigned outputs.

## A separate extension of the earlier independent noise bound

Return to [independent 1% replacements](../integrate/cuts.md) without the circulating controls. Keep the earlier cells, coefficient matrix $K$, binary short decision $x^*$, $B=K/2^n$ and integer objective $V$. The previous search gave valid support vectors through 25 but negative slack on 26 through 32. We retained [those failures](prior.json).

Under uniform signs an input cell has multiplicity $a=\binom ni\binom{n-i}j2^k$, an output cell $b=\binom nr\binom{n-r}s2^r$. Use coordinates normalized by the square roots of these volumes. The matrix with entries $\sqrt{b/a}\,B_{rst,ijk}$ is orthogonal because the uncompressed transpose is orthogonal and maps these two equal-dimensional constant-on-cell spaces into one another. The [new search](scale.py) checks this and uses three choices of scaling margin and solver. For direct coefficient evaluation put $d=i+j-r$ and $F(a,b,j)=[x^j]\,(1+x)^a(1-x)^b$. Choosing $d$ factors of $X-Y$ from the last two powers in the original polynomial gives $K=2^k F(s,t,d)F(r,d,j)$ for $d\ge0$, zero otherwise.

Convert a candidate back to original coordinates. With $z=100^{90}$ and stored $y=z^n\,\mathrm{weight}/2^{70}$, check both $(2Bx^*-1)y\ge0$ and $(2x^*-1)(V-B^\top y)\ge0$ componentwise in integers. Each cube contribution is then maximized by the short decision. All [24 vectors](scale.json) pass, including the overlap at 25. This extends the fixed-cut equality through 32 flights only. Search failure by itself says nothing about a physical advantage.
