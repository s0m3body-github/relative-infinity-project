# Can a route preserve more than a classical record?

[Study](README.md) · [Plan](coherent-plan.md) · [Spin dynamics and optimization](coherent.py) · [Results](coherent.json) · [Measured limitations](stability.md)

A hidden classical table can supply a chosen history. A different question is whether a trusted physical operation can transmit correlations with a system that never entered the route. Adopt ordinary finite-dimensional quantum mechanics. A laboratory retains a protected reference and sends $n$ ordered spin halves together. A perfect route returns them after a common unknown spin rotation $U^{\otimes n}$. The rotation may differ between blocks. The classical rival may measure the **whole** block and prepare any joint output using its classical record. It has no prior entanglement with the laboratory, protected reference access, post-selection or other quantum channel across the cut.

Require one binary test with certain acceptance for **every** ideal rotation. The input state and final joint measurement can otherwise be arbitrary. The supplier knows their design. Spin orientation is uncalibrated. Port identity, particle order and the physical basis for combining the spins are still supplied.

## Exact worst-case acceptance

Write the angular momentum decomposition as
$$
(\mathbb C^2)^{\otimes n}
 =\bigoplus_j V_j\otimes D_j,\qquad
U^{\otimes n}=\bigoplus_j U_j\otimes I_{D_j}.
$$

$V_j$ contains the $2j+1$ spin orientations. $D_j$ labels multiple copies of the same spin. With $k=n/2-j$, there are $\binom nk$ states with magnetic component $j$. Subtract the count with component $j+1$ to count copies of spin $j$. Define

$$
d_n=\max_{0\le k\le\lfloor n/2\rfloor}
    \left(\binom nk-\binom n{k-1}\right),\qquad \binom n{-1}=0 .
$$

The minimum possible worst-case acceptance of a measure-and-prepare route is **$1/d_n$**.

**Construction.** Use a sector attaining $d=d_n$. Fix its spin orientation and prepare the copy label and the protected reference in $|\Phi_d\rangle=d^{-1/2}\sum_i|i,i\rangle$. Reject a sector change. Otherwise test for $|\Phi_d\rangle$ on the returned label and reference while ignoring the spin. A collective rotation acts on spin alone. A classical record leaves a separable state across the return and reference. The squared overlap of a product with $|\Phi_d\rangle$ is at most $1/d$ by Cauchy–Schwarz and the bound survives mixing. Measuring and re-preparing the label in the specified basis attains it.

**Converse.** Average an ideal operation over all rotations. It must still be accepted with certainty. By orthogonality of inequivalent spin representations the average removes inter-sector terms and replaces each spin factor by the maximally mixed spin, preserving its copy-label block and correlations with the reference. Now also dephase the copy label in each sector. This is a measure-and-prepare channel on the transmitted system, measuring the sector and label and preparing the corresponding mixed spin with that label. For a positive block $X$ on reference and labels, $X\le d_j'\Delta(X)$ where $d_j'=\dim D_j$ and $\Delta$ removes off-diagonal label blocks. Indeed, average the $d_j'$ cyclic diagonal phase operations. Their sum includes the original positive operator. Thus the ideal averaged output is bounded above in operator order by $d_n$ times this classical output. Taking any positive acceptance effect proves the lower bound. This argument concerns a single parallel block, with no free coherent auxiliary route.

| Transmitted spins | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Largest protected dimension | 1 | 1 | 2 | 3 | 5 | 9 | 14 | 28 |

Two spins can tell a singlet from a triplet, yet there is no repeated spin sector. Three carry a two-dimensional protected label. These mechanisms build on [Bartlett, Rudolph and Spekkens](https://arxiv.org/abs/quant-ph/0302111) and the [operational benchmarking of quantum memories](https://www.nature.com/articles/s41534-021-00444-9). The specific question here is worst-case acceptance under perfect completeness followed by sequential route selection. No priority claim is made.

### If the environment kept a record

Let $p$ be the true Bell-return probability in the construction. Suppose the environment tries to guess the label that would be read on the retained reference in the preparation basis. For $p\ge1/d$ its success satisfies

$$
g\le \left(\sqrt{p/d}+\sqrt{(1-p)(1-1/d)}\right)^2 .
$$

Below that threshold use the trivial bound one. Purify the joint state and implement the guessing measurement by a projective dilation. Let $G$ project onto agreement of guess and reference, and $P$ onto a successful Bell return. Within the successful sector $PGP=P/d$ since the guess projectors sum to identity. Hence for a normalized vector in the range of $G$, squared projection on $P$ is some $s\le1/d$. Apply this to the normalized $G$ projection of the actual state. Splitting its overlap with the actual state into the two $P$ outcomes gives $\sqrt g\le\sqrt{ps}+\sqrt{(1-p)(1-s)}$, maximized here at $s=1/d$. The case $g=0$ is immediate.

The curve is tight. Correlate each label with an environment vector whose Gram matrix has diagonal one and off-diagonal $v\in[0,1]$. Then $p=[1+(d-1)v]/d$. Choose as vectors the columns of the positive square root of the Gram matrix and read the row index. Its diagonal gives exactly the stated success. At $d=2,v=1/2$, the return probability is 0.75 and the readable guess probability is about 0.933013. A perfect orthogonal record reduces the return to $1/d$. Losing coherence alone does not establish that somebody measured the label. This limits a record readable by that environment **at the time of the return**, with the stated quantum operations. A hidden description outside those premises, or a record coherently erased before testing, is not excluded.

### Physical adverse controls

The [calculation](coherent_study.py) builds the sectors independently by adjoining spins and by finding the kernel of total raising followed by lowering. It compares sector projections, basis orthogonality, Bell returns and full-copy controls for six common rotations at each size through eight. Maximum numerical residual was $2.34\times10^{-15}$ or less. This is a numerical cross-check. The algebra covers arbitrary rotations. For the chosen three-spin encoding at identity, rotating just the first spin by $\pi$ about $z$ left return probability $1/9$. Interchanging the first two spins left a numerical probability below $10^{-30}$. The ordering and common motion are essential. No general immunity to individual disturbances follows.

## Looking for a route under a total spin budget

Each contact sends a fresh block to **one** chosen address and retains only a pass or fail after the joint test. Any failure rules out that address as ideal. Other addresses need not be honest. No coherent data survive between contacts. A null device can remember past trials, but must be measure-and-prepare conditional on the past for each newly independent input. Tests have perfect completeness per block. In particular, we do not encode across addresses or retain partial quantum evidence.

With $m$ remaining possibilities and $b$ transmitted spins left, let $W$ be the smallest worst-case probability of leaving any route possible. Then $W(0,b)=0$, $W(m,b)=1$ for $b<3m$ and positive $m$, and otherwise
$$
W(m,b)=\min_{3\le n\le b}
\frac{(d_n-1)W(m-1,b-n)+W(m,b-n)}{d_n}.
$$
Failure removes one possibility, so acceptance is always the worse outcome. The single-block upper and lower bounds apply conditional on each prefix. Any surviving route could have produced all its passes. This proves the recursion for that restricted interface. With fixed $n$, compare against fewer than $m$ failures in $\lfloor b/n\rfloor$ trials with failure probability $1-1/d_n$.

| Ports | First 1% budget, adaptive sizes | First block | Best repeated-size budget |
|---:|---:|---:|---:|
| 1 | 11 | 11 | 11 |
| 2 | 20 | 8 | 24 |
| 3 | 29 | 6 | 32 |
| 4 | 37 | 6 | 42 |
| 8 | 68 | 6 | 72 |

At two ports the optimal survival at 20 spins is $139/14256$, versus $797/55440$ at 19. Exact forward branch counts checked the backward optimization. Eleven spins give $d_{11}=165$ by the dimension formula. The explicit matrix trials stop at eight spins. These counts omit the protected reference of dimension $d_n$, preparing entanglement, a sector and Bell measurement, joint transport, clocks, feedback, losses and reset. The result uses a trusted apparatus and a quantum state model. It is not a device-independent test or evidence of elementary volition.
