# Two remaining inequalities for a qubit construction

[Proved ceiling](ceiling.md) · [Search code](selection.py) · [Controls](test_ceiling.py)

**Open calculation.** The following two scalar inequalities would suffice to prove the conjectured ceiling $(\sqrt2-1)/4$ for four stations with two binary settings each. We have numerical evidence for two trial functions. Neither inequality has been proved over its whole domain. Failure of a trial function would leave the conjecture open.

## Why real qubits suffice here

Use the [two-observable qubit reduction](https://arxiv.org/abs/quant-ph/0512100) at **every** station. Two projective binary measurements split into common blocks of dimension at most two. Binary effects may first be dilated to projectors. Choose a basis making both measured axes real in each block. One-dimensional deterministic blocks can be embedded in a qubit. Dephasing between blocks leaves the data unchanged. The real and imaginary parts of a pure state give a mixture with the same probabilities for real projectors.

A mixture of completions remains admissible by using the mixture label as shared randomness, with the appropriate conditional weights on each early record. Total variation is convex. It therefore suffices to treat a pure real four-qubit state with real rank-one projectors. This step uses the two-setting restriction on the early side. The [12.132% proof](ceiling.md) has wider scope.

## First check, locality

Write $P(b)=\cos b\,Z+\sin b\,X$ and $P^\perp(b)=P(b+\pi/2)$. In a late branch define the commuting sign observables

$$
K=-Y\otimes Y,\qquad F=P^\perp(b)\otimes P^\perp(c).
$$

Write $k=\langle K\rangle$, $f=\langle F\rangle$, $E=\langle P(b)\otimes P(c)\rangle$, and let $m,n$ be the single means. In a real Schmidt basis $k\in[0,1]$ is twice the product of the Schmidt coefficients. With $x=\cos b\cos c$ and $y=\sin b\sin c$,

$$
E=x+ky,\qquad f=y+kx,\qquad E-mn=kf .
$$

Reflections of a local real basis may flip both $k$ and $f$. An odd function $g$ makes the prescription invariant. For $\gamma=(\sqrt2-1)/2$, try

$$
E'=E-\gamma k g(f).
$$

We use $a=1/\sqrt2$, $z=|f|/a$ and

$$
g(f)=\operatorname{sgn}(f)
\begin{cases}
1-(1-z)^2[1+(2-sa)z],&0\le z\le1,\\
1-h(z-1)^2/2,&1<z\le\sqrt2 .
\end{cases}
$$

The fitted pairs $(s,h)$ are $(2.1,1.3)$ and $(1.9,1.1)$. For both, $0\le\gamma g(f)/f\le1$ away from zero. Indeed $0<2-sa<1$ and the first branch lies between zero and $2z$ in absolute value, while the second lies between zero and one. The new table interpolates between the original and the product table at each setting, preserving positivity and the means. At zero the correction vanishes.

The remaining locality test is

$$
E'(b_0,c_0)+E'(b_0,c_1)+E'(b_1,c_0)-E'(b_1,c_1)\le2
$$

for every $k$ and all four angles. Reversing axes covers every CHSH pattern, so [Fine’s theorem](https://arxiv.org/abs/1403.7136) would then give conditional locality.

## Second check, the change in either early setting

Fix the other early setting and its outcome. Normalize this slice and fix $b,c$. On the changing early qubit, let $\sigma_\pm$ be the subnormalized positive matrices conditioned on the two eigenvalues of $F$. Their traces sum to one. For each of the two early measurement bases $i$ with projectors $P_{ij}$ define

$$
G_i=\sum_j P_{ij}\,g\!\left(
\frac{\operatorname{tr}[P_{ij}(\sigma_+-\sigma_-)]}
{\operatorname{tr}[P_{ij}(\sigma_++\sigma_-)]}\right).
$$

Use zero on branches of zero probability. Since $K$ commutes with $F$, each $\sigma_\pm$ splits into two positive matrices for the two signs of $K$. Write $D_\pm$ for their difference, so $-\sigma_\pm\le D_\pm\le\sigma_\pm$. These matrices are a way to evaluate a quantum expectation. The completion does not give the late settings to the early stations.

The average correction in basis $i$ is $-\gamma\operatorname{tr}[(D_++D_-)G_i]$. The original averaged correlator is independent of $i$. Writing $H=G_0-G_1$, it would therefore suffice to prove

$$
\boxed{\displaystyle
\sum_{\pm}\|\sqrt{\sigma_\pm}\,H\sqrt{\sigma_\pm}\|_1\le 1.}
$$

Indeed $D_\pm=\sqrt{\sigma_\pm}U_\pm\sqrt{\sigma_\pm}$ with Hermitian contractions on the supports. Trace duality bounds the change in the averaged correlator by $\gamma$ times the displayed sum. The slice contributes half that change times its probability to the receiver variation.

The search uses six real parameters. Each normalized matrix has two real Bloch coordinates, one parameter fixes the relative traces, and one angle separates the early bases. For $\sigma=p(I+r_z Z+r_x X)/2$ and $H=tI+h_z Z+h_x X$, the trace norm above is

$$
p\sqrt{(t+r\cdot h)^2+(1-|r|^2)\max(0,|h|^2-t^2)}.
$$

This follows from the trace and determinant of a two-by-two Hermitian matrix. The [matrix test](test_ceiling.py) also evaluates the norms by diagonalization.

## What was searched

The [search](selection.py) maximizes both expressions using differential evolution. For each candidate we tried the full domains, the maximally entangled and low-entanglement restrictions, equal traces and unequal traces. Seeds 8 through 19 and a second set 20 through 31 found no excess above $10^{-8}$. Exact endpoint equalities leave no margin for converting these numerical results into a proof.

Two discarded proposals help check the search. Clipping $f/0.6$ to $[-1,1]$ gives a CHSH score above 2.009 in one test. Using $2af/(a^2+f^2)$ gives a trace-norm sum above 1.035 in another. The [controls](test_ceiling.py) retain those inputs. The first rejects the proposed local table. The second defeats a sufficient bound.

Run `python3 -m repo.publication.diligence.papers.selection` from the repository root for the first set of seeds. For the second, call `selection.search(part, seeds=range(20,32))` for the same cases. A global bound for both expressions for **one and the same** function would close this route.
