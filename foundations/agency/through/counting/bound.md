# Why contact order cannot rescue a precise count

[Overview](README.md) · [Registered prediction](protocol.md) · [Exact checks](countingwindow.json) · [Constructions](blocks.md) · [Failures allowed](risk.md)

## The physical restriction

Issue n maximally entangled signal and reference pairs. Keep every reference out of reach throughout the audit. Each signal has its own slot. A circuit may use arbitrary memory and fixed processing before, between and after its single uses of the slots in a fixed order. This includes sites used simultaneously. The observer retains an actual separate report. No input wire contains the slot name or the examiner's preparation. There is no postselection.

A basis trial inserts I or X at each site. Write x for the word and $|x|$ for its weight. Require the exact intended pairs back, and an integer report y satisfying $\bigl|y-\lvert x\rvert\bigr|\le b$ with certainty on **every** word, where $0\le 2b<n$. These are two separate requirements. A second trial uses the same apparatus with all slots set to $P=(I+iX)/\sqrt2$. Undo the intended P operations only. J is the chance of restoring the whole product of Bell pairs, ignoring the report. The proof never assigns a classical history to this coherent trial.

## Encode every placement in one polynomial

Retain unused systems in a purification. Purity and the inaccessible partners imply the circuit realizes
$$
\psi\longmapsto X^x\psi\otimes m_x
$$
for **every** signal input $\psi$, with one unit vector $m_x$ including all garbage. Expand the Bell input in the untouched partners' basis and equate the coefficients to see this. Phases of different executions belong to the vectors. On the coherent trial expand each P linearly. The orthonormal Bell words give the [joint projection](../imprint/bounds.md)
$$
J=\big\|2^{-n}\sum_x m_x\big\|^2.
$$

There is a short way to constrain this sum without enumerating controllers. In a proof trial put the signal input in the common +1 eigenstate of all X operations. Insert
$$
U(z)=\tfrac12(1+z)I+\tfrac12(1-z)X
$$
at each site. Its eigenvalues are 1 and z. When $|z|=1$ the circuit is norm-preserving. By linearity in each single use the signal factors out, leaving
$$
F(z)=2^{-n}\sum_x(1-z)^{|x|}(1+z)^{n-|x|}m_x,
\quad \|F(z)\|=1\ \ (|z|=1),\quad J=\|F(0)\|^2.
$$
This auxiliary polynomial uses the same operations on every input. No trial with a nonunitary gate is needed in the laboratory. Equivalently, the [ordered reflection representation](../imprint/sequence-results.md) gives factors $Q_j+z(I-Q_j)$ with orthogonal projections $Q_j$. A free second call or access to a reference invalidates a step of this argument.

## Reports impose zeros

Apply the positive square roots of the report effects to F, placing each component $F_y$ in a separate space. This preserves the sum of squared norms. The integral of that sum around the circle, normalized by $2\pi$, is one. Equivalently the squared coefficient norms sum to one by Parseval. Write $\|p\|_2$ for this circle norm.

Only weights between $y-b$ and $y+b$ can contribute to $F_y$. If the window extends beyond the possible weights, enlarge its intersection with them to a full window centered at some integer $b\le y'\le n-b$. Use y for that center below. With $L=y-b$ and $R=n-y-b$, every scalar coordinate is
$$
p(z)=(1-z)^L(1+z)^R h(z),\qquad \deg h\le 2b.
$$
Zero coefficients and empty reports cause no difficulty. The constant term is $h(0)$. We claim
$$
|p(0)|^2\le C_y\|p\|_2^2,\qquad
C_y=\frac{\binom n b\binom n y}{\binom{2y}{y}\binom{2n-2y}{n-y}}.
$$
The ratio $C_{y+1}/C_y=(2(n-y)-1)/(2y+1)$ shows that the largest coefficient occurs at the middle. Sum the scalar inequalities across coordinates and reports to obtain the **universal ceiling**
$$
J\le C_{\lfloor n/2\rfloor}.
$$
For even n this equals $\binom n b/\binom n{n/2}$. The scalar relaxation permits polynomials that may fail to arise jointly from an instrument. We make no general finite equality claim.

## Deriving the scalar coefficient

Set $h(0)=1$. Real coefficients minimize the squared norm since the weight is invariant under conjugation. For $b=0$ integrate $(2-2\cos t)^L(2+2\cos t)^R$ directly with the beta integral. For $b>0$ put $x=\cos t$ and write
$$
e^{-ibt} h(e^{it})=A(x)+i\sin(t) B(x).
$$
If the last coefficient of h is u, the coefficients of $x^b$ in A and $x^{b-1}$ in B are $2^{b-1}(1+u)$ and $2^{b-1}(u-1)$. Their lower coefficients vary freely, by pairing each positive and negative frequency. The circle norm becomes the sum of squared norms of A and B on $[-1,1]$ in the weights
$$
\frac{2^{L+R}}\pi (1-x)^{L-1/2}(1+x)^{R-1/2}
$$
and that same weight times $1-x^2$. For a fixed leading coefficient the minimizing monic shape is the orthogonal polynomial of the indicated degree, by Pythagoras.

For reproducibility, the squared monic norm in weight $(1-x)^\alpha(1+x)^\beta$ at degree k, from the [NIST Jacobi norm and leading coefficient](https://dlmf.nist.gov/18.3#T1), is
$$
H_k(\alpha,\beta)=
\frac{2^{2k+\alpha+\beta+1}\Gamma(k+\alpha+1)\Gamma(k+\beta+1)\,k!\,\Gamma(k+\alpha+\beta+1)}
{(2k+\alpha+\beta+1)\Gamma(2k+\alpha+\beta+1)^2}.
$$
Use $D=2^{n-2}/\pi$, $a=D H_b(L-1/2,R-1/2)$ and $c=D H_{b-1}(L+1/2,R+1/2)$. The minimum over u of $a(1+u)^2+c(1-u)^2$ is $4ac/(a+c)$. Since $a/c=b/(n-b)$ this equals
$$
\frac{4^n\Gamma(y+1/2)\Gamma(n-y+1/2)b!(n-b)!}{\pi(n!)^2}
=\frac1{C_y}.
$$
This proves the claim without relying on numerical polynomial fitting.

## What was challenged independently?

The [rational calculation](window.py) projects the constant onto the span of the actual count polynomials by eliminating their Gram matrix. A second method forms the endpoint factor and recursively orthogonalizes its shifts. The reverse of the previous minimizing coefficient list, shifted by one, is perpendicular to all the old interior powers by reflection symmetry of the real Toeplitz Gram matrix. Subtracting its projection gives the next minimizer. Both methods agree on 679 small windows. The second covers 17,363 windows through n = 64 including 8,945 with even differences between the endpoints, where the closed formula applies directly. The maximal bound was checked against 16,542 individual report choices including clipped windows.

At zero tolerance the reflection representation strengthens the result to $J=2^{-n}$. Distinct weights are already orthogonal. For two distinct equal-weight words, cancel their common suffix and swap the last differing bit between them by the self-adjoint reflection at that site. The resulting inner product compares different weights with a common identity suffix, so it too vanishes. All meter vectors are orthogonal.

Polynomial methods have a long history in [quantum query complexity](https://arxiv.org/abs/quant-ph/9802049). This application asks about coherent return with one use at every site and a separately readable count. The analysis is internal. Whether earlier work gives the same bound remains unreviewed.
