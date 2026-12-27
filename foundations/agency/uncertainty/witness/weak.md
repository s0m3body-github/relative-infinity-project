# Can an observer carry a long history of weak repairs?

[Overview](README.md) · [Prediction](scope-plan.md) · [Local calculation](local.json) · [Channel calculation](scope.json) · [Sequential check](compress.json)

## Same small rotation on all rails

Use the [conditional address vectors](records.md) for a known common angle $t$ on all seven rails. The zero codeword and seven weight-four words give

$$
u_0=(e^{-7it/2}+7e^{it/2})/8,\qquad
u_{j>0}=(e^{-7it/2}-e^{it/2})/8 .
$$

Indeed each nonzero character of the three-bit code labels sums to zero over the eight words. In the basis of address zero and the normalized sum of nonzero addresses, $u=(u_0,\sqrt7u_1)$ and $v=(\overline u_0,-\sqrt7\overline u_1)$. The difference of projectors has zero diagonal and real off-diagonal $2\sqrt7\,\Re(u_0\overline u_1)$. Interference in the negative X direction in this basis attains

$$d=\frac{3\sqrt7}{8}\sin^2(2t).$$

This works with either rotation sign, in contrast to reading a designated address bit for the [two-rail fault](records.md). At 0.2 radians $d=0.15045724$. A computational address measurement still has zero contrast.

With no intervening change of a Z eigenstate, $m$ such repairs produce $u^{\otimes m}$ or $v^{\otimes m}$. Their trace distance is $\sqrt{1-|c|^{2m}}$ for $c=\langle v|u\rangle$. At 81 visits and $t=0.2$ this gives 0.91842 against 0.82809 for majority vote on individual symmetric sign measurements. This comparison leaves adaptive receivers open. During flight the intervening spin interactions matter.

## A small receiver during flight

With mixed inputs, every unconditional four-body state is maximally mixed. After the penultimate address on 0, the local state is a balanced mixture of spin $j$ and its record $u_j$ ($u_0=u,u_1=v$ here). The last controlled phase acts trivially on this diagonal spin mixture with an independent mixed partner. The X quarter turn and final repair produce an equal mixture of

$$
\sum_{k=0}^1 (R_x)_{kj}|k\rangle |u_j\rangle |u_k\rangle .
$$

Write $A=uu^\dagger$, $B=vv^\dagger$, $C=uv^\dagger$. Contracting with the terminal spin's X, Y, Z observables respectively gives

$$
(A-B)\otimes i(C-C^\dagger)/4,\qquad
-(A-B)\otimes(C+C^\dagger)/4,\qquad
(A+B)\otimes(A-B)/4 .
$$

The trace norms give the optimal prediction contrasts. Here $\|A-B\|_1=2d$. On the span of $u,v$ the two Hermitian cross terms have determinant $-d^2$ and trace of magnitude $2|\Im c|$ or $2|\Re c|$ respectively. This yields

$$
D_X=d\sqrt{1-(\Re c)^2},\qquad D_Y=d\sqrt{1-(\Im c)^2},\qquad D_Z=d .
$$

Independent measurements of the factor signs followed by multiplying their outcomes suffice. These are three alternative questions. The apparatus does not receive simultaneous definite values of all three spin components.

## Eight working qubits for a calibrated history

The complete repair memory is the environment of the four-spin channel when every ancilla starts pure and no copies escape. Purify all four inputs by four reference halves. The opposite side of the memory consists of four returned bodies and four references. Its normalized state $R$ is the channel's Choi matrix. By Schmidt decomposition the optimal contrast for one Pauli $P$ is

$$
\left\|\sqrt R\,O\,\sqrt R\right\|_1,\qquad
O=P^T\otimes I\quad\text{or}\quad I\otimes P
$$

for preparation and return respectively. Transposition on the first input implements remote preparation by a Bell half. The final transpose on the other side of a purification leaves the norm invariant. [Two independent channel contractions](scope.py) propagate matrix elements or pull observables backwards. This optimization grants joint access to the actual coherent memory, including its phases. An observer denied part of the purification cannot assume the same optimum.

**Sequential construction.** In both fault families the three address bits occupy a known two-dimensional subspace. Move it unitarily to a single bit and release the two definite blanks. For each prefix stack the $16\times16$ branch operators as rows of a matrix $A$, one column per ordered output/input pair. Start with one row, the flattened identity. Left multiply each operator by the crossing gate, then by each of the two new conditional factors to append one bit. Factor the resulting stack $A=UR$ by thin QR. Rotating the enlarged memory by the adjoint of a unitary completion of $U$ retains $R$ and factors out blank space. There are at most 256 columns. Eight persistent qubits and one incoming effective bit suffice for every prefix. The matrices are calculated from the known circuit before the unknown input is supplied. No branch label needs to be measured.

**Why eight can be necessary.** For $|c|<1$ the two address columns are independent. The span of conditional operators on each emitting site is therefore exactly the span of I and Z. Propagate each potential Z forward through the subsequent crossings, ignoring global phases. Up to the ideal motion, the branch span consists of the reachable orthogonal Pauli products. [Exact enumeration](compress.py) gives dimensions 1, 4, 16, 64, 64, **256** from launch through meeting 5. All subsequent prefixes keep dimension 256. For the purified input the memory has this same Schmidt rank. Lossless storage preserving every correlation and returning all other slots to fixed blanks requires at least eight qubits. At $|c|=1$ the rank is one. An approximate memory or a single binary prediction has a different cost.

This uses the principle of [sequential coherent discrimination studied by Blume-Kohout, Croke and Zwolak](https://arxiv.org/abs/1201.6625). The construction charges the coherent working space. It assumes event-order delivery, ideal rotations on up to nine effective qubits, a separate control programme, full preparation knowledge apart from input spins and the final joint measurement. The ring does not automatically deliver the registers in that order. The [ten-slot decoder](records.md) instead has a specified spatial delivery and a smaller task. With randomized hidden signs the eight-qubit result applies conditional on known signs. Their mixture can occupy the full record space.

## Results and numerical limits

Twelve periods with the common 0.2-radian rotation give original Bell return 0.44903815. On the launch X task the optimum contrast from all retained emissions grows from 0.00549 after one period to 0.63935 after twelve. The terminal X score at twelve is:

| Receiver | Contrast | Success at equal priors |
|---|---:|---:|
| Conventional addresses only | 0 | 50% |
| Last two addresses on 0 | 0.022930 | 51.15% |
| All coherent addresses | 0.641910 | 82.10% |

The [first method](scope.json) clips negative roundoff eigenvalues before taking square roots. At zero rotation the true contrast vanishes, but the X estimate was $1.24\times10^{-8}$. At $t=0.001$ it gave $9.37\times10^{-9}$. The [sequential method](compress.json) works on amplitudes directly. It returned zero at zero rotation and approximately $1.42\times10^{-10}$ at 0.001. Across both incoming basis orders, all six contrasts differed by less than $4.4\times10^{-14}$ between orders. Channel, normalization and sampled QR residuals were below $4.9\times10^{-13}$. No interval bound on tiny nonzero contrasts follows. The [hidden sign counts](choices.md) use binary arithmetic independently of small numerical eigenvalues.
