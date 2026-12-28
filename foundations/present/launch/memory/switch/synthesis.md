# Making a position spring sensitive to momentum

[Prediction](spectrum-plan.md) · [Construction](spectrum.py) · [Evidence](spectrum.json) · [Earlier kinetic step](../work.md)

A sudden change of spring stiffness measures a quadratic form in the positions at one instant. A mass travelling along a sequence of springs can respond to their motion. That offers a way to remove the explicit momentum terms of the earlier switch. Here is the precise restriction and a constructive converse.

## Which quadratic readings are possible?

Let $Q_j=\nu_jq_j$, $\nu_j=j/4$, $x=(Q_1,p_1,\ldots,Q_8,p_8)$ at release. The mechanical part of the track potential is $-\epsilon Q^TB(u)Q/2$, with $u=s/\ell$. The matrix $B$ is spatially fixed and symmetric. Both ends are off. Take a forward traversal, with nonzero incident kinetic energy and empty transit time $8\pi$. With small enough $\epsilon$ the mass crosses and all coordinates depend smoothly on the strength.

**Claim.** The possible first derivatives of outgoing kinetic energy are exactly $x^TAx/2$ with $A$ symmetric and each diagonal two by two mode block of trace zero. The potential can have zero slope at both ends. This includes arbitrary products between the position of one spring and the momentum of another.

The work integral already contains the factor $\epsilon$. In its derivative at zero we may therefore use free motion and constant speed. If $F(u)x$ is the eight-vector with entries $Q_j\cos(2\pi ju)+p_j\sin(2\pi ju)$, then

$$
A=\int_0^1 F(u)^T B'(u) F(u)\,du.
$$

On a diagonal block the trace integrates to $B_{jj}(1)-B_{jj}(0)=0$. This necessity holds at any empty speed. It excludes a first-order response to the phase-independent energy of a single mode. It leaves 128 independent coefficients out of 136.

For sufficiency, write the desired block in rows $j$ and columns $k$ as $\begin{pmatrix}a&b\\ c&d\end{pmatrix}$, with $j\le k$. For entry $B_{jk}$ let $C_n,S_n$ denote the integrals of its derivative against cosine and sine at frequency $n$ in turns per track. Multiplying out two free rotations gives the following assignments.

| Frequency | Cosine moment | Sine moment |
|---|---:|---:|
| $k-j$, only when $k>j$ | $a+d$ | $b-c$ |
| $k+j$ | $a-d$ | $b+c$ |

On a diagonal block $d=-a$ and $c=b$, so the second row alone suffices. Use the same scalar entry for $B_{kj}$. Set other moments through 16 to zero. Set $C_{17}=-\sum_{n=1}^{16} C_n$ and $S_{17}=0$. Now use

$$
B_{jk}(u)=\sum_{n=1}^{17}
\frac{C_n\sin(2\pi nu)+S_n[1-\cos(2\pi nu)]}{\pi n}.
$$

Orthogonality gives the prescribed moments. Frequency 17 cannot enter any free product, and enforces $B'(0)=B'(1)=0$. Both endpoints have $B=0$. This proves the claim. The code bounds each entry by the sum of $(|C_n|+2|S_n|)/(\pi n)$ and requires the Frobenius norm of these bounds for the implemented perturbation to be below one. This keeps the stiffness positive at every point.

A separate check averages $F^TB'F$ at 64 equally spaced points. Frequencies are integers with magnitude at most 33, so this integrates every term exactly before floating-point error. The [basis test](test_spectrum.py) exercises every symmetric coordinate after trace removal. For the two actual targets and both directions, reconstruction differed by less than $6\times10^{-17}$. At gains $\pm10^{-4}$ a centred difference in the coupled trajectories reproduced the first derivative within 0.000075 work units on the earlier flights.

## Reversing travel

Write $D$ for momentum reversal, diagonal with entries $1,-1,\ldots,1,-1$. Since $F(1-u)=F(u)D$, traversing the profile backwards with the same incoming oscillator state realizes $-DAD$ at first order. This reverses the even part and keeps the odd part. Negating the entire potential realizes $-A$ instead. The incoming mass sets a direction. The static position law is even under simultaneous momentum reversal. Reversing the entire history would also require the correct outgoing state as new input.

## The finite test

Remove the trace before training on the [same coarse releases](../work.md), keep the penalty and quantization, and remove any trace reintroduced by rounding. Set gain to 1/4. The mass exchanges work throughout its actual transit, with no supplied trajectory. On 128 new starts the first-order form gave 123 correct, one unresolved. The physical track gave **110 correct, two unresolved**. Four temporary sections on the same starts gave 96 correct, four unresolved. The forecast required 112 and an improvement. The improvement held and the threshold failed. On 16 selected releases the correct count was ten at both 1/64 and 1/128. One unresolved reading became a wrong sign.

| Control on the earlier 128 work trials | Correct | Unresolved |
|---|---:|---:|
| Nominal track | 111 | 1 |
| Remove traces after the old fit | 108 | 1 |
| Half gain | 119 | 6 |
| Twice the gain | 93 | 0 |
| Reverse traversal | 60 | 0 |
| One tenth kinetic energy, same empty duration | 111 | 0 |
| Speed −1% / +1% | 102 / 84 | 5 / 7 |
| Speed −5% / +5% | 64 / 76 | 0 / 1 |

A mode-energy-only target projects to zero, with all 128 unresolved. The static profile encodes frequencies, the empty transit and the fitted matrix. Removing explicit momentum dependence therefore costs a tuned track. The linear result concerns the derivative at zero strength. At finite strength the signal changes the mass speed, and the springs change their motion. The sign of a small reading can change even when energy conservation is excellent. This is the reason for the [opposite-contact experiment](balance-plan.md).
