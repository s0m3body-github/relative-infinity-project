# How many matching references does the meter need?

[Study](README.md) · [Initial question](protocol.md) · [Restricted comparison](balls.md) · [Partial access prediction](partial.md) · [Ordered contacts](sequence-results.md)

## A single parallel round

Prepare n independent Bell pairs. One member of each pair enters a slot. The auditor can touch r matching partners. The other $N=n-r$ partners are isolated from the auditor until the final examiner tests the return. The auditor can use arbitrary fixed processing before and after **one simultaneous call** to all n slots, with independent ancillas. No operation labels, hidden settings, discarded trials or intermediate calls are available.

* On every binary word $x$ of I or X operations, the examiner must receive the exact intended n pairs. The auditor must have a separate readable estimate of the number $|x|$ of X operations, with absolute error at most b on every trial.
* On a different preparation of the slots, all implement $P=(I+iX)/\sqrt2$. Undo just the intended rotations. Let J be the probability that **all** original pairs pass the Bell test together. The count constraint concerns only the basis trials. Nothing assumes a classical string of realized flips in a coherent rotation.

Include every unmeasured environment in a purification of the circuit. Since the required basis output is pure, each basis call leaves
$$
|B_x\rangle |m_x\rangle,\qquad
|B_x\rangle=(I\otimes X^x)|\Phi\rangle^{\otimes n},
$$
where $X^x$ acts on the signal bits. Absorb phases into the unit meter vectors. A physical measurement on their accessible subsystem gives the report. Disjoint allowed count intervals force orthogonality whenever $\bigl|\lvert x\rvert-\lvert y\rvert\bigr|>2b$.

The coherent trial has output $2^{-n/2}\sum_x i^{|x|}|B_x\rangle|m_x\rangle$ by multilinearity. Projecting on the intended product cancels the phases. Resolving all pairs except i in their Bell basis similarly gives
$$
J=\left\|2^{-n}\sum_x m_x\right\|^2,\qquad
F_i=\frac{1+\mathbb E_x\operatorname{Re}\langle m_x,m_{x\oplus e_i}\rangle}{2}.
$$
Here x is uniform and $e_i$ toggles i. Keeping an extra copy or changing a phase can affect these quantities even if the classical estimates agree.

## Why isolation changes the counting problem

Write $x=(s,z)$ for the visible and hidden positions. With s fixed, the untouched partners of the hidden positions certify the circuit's action on **arbitrary** hidden inputs. Expand their maximally entangled state in the isolated reference basis and equate every coefficient. Including the visible Bell inputs in the first isometry V and keeping every output of the last isometry W gives
$$
W(X^s\otimes X^z\otimes I)V|\psi\rangle
=|B_s\rangle\otimes X^z|\psi\rangle\otimes |m_{s,z}\rangle.
$$
Compare z and w with arbitrary input vectors. Cancellation of W and the visible gates gives
$$
V^\dagger (I\otimes X^{z\oplus w}\otimes I)V
=X^{z\oplus w}\langle m_{s,z},m_{s,w}\rangle .
$$
Thus the Gram matrix at fixed s depends only on the XOR difference. For distinct s the intended visible outputs are orthogonal. No such inference follows for a cross term. In [117 adverse circuits](imprintpartial.json) we used a phase controlled by a visible bit and a noisy hidden report. In 77, extending the XOR claim across visible sectors fails.

### Too many inaccessible positions

Suppose $N>2b$. Compare the hidden word of zeros with a word of weight greater than $2b$. The count forces orthogonality. Translation now makes **every** pair at distance greater than $2b$ orthogonal, even two words of the same weight.

Let $V_N(d)=\sum_{j=0}^d\binom Nj$. Greedily choose a word and delete all words within distance $2b$, repeating until exhausted. Also consider the two complementary endpoints alone. There is a set of at least
$$
L=\max\{2,\lceil 2^N/V_N(2b)\rceil\}
$$
orthogonal records. This bounds the dimension of the full meter including garbage, independently of its displayed alphabet. At fixed s put $\mu_s=\mathbb E_z m_{s,z}$. Every translate of the chosen set is orthonormal. Average the translated set's mean over all translations to get $\mu_s$. Convexity of squared norm twice yields
$$
J\le\mathbb E_s\|\mu_s\|^2\le 1/L .
$$
At $r=0,b=n/8$, this is exponentially small. The [restricted controls](restricted.md) give the spectral, local and finite arithmetic checks.

### Near the threshold

Suppose $N\le 2b$ and set $R=2b-N$. At each s choose hidden endpoint $e_s$ of all ones when $2|s|>r$ and all zeros otherwise. Translation of a row of the Gram matrix gives
$$
\langle m_{s,e_s},\mu_s\rangle=\|\mu_s\|^2,
\quad\text{hence}\quad
\|2\mu_s-m_{s,e_s}\|=1.
$$
Pair each s with its complement. Write $d_s=\bigl|2\lvert s\rvert-r\bigr|$. Whenever $d_s>R$, the aligned endpoints have total counts separated by $N+d_s>2b$. Their two unit vectors are orthogonal and their mean has norm $1/\sqrt2$. The remaining two reflected vectors have mean norm at most one. Since each $\mu_s$ is half endpoint and half reflection, averaging and using the triangle inequality gives
$$
\sqrt J\le 1-\tfrac12(1-1/\sqrt2)
 \Pr\{|2K-r|>R\},\qquad K\sim{\rm Binomial}(r,1/2).
$$
A tie at half the visible bits contributes no tail. This proof allows all physically permitted cross-sector overlaps.

### What changes with count failures?

Keep exact transparency. Permit probability at most $\epsilon<1/2$ of exceeding b **on each word**. For disjoint valid intervals, coarse-grain the measurement to acceptance of the first interval. Its two probabilities are at least $1-\epsilon$ and at most $\epsilon$. Cauchy–Schwarz on the accepted and rejected parts bounds the absolute overlap by $o=2\sqrt{\epsilon(1-\epsilon)}$. Replace $1/\sqrt2$ by $\sqrt{(1+o)/2}$ in the endpoint proof. Each translated set's squared mean is at most $o+(1-o)/L$. Thus the sharp asymptotic threshold below still holds at any fixed such $\epsilon$, although the exponential upper bound no longer follows. These estimates do not cover errors in the output pairs.

## A construction with access

For each visible pair, reversibly compute the parity of the two computational bits into scratch, use it to increment a common pointer and uncompute the scratch. On each basis trial the Bell parity is certain. The two halves must be brought together or coupled by charged communication. No history of positions need remain in scratch.

For permitted visible error w, put $l=2w+1$ and prepare amplitudes
$$
a_j=\sqrt{2/(l+1)}\sin(\pi(j+1)/(l+1)),\quad j=0,\ldots,l-1.
$$
Use $r+l$ positions, so no occupied amplitude wraps around. A visible count k translates the pointer by k. Read final position minus w. The nearest-shift overlap is $c=\cos(\pi/(l+1))$ by the sine recurrence. Joint return on these r positions is the squared norm of the convolution of a with the fair binomial count distribution.

The squared distance between shifts k and h is at most $2(k-h)^2(1-c)$ by telescoping in the zero-padded space. Two independent fair counts satisfy $\mathbb E(K-H)^2=r/2$, so the return is at least $1-r(1-c)/2$. Ignore N hidden positions and add $\lfloor N/2\rfloor$ to the answer, leaving $w=b-\lceil N/2\rceil$ when $N\le2b$. When $N>2b$, read $N-2b$ hidden positions exactly using two contacts each, ignore the rest and use a sharp visible count. Each such exact hidden read costs a factor of two in J. This is one achievable design.

**Threshold.** Let n grow through multiples of eight and $b=n/8$. The best attainable J tends to one if and only if
$$
\frac{r-3n/4}{\sqrt n}\longrightarrow+\infty .
$$
Indeed, a divergent positive margin leaves $w/\sqrt r\to\infty$ in the construction. Conversely any subsequence with $N>2b$ has a constant gap. On any remaining subsequence with bounded normalized margin, $r\ge3n/4$ and $R/\sqrt r$ stays bounded. The binomial central limit theorem keeps the tail bounded away from zero. The same proof works with any fixed error fraction strictly between zero and one half, centering the margin at $n-2b$.

### A different coherence test

A controlled superposition of just all I and all X, keeping the controlling qubit isolated, tests the extremes directly. Uncompute the ideal controlled operations and test the original equal superposition. At zero count failure and $2b<n$ the records are orthogonal, so return is exactly one half regardless of reference access. High J on independent rotations says little about this future intervention. Access to an external controlling qubit is a change in the examiner's preparation, never a free label for the auditor.
