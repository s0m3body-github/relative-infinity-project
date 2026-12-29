# Tests that separate a count from a coherent history

[Return and access theorem](bounds.md) · [Paired inputs](imprintmeter.json) · [Isolated references](imprinthidden.json)

## Same estimate, different disturbance

With all matching halves available, the nearest-shift overlap of the sine pointer equals $\cos(\pi/(2b+2))$. Change the sign of every other initial amplitude. This preserves **every display probability** on basis trials. It negates the overlap and almost destroys the coherent return. A calibration run checking the reported counts alone misses this.

| n | b | Sine J | Flat J | Alternating J |
|---:|---:|---:|---:|---:|
| 8 | 1 | 0.504343 | 0.510590 | 0.010611 |
| 1,024 | 128 | 0.966185 | 0.929759 | $2.54\times10^{-9}$ |
| 4,096 | 512 | 0.990892 | 0.964774 | $2.01\times10^{-11}$ |

The sine preparation can lose to a flat one on J. It optimizes nearest-neighbor overlap for a translated pointer of this support by the top eigenvector of the path with off-diagonal entries $1/2$. For a sharp count, independent rotations give $J=\sum_k [2^{-n}\binom nk]^2=4^{-n}\binom{2n}n$. The [calculation](meter.py) checks convolution against the distribution of the difference of two binomial counts. Full amplitudes through five pairs check both the local and joint tests.

For an arbitrary valid meter, at least one adjacent overlap along any nested chain of weights $0,\ldots,n$ is at most
$$
\frac{\cos(\pi/(2b+2))}{\cos(\pi/(n+2))}.
$$
Here overlap means its real part. Resolve each vector by applying the square roots of the report effects into separate outcome spaces. Inner products sum back to the original. Each outcome is supported on at most $2b+1$ consecutive weights. Multiply the kth vector by $q_k=\sin(\pi(k+1)/(n+2))$. The path eigenvalue bound in each outcome space controls the sum of neighboring inner products by $\cos(\pi/(2b+2))$ times the squared norms. Sum over outcomes, use unit normalization and divide by $\sum q_k q_{k+1}=\cos(\pi/(n+2))\sum q_k^2$. This controls a weakest edge. It does not bound the average by the same number.

A separate one-bit control on odd n records either majority or parity perfectly. Both balanced reports give $J=1/2$. On a uniformly sampled edge the mean overlap is zero for parity and $1-\Pr[\operatorname{Bin}(n-1,1/2)=(n-1)/2]$ for majority. Thus even the combination of display size and joint return can hide the response of one later reader. These reports have different semantics from the bounded count.

## No reference contacts

Let $f(z)$ denote the translation-invariant overlap with the zero word. The Fourier coefficients
$$
p_u=2^{-n}\sum_z(-1)^{u\cdot z} f(z)
$$
are nonnegative eigenvalues of the Gram matrix divided by $2^n$. They sum to one. In particular $p_0=J$. Multiply each record by the sign $(-1)^{u\cdot x}$. It preserves every orthogonality used in the [packing argument](bounds.md), and the squared mean becomes $p_u$. Thus each $p_u\le1/L$. With $\bar f$ the mean of $f(e_i)$, subadditivity of Shannon entropy and concavity of binary entropy give
$$
\log_2 L\le H(p)\le\sum_i h_2\left((1-f(e_i))/2\right)
\le n h_2\left((1-\bar f)/2\right).
$$
This constrains mean local return $(1+\bar f)/2$ separately from J. A high score on one pair does not ensure high probability of returning all pairs.

Two transparent devices give lower benchmarks.

* Measure $n-2b$ positions exactly by the [two contacts](contact.md). Add b for the unmeasured part. Then $J=2^{-(n-2b)}$ and $\bar f=2b/n$.
* Prepare a coherent superposition of bit strings supported on Hamming weights at most b. XOR in the input and output signal at each site. A basis operation word x simply translates that state by x. Read the weight of the noisy word, which differs by at most b. Uniform amplitudes maximize J **within this family** by Cauchy–Schwarz and give $V_n(b)/2^n$. Optimizing mean edge overlap within radial states instead gives the largest eigenvalue of the tridiagonal matrix with zero diagonal and off-diagonal $\sqrt{(k+1)(n-k)}/n$ for $0\le k<b$, by counting edges between weight shells.

## An observer or an uninformed disturbance?

There is a stronger analytical consequence of the same Fourier calculation. Keep the references isolated and allow any product of rotations $U_j=\cos(t_j)I+i\sin(t_j)X$ in the slots. An external examiner may supply an arbitrary entangled signal, retain other references and perform arbitrary later processing on the returned system. Exclude all access to the meter, including feedback from its record.

Expand $U=\bigotimes_j U_j=\sum_x c_x X^x$. After discarding the meter, the interference term for words x and y is multiplied by $f(x\oplus y)$. A device can instead draw u with the **one fixed distribution** $p_u$ above, conjugate U by $Z^u$ and ignore the slots' responses. Its coefficient on the same interference term is
$$
\sum_u p_u(-1)^{u\cdot(x\oplus y)}=f(x\oplus y).
$$
Thus the two channels agree for every choice of angles and input, including spectator references. The random signs can be supplied before the trial. Their distribution describes the apparatus and carries zero information about the actual word. A calibrated history meter and a blind disturbance can agree on **every later signal test** in this class. This statement concerns the single invocation with its stipulated initial ancillas. Reusing an environment or letting a report control a later contact changes the experiment.

The restriction to isolated references matters. For a sharp count with both partners accessible, words 01 and 10 leave the same pointer. Words 00 and 11 leave orthogonal pointers. Both pairs have XOR 11. On two equal coherent rotations the Bell-basis density matrix retains one cross term and loses the other. No blind mixture of these Z conjugations does that. More general uninformed mechanisms are not excluded. This corollary followed the access calculation and had no separate prospective trial.

## Finite upper certificates

Symmetrize f over coordinate permutations. This preserves J and mean edge overlap. The variables $f_j$ at weights $1\le j\le 2b$ obey $|f_j|\le1$ and $Af\le\mathbf1$, where
$$
A_{w j}=-\sum_i(-1)^i\binom wi\binom{n-w}{j-i}.
$$
These are precisely the Fourier nonnegativity tests after fixing $f_0=1$ and setting higher weights to zero. For any rational vector $y\ge0$,
$$
a^T f\le\mathbf1^T y+\|a-A^T y\|_1 .
$$
Use $a_j=\binom nj$ and add one then divide by $2^n$ for J. Use $a_j=\mathbf1_{j=1}$ directly for the edge. The [solver](hidden.py) uses a floating-point optimizer only to propose y. The saved sparse multipliers, residual penalties and upper bounds are rational. Feasibility in this relaxation alone provides no readable meter.

There are 128 such checks and 6,897,300 explicit word pairs. The very small returns are sensitive to underflow. In particular the 4,096-site uniform-ball return at b = 512 is strictly positive even though the float rounds to zero. Use the exact volume ratio or the stored base-two logarithm. The related literature on [gentle measurement](https://www.scottaaronson.com/papers/dpgentle.pdf) motivates stating exactly which inputs and which later tests have to survive. No mathematical priority is asserted.
