# Can we bound how much another observer knows?

[Overview](README.md) · [Prediction before the check](reference-plan.md) · [Exact brackets and simulation](reference.json) · [Moving probes](access.md)

A detector passes the [two fixed menus](settings.md) exactly when its replies identify the seven settings. A second physical test can bound its success even if it has access to a moving record and can coordinate all its probes. This test assumes ordinary quantum mechanics, protected references and a trusted final choice of measurement.

## The two experiments must have the same past

Let $B$ be the $n$ returned spins. Start each as half of a Bell pair with an isolated reference in $R$. Allow an arbitrary physical history on the rings and apparatus. All other retained records available to the guesser form $E$. Use two possible tests of **the same joint state**.

* On one occasion read the returned spins in X. Compare the word with a single guess obtained from $E$, committed without access to the actual readings or references.
* On another, measure Bell return with $\Phi_i=|\Phi^+\rangle\langle\Phi^+|_{R_iB_i}$, where $|\Phi^+\rangle=(|00\rangle+|11\rangle)/\sqrt2$. Record either the sum of the individual miss probabilities or the probability of at least one miss.

The guess can include ancillas, shared memory and feedback acquired before separation. If a probe can act again on the rings after making a provisional prediction, keep a record of the committed reply or include that later interaction before the common cut. Otherwise the tests may concern different states. The guesses can be biased. No independence of the errors or restriction on the dimension of $E$ is needed.

This is an ensemble statement. It supplies neither sampling confidence for a finite set of trials nor a way to verify the choice of test is hidden. In particular a prearranged sequence of measurements known to the apparatus invalidates the comparison. The reference can itself reveal a perfect return by an X read if the guesser can touch it.

## Sharp bound

Let $L=\sum_i(I-\Phi_i)$ or $L=I-\prod_i\Phi_i$ respectively, $D=\langle L\rangle$ and $d=2^n$. For a binary word $z$ put $w(z)=|z|$ (number of ones) for the sum or $w(z)=\mathbf 1_{z\ne 0}$ for the joint test. For every $a>0$, the probability $p$ of guessing the complete returned word obeys

$$
\boxed{p\le (D+a)\,\frac{1}{d}\sum_z\frac{1}{a+w(z)}}.
$$

**Proof.** Measure the guessing apparatus first. This leaves subnormalized states of $RB$ indexed by the guessed word $g$. Their sum is the same reduced state tested for Bell return. Let $P_g$ project $B$ onto X word $g$, leaving $R$ unconstrained. For $A=aI+L$, a positive definite operator, Cauchy–Schwarz gives

$$
\langle v|P_g|v\rangle \le \|P_g A^{-1}P_g\|\,\langle v|A|v\rangle
$$

by applying $P_g A^{-1/2}$ to $A^{1/2}v$. To evaluate the norm, compress each pair to $B_i=g_i$ in the X basis. Its Bell projector becomes one half the matching X projector on $R_i$. The complementary projector becomes identity minus that operator. The joint spectral resolution of $L$ thus compresses to diagonal matrices in the X basis of $R$. A matching reference coordinate gives equal weights on a success and a miss. A mismatched coordinate forces a miss. The function $1/(a+w)$ decreases with the number of misses, so the largest eigenvalue occurs when all reference coordinates match. It equals the displayed average. Sum the inequality over all components and guesses.

**Equality through physical contacts.** Use independent copies of the four-body orbit and a common preparation of $n$ co-moving probes, one attached to body 3 on each ring. Give their computational basis amplitudes the values

$$
c_z=\frac{1}{a+w(z)}\left[\sum_y(a+w(y))^{-2}\right]^{-1/2}.
$$

Apply the controlled $X_1,X_3,Y_4$ sequence on each path, with its individual phase correction. Relative to the free evolution, branch $z$ has applied $X^{z_i}$ to each input. A 1 turns the corresponding Bell pair into the orthogonal $(|01\rangle+|10\rangle)/\sqrt2$. Thus $D=\sum_z w(z)c_z^2$. Given the returned X word $b$, the probe amplitudes are $(-1)^{b\cdot z}c_z$. Reading all probes in X gives $p=(\sum_z c_z)^2/d$. Substitution gives equality. The preparation generally entangles the probes before separation. Every contact with a ring is local. The supply of these amplitudes, timing and delivery of all answers remains an experimental assumption.

As $a$ increases from zero to infinity, $D$ rises continuously from zero to the uniform mean of $w$ because the ratio of the weights at a larger and a smaller loss increases strictly. The same holds for $p$ from $1/d$ to 1, for example by differentiating the ratio of the first and second inverse moments and applying Cauchy–Schwarz to the first and third. This yields the sharp guarantee at every upper budget on $D$. Above the uniform mean a perfect guess is already achievable. For the all-pairs test, below this mean, elimination of $a$ gives

$$p_{\max}=(\sqrt{1-D}+\sqrt{(d-1)D})^2/d.$$

For a single pair both tests give $p_{\max}=1/2+\sqrt{D(1-D)}$ on $0\le D\le 1/2$. This is an instance of the general information and disturbance question. [Banaszek's fidelity balance](https://arxiv.org/abs/quant-ph/0003123) treats mean estimation and operation fidelities for a single quantum state. Here the score is agreement with the whole returned X word and the costs are two specified Bell tests. Priority for these bounds has not been established.

## Seven registers and the 1% test

[Exact rational bisection](reference.py) brackets the largest allowed loss for $p\le 0.01$. The two tests report different quantities.

| Loss supplied | Strict lower endpoint of critical loss | Strict upper endpoint |
|---|---:|---:|
| Sum of seven miss probabilities | 0.00039795410230 | 0.00039795410231 |
| Probability of any miss | 0.00013603288340 | 0.00013603288341 |

For example, the sum-test preparation at $a=1/50$ has a mean miss probability of 0.00241966 per spin. It predicts the complete word 2.6850% of the time. Independent optimal one-bit probes at the same individual miss rate reach 1.5057%. Multiplication of single-bit results would miss a permitted physical preparation.

The [computation](reference_study.py) compresses the full shifted inverse on every X word up to four pairs, and contracts all 128 control branches at seven pairs using the spin propagator and the product structure of the separate rings. The rational bracket uses the derivation, independently of numerical diagonalization. The [first inverse check](reference-first.json) missed its numerical tolerance on two small shifts. The [ledger](runs.md) records the correction.

## What the bound cannot say about the past

After a single controlled read the probe can predict the returned X sign perfectly. Let it stay attached and repeat the same calibrated operation through another 12 laps. The physical sign operation squares to identity and the ideal Bell return is 1. If an X copy of the provisional answer escaped and stayed isolated, the second pass instead gives $1/2$. The [reversal control](reference.json) tests both histories. A perfect final reference can exclude a surviving predictive record while leaving open a perfectly readable record earlier.

The [parallel repair experiment](../../../../quantum/energy_exchange/assembly/memory/transfer/repair/README.md) raises a related question. Which records of repair, including temporarily populated working spins, remain accessible at the point of comparison? A future test can include those records in $E$ and charge the needed references and controls. The theorem does not attribute the origin of the choices to a random law, a hidden generator or experience.
