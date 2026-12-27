# A phase that survives the return

[Overview](README.md) · [Plan](pair-plan.md) · [All 45 speed pairs](pair.json) · [Detector plan](detector-plan.md) · [Detector records](detector.json)

## What can be left if the register returns exactly?

The four original spins are the register. A and B are freely moving spins with no mutual gate. Each applies CZ when it meets a register spin. Prepare A and B independently in $|+\rangle$. Their internal occupations $a,b$ are conserved. Assume both speeds are integer multiples of 1/4. The launch positions are independent and uniform. A gate between carriers is never inserted, even when their paths cross.

The register unitary in each occupation branch is $u_{ab} I$ by the [return theorem](return.md). The four scalar phases need not agree. After removing the common phase, the outgoing carrier state at fixed positions is

$$\tfrac12\left(1,\ i^s,\ i^r,\ (-1)^z i^{r+s}\right)$$

in occupation order 00, 01, 10, 11. The ordinary gates map any inserted Z to a Pauli. Move those insertions to the end and group all the A factors to the left of the B factors. Each necessary interchange of anticommuting factors gives a minus sign. This proves that the nonlocal phase is precisely a sign. With $z=0$ the state factors. With $z=1$ the two rows of its coefficient matrix have equal lengths and zero inner product, hence the state is maximally entangled. No property of the initial register state enters this argument.

This mechanism is related to established [quantum gates mediated by a communication bus](https://arxiv.org/abs/quant-ph/0509202). Here motion specifies the order and the bus is the four-spin register. The timings and the CZ interaction are supplied.

For a concrete example let A and B have speeds 3/4 and 1, beginning at $3/896$ and $5/56$. Both single-carrier phases vanish and the joint sign is negative. Move only B's starting point to $71/168$ and the joint sign is positive. Both preparations give perfect recovery on every register input. They can be distinguished on the carriers after the flight.

## Why half-integer speeds alone fail

If both speeds are multiples of 1/2, their two-period patterns repeat six times. Let $a,b$ now denote the binary Pauli errors for a two-period block in the two individually occupied cases. Write $D=M^2$ for the ordinary binary evolution and $[u,v]$ for the Pauli commutation bit. Within-block joint signs occur six times and cancel. Reordering the blocks contributes

$$\sum_{j=1}^5(6-j)[D^j b,a]
=[D(I+D^2+D^4)b,a]=0$$

by $I+M^4+M^8=0$. The conclusion applies to individual launches as well as their mixtures. With a four-period pattern repeated three times there is no corresponding even repetition of the within-block phase.

## Positions available and positions forgotten

[Exact integration](pair.py) uses the launch intervals on each axis. A passing Z can be placed immediately before the next ordinary collision on the same body because all intervening disjoint gates commute with it. Record the single-carrier phase, and at each possible B insertion count whether A's current error anticommutes with Z. Both reorderings give the same sign on closed histories. Pair areas are products of interval lengths. Separate amplitudes check examples of each occurring sign. The [first failed attempt](runs.md) shows why the event order must be local.

| A, B speeds | Fraction yielding a maximally entangled pair if the launch is fixed | Negativity after forgetting launch | Fixed detector sum |
|---|---:|---:|---:|
| −1/2, −1/4 | 8079/12544 | 0.054783 | 0.196561 |
| 3/4, 1 | 17425/28224 | 0.118863 | 1.374823 |
| 0, 1 | 0 | 0 | 0 |

The first pair maximized entangled area and the second maximized the [negativity](https://arxiv.org/abs/quant-ph/0102117) of the mixture on our grid. These are exploratory selections. Negativity here is the sum of absolute values of the negative eigenvalues of the partially transposed, position-averaged state. Certifying entanglement in that mixture is stronger than demonstrating it for selected known positions.

## A detector that never sees the launch

For speeds 3/4 and 1, the exact weights are

| $r$ | $s$ | $z$ | Weight |
|---:|---:|---:|---:|
| 0 | 0 | 0 | 7447/28224 |
| 0 | 0 | 1 | 14057/28224 |
| 2 | 0 | 0 | 419/3528 |
| 2 | 0 | 1 | 421/3528 |

Use independent repetitions for the settings XZ, ZX and YY. A local gate copies the negative eigenvalue of the chosen axis into a blank pointer. Bring the two pointer readings together after the flight and form their signed product. The device needs a common setting convention and calibrated axes. It has no trajectory log, register readout, predicted phase or position filter.

$$S=\langle XZ\rangle+\langle ZX\rangle+\langle YY\rangle.$$

For a product state this is a dot product of two Bloch vectors with permuted components. Thus $|S|\le1$ for every mixture of product states. The three means for this pair are 0.378720, 0.617382, 0.378720. Their exact sum **38803/28224** exceeds one. This is a trusted-measurement entanglement witness. It does not certify Bell nonlocality. The first speed pair in the table demonstrates that a score within the bound can miss entanglement.

A [separate calculation](detector.py) partitions just four laps, multiplies all four conditional matrices over each of 504 rectangles, cubes the propagators and traces over a maximally mixed register. It reproduces the full earlier density matrix from 612 twelve-lap rectangles. For A and B the flight includes 96 and 84 contacts respectively, plus the 156 ordinary collisions. Complete dephasing of A in Z, as by leaving an unread copy of its occupation, brings the score to 0.617382. The same holds for a fully mixed A at launch. Both cases eliminate the entanglement. Keeping a preparation polarization of 0.8 along X on both gives 1.039263.

For a finite test choose each setting uniformly and independently of the prepared state. Use three times the product as a single-trial variable in $[-3,3]$. Classify at the midpoint between 1 and the ideal prediction. For independent identically prepared trials the one-sided [Hoeffding bound](https://people.eecs.berkeley.edu/~bartlett/courses/281b-sp08/13.pdf) gives at most $\exp(-n\Delta^2/18)$ in either tail with $\Delta=(38803/28224-1)/2$. At 2,361 trials each of the false-alarm probability under separability and the miss probability under the ideal model is at most 1%. This excludes systematic errors, outcome-dependent losses, correlated trials and setting leakage. No laboratory trials were performed.
