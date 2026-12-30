# A universal upper bound on the forced signal

[Four-station model](bancal.md) · [Cluster lower bound](cluster.md) · [Construction](ceiling.py) · [Numerical comparison](ceiling.json) · [Tests](test_ceiling.py) · [Open qubit calculation](selection.md)

**For quantum inputs the worst minimum signal lies between 10.3553 and 12.1321 percentage points, rounding outwards.** Here the two late stations each have two binary measurements. The upper bound allows any finite collection of early stations, settings and outcomes in the same conditional-local model. In particular it applies when all four stations have two binary measurements.

$$
\frac{\sqrt2-1}{4}
\ \le\ \sup_{Q\ \mathrm{quantum}}\delta_*(Q)
\ \le\ \frac{2\sqrt2-2}{4+2\sqrt2}
=\frac{3\sqrt2-4}{2}.
$$

The supremum here is for four stations. The lower endpoint comes from the [linear cluster](cluster.md#the-linear-cluster-and-white-noise). [Steven W. Jones’s research memorandum, section on universal bounds](https://github.com/stevenwarejones/forced-signaling/blob/main/paper/main.tex) gives the upper bound $(\sqrt2-1)/2$ and conjectures the lower endpoint is exact. The construction below improves that upper bound. **The conjecture remains open.** No new experimental data or expert sign-off are involved.

A [separate implementation](reader.md) reproduced the three benchmark minima. Its 766 climbs began at selected positive inputs. The [bounds for imperfect measurements](tolerance.md) address one family of targets. Neither closes the gap above.

## 1. A local table for each early record

Fix an early setting tuple and outcome record of positive probability. Condition the quantum table on that record. Write $E_{yz}$ for its $BC$ sign correlators. The single-station means $m_y,n_z$ must be preserved. In each context the four probabilities are

$$
q(b,c\mid y,z)=\tfrac14(1+b m_y+c n_z+bc E_{yz}),\qquad b,c\in\{-1,+1\}.
$$

Let $H=\max_s\sum_{yz}s_{yz}E_{yz}$ over the eight sign patterns with product $-1$. Choose a maximizing $s$. This is a conditional CHSH score, distinct from the four-station Bancal score. If $H\le2$, leave the table alone. Otherwise set

$$
u=\frac{H-2}{H+4},\qquad E'_{yz}=E_{yz}-u(E_{yz}+s_{yz}).
$$

For the unchanged case put $u=0$. The key is to remove more correlation from settings that contribute more to the violation.

**Positivity.** For a winning outcome pair $bc=s_{yz}$, the probability decreases by $u(1+s_{yz}E_{yz})/4$. The four correlator decrements in the winning orientations sum to $u(4+H)=H-2$ and are nonnegative. It therefore suffices that every winning atom has probability at least $(H-2)/4$.

Here is a direct proof of that fact, also used in [Jones’s marginal-preserving approximation](https://github.com/stevenwarejones/forced-signaling/blob/main/paper/main.tex). Relabel the chosen atom to $++$ at 00 and the signs to $(+,+,+,-)$. Write $d_{yz}$ for the probability of losing at each setting. Along the path $B_0,C_1,-B_1,-C_0$ the difference between successive plus probabilities is at most the corresponding loss probability. The single-site probabilities are well defined by no-signalling. Hence

$$
\begin{aligned}
P(B_0=+)+P(C_0=+) &\ge 1-d_{01}-d_{11}-d_{10},\\
2q(++\mid00)&=P(B_0=+)+P(C_0=+)-d_{00}\\
&\ge 1-\sum_{yz}d_{yz}=(H-2)/2.
\end{aligned}
$$

The other atoms increase. The change leaves every row and column sum unchanged.

**Locality.** When a correction is needed, $s\cdot E'=H-u(H+4)=2$. Its opposite gives $-2$. Each other CHSH pattern agrees with $s$ on exactly two coordinates. Adding its score to $s\cdot E'$ gives at most 4 since $|E'_{yz}|\le1$. All eight inequalities hold. [Fine’s theorem](https://arxiv.org/abs/1403.7136) gives a joint distribution on $(b_0,b_1,c_0,c_1)$. Choose it conditional on the early record, before the late settings are known. Zero-weight branches contribute nothing.

## 2. Compare to the same scaled table

Suppose every conditional score is at most $M\ge2$. Define $t=(M-2)/(M+4)$. Then $0\le u\le t$ and, separately for every coordinate,

$$
\boxed{\quad |E'-(1-t)E|=|(t-u)E-us|\le t.\quad}
$$

The reference $(1-t)E$ need not be the correlator of a feasible table with the prescribed means. It serves only to compare the two early settings. The **same** multiplier is essential.

Fix the changed early station, all other settings, and a slice of unchanged early outcomes. Write $p$ for the slice probability. Sum each side over the changed station’s outcome with its joint probability as weight. The reference sum is identical at both settings by quantum no-signalling. Each corrected sum differs from it by at most $pt$, so their difference is at most $2pt$.

Both complete kept marginals agree across that change. In the slice the only difference is in the $BC$ correlator. The four probability changes have equal magnitude and alternating signs, so their contribution to total variation is half the absolute correlator difference, at most $pt$. Sum over the slices to get $\delta\le t$. Changing a late setting leaves a kept table and costs zero. This argument retains the unchanged early outcomes inside the receiver distribution.

For quantum inputs each conditional $BC$ table comes from a quantum state. The [CHSH quantum bound](https://isa-afp.org/browser_info/current/AFP/TsirelsonBound/Tsirelson.html) gives $M=2\sqrt2$. This proves the claimed universal upper bound. The proof also gives a data-dependent bound whenever a full no-signalling extension with a smaller conditional $M$ is known. A pair of no-signalling marginals alone need not have such an extension.

## 3. Why this argument stops here

Consider all proofs that choose one reference vector $R(\rho)$ affine in the conditional late density matrix, then require a local correlator vector with the prescribed means within uniform coordinate error $t$ of that reference for **every** state $\rho$. The reference may depend on the four fixed observables. The best possible uniform $t$ in this method is the value above.

Fix $Z,X$ at each late qubit. Conjugation by a Pauli matrix flips one measurement sign while preserving the other. The Hadamard exchanges the two. Average the reference and the corresponding local tables over these transformations independently on each side, undoing the relabellings on the outputs. Convexity preserves the error bound, locality and the required means.

The resulting reference has the form $R_{yz}=r E_{yz}$ with one scalar $r$. Indeed, represent each affine functional on trace-one states by a Hermitian matrix. For the $ZZ$ entry, invariance under conjugation by $Z$ on either side makes the matrix diagonal. Oddness under $X$ on either side leaves only a multiple of $Z\otimes Z$. The setting exchanges supply the other entries.

On the product state with both $Z$ signs certainly positive, preserving the means forces $E'_{00}=1$, hence $r\ge1-t$. On a top eigenstate of the CHSH operator for these same axes, $H=2\sqrt2$. Locality gives $2\ge 2\sqrt2\,r-4t$. Combining the inequalities yields $t\ge(2\sqrt2-2)/(4+2\sqrt2)$.

This limitation concerns a common affine reference with a uniform error for each record. A construction using both early decompositions together, or a bound on the summed errors directly, has more freedom.

## 4. A control that uses the entire allowance unnecessarily

Take $D$ constant. In the span of $|\Phi^+\rangle,|\Psi^-\rangle$ use real pure states with logical Bloch coordinates $(u,v)$ along $Z,X$. Here $u$ denotes a state coordinate. Measuring physical $Z,X$ at both late stations gives zero single-site means and correlator matrix

$$
\begin{pmatrix}u&v\\-v&u\end{pmatrix}.
$$

For input $x$ at $A$, put $\sigma=(-1)^x$ and $p=2-\sqrt2$. Outcome zero prepares $(\sigma/\sqrt2,1/\sqrt2)$ with probability $p$. Outcome one prepares $(-\sigma,0)$ with probability $1-p$. Both decompositions have mean $(0,\sqrt2-1)$. They are quantum realizable. The two matrices of probability-weighted ket columns (weights $\sqrt p,\sqrt{1-p}$) have the same product with their transpose, hence differ by a right orthogonal matrix. Measuring the purifying qubit in the two corresponding bases realizes the two ensembles.

The correction takes the first branch’s first coordinate to $\sigma/2$ and leaves the second branch unchanged. The resulting maximum variation is $|p/2-(1-p)|=(3\sqrt2-4)/2$. Yet independent fair late signs already match **all** the required marginals. The actual minimum is zero. This example rules out inferring sharpness from saturation of the construction.

## Reproduction

Run from the root with NumPy, SciPy and python-flint. The construction checks the full input for no-signalling and conditional CHSH violations beyond the quantum bound. Those checks alone do not certify quantum realizability.

```sh
python3 -m repo.publication.diligence.papers.ceiling
python3 -m unittest repo.publication.diligence.papers.test_ceiling
```

| Input | Constructed signal | Independent minimum |
|---|---:|---:|
| Printed Bancal | 8.5242% | 1.2587% |
| High Bancal | 5.0450% | 2.1759% |
| Pauli counterexample | 9.9150% | 9.1749% |
| Pauli with 5% white noise | 8.1530% | 4.9661% |
| Linear cluster | 10.3553% | 10.3553% |
| Two decompositions above | 12.1320% | 0% |

The [tests](test_ceiling.py) check all 24 binary no-signalling vertices for the positivity inequality and reconstruct the [prior exact witnesses](attainment.json). The maxima in the first column are costs of a specific algorithm. Only the second column optimizes over the completion class.
