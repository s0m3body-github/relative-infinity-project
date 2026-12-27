# What the correction leaves behind

[Question](README.md) · [Plan](protocol.md) · [Local amplitudes](local.json) · [Two-partner forecast](pair-plan.md) · [How much can be hidden?](choices.md)

## Two histories with the same ordinary record

Use the [signed seven-spin code and physical repair](../../../../quantum/energy_exchange/assembly/memory/transfer/repair/block.md). Faults act after the ideal crossing gate. The three working spins start blank. Extract the three X checks coherently and correct the indicated rail. Bit labels are the binary expansion of columns 1 through 7.

Apply $e^{-it_j Z/2}$ on rail $j$. For a subset $z$ of affected positions the term in the product expansion has amplitude

$$
a_z=\prod_{j\in z}(-i\sin(t_j/2))\prod_{j\notin z}\cos(t_j/2).
$$

The address $s(z)$ is the bitwise XOR of the included columns. The correction makes the address of the residual error zero. Its odd parity $f(z)=(|z|+\mathbf1_{s(z)\ne0})\bmod 2$ is the exponent of logical Z. Thus a logical basis vector $b$ returns with a conditional address vector

$$
M_{sb}=\sum_{s(z)=s}a_z(-1)^{bf(z)}.
$$

Put $u=M_{:0}$, $v=M_{:1}$. Both have unit norm and $v_s=(-1)^{\mathbf1_{s\ne0}}\overline{u_s}$. Ordinary address probabilities are independent of $b$. Tracing out the address multiplies the logical off-diagonal by $c=\langle v|u\rangle$. Access to the address alone gives trace distance $d=\sqrt{1-|c|^2}$ between signs, hence optimal equal-prior success $(1+d)/2$. The [block calculation](local.py) checks this description against the full code amplitudes, including reversal.

**A strong control.** Set $t_1=\pi$, $t_2=t$ and all others zero. Apart from a common phase the operation is

$$
|\psi\rangle\longmapsto
\cos(t/2)|\psi\rangle|1\rangle-i\sin(t/2) Z_L|\psi\rangle|3\rangle.
$$

A classical mixture of masks 1 and 1+2 with weights $\cos^2(t/2),\sin^2(t/2)$ gives exactly the same corrected spin and classical address jointly, including on an entangled input. Copying the address in the computational basis to an inaccessible log in the coherent model gives that same mixture. Any later interaction restricted to that reduced state preserves equality. Keeping access to the copy is a different experiment.

Addresses 001 and 011 differ on one bit. At $t=\pi/2$ that bit is a fresh $-Y$ eigenstate followed by a controlled Z with the logical body. Its $-Y$ reading predicts the body's Z perfectly. At general $t$ the signed contrast is $\sin t$. Among all 42 ordered choices of distinct columns, a single changing bit suffices when the rotated column is a power of two. Other pairs require joint interference. A random control that retains its purification coherently can implement the first isometry. The observable distinction is which physical coherences survive.

A correctable isolated error can produce $d=0$. The two-rail counterexample includes an **uncorrectable** component. The original qubit loses coherence when the address becomes informative. This agrees with the relation between recovery and complementary channels in [Bény and Oreshkov's correction results](https://arxiv.org/abs/0907.5391) and [channel simulation analysis](https://arxiv.org/abs/1103.0649).

## Which flight records suffice?

On a unit ring use initial positions $(0,5,22,25)/28$, velocities $(1,2,3,5)$ and [the same crossing order](../../../../quantum/energy_exchange/assembly/memory/transfer/handoff.py). Each of the 13 encounters per period applies $(R_x(\pi/2)\otimes R_x(\pi/2))CZ$ on corresponding rails, then the two-rail disturbance and correction on both participants. The 12 periods produce 312 three-spin addresses, each with a single effective qubit. Time indices below count meetings. The observer may retain only the emissions on designated paths. The signs in this section are calibrated.

To predict the input, launch an equally likely eigenvalue of $P$ with density $(I\pm P)/16$ on the four logical bodies. For a terminal prediction, use $I/16$ and ask for agreement with the actual sign at return. To predict the sign product, use both interventions. The old $P=IXXX$ parity experiment uses eleven periods and terminal $XIII$.

**Why the search is exhaustive.** Propagate the Pauli term $P$ (or identity) through the circuit. Each fresh factor starts with density $(I-Y)/2$, so branch over identity and $-Y$, keeping signs. Across its controlled Z a body letter $(x,z)$ and fresh choice $d_j$ give body $(x,z\oplus d_j)$ and emitted letter $(d_j,d_j\oplus x)$ in binary X,Z coordinates. Discard paths with any nonidentity on unavailable outputs. Require the indicated terminal spin word, or identity for a launch reading. Different full products remain distinct under unitary conjugation.

* If none survives, every Pauli coefficient of the difference of the accessible states vanishes. No measurement there can outperform guessing.
* One surviving product gives a signed expectation of modulus one. Projecting it gives perfect agreement. The smallest support is also necessary for any fixed subset of contacts, since otherwise tracing to that subset would kill all the distinguishing coefficients.
* [Dynamic programming](history.py) keeps a least-cost representative for each of the 256 possible current spin words. New costs are additive and future feasibility uses only that word. An independent binary system on all the choices checks existence. [Dense propagation](readout.py) verifies the readings without the signed-product recurrence.

| Preparation | Fewest launch contacts | Paths needed for launch | Fewest terminal contacts on 0 | Address bits for change alone using only Z |
|---|---:|---|---:|---:|
| X on 0 | 8 | all four | 2 | 160 |
| Y on 0 | 6 | all four | 2 | 80 |
| Z on 0 | 5 | 0,1,2 | 1 | 80 |
| IXXX | 6 | all four | 2 | 142 |

[All subsets and signs](history.json) · [Interference, deletion and joint tests](readout.json). The terminal column asks for the corresponding axis on 0, X for IXXX. With ordinary addresses alone neither sign can be recovered, yet a long parity of those addresses determines whether the sign changed. With phase access the X signs are separately predictable in the same trial. They are fair and independent of each other. In particular a perfect guess about the launch could still be useless for forecasting the return.

## A decoder that can take delivery

Write $W_{ti}$ for Pauli W on the changing bit emitted at meeting $t$ by body $i$, separating multi-digit indices with commas. The first launch X reading is available after meeting 5. Take

$$
X_e=Z_{1,0}Z_{1,3}X_{2,1}X_{3,0}X_{3,2}Y_{4,0}Y_{5,1}Y_{5,2},
\qquad Z_e=-Z_{1,0}Y_{2,1}Y_{3,0}Z_{3,2}Y_{5,2}.
$$

For the last two emissions on 0, $a=(154,0)$ and $b=(155,0)$, use $X_l=-Y_aX_b$ and $Z_l=-Y_b$. Each X,Z pair anticommutes and the two pairs have disjoint support. The later tied minimum for X in the search uses different taps. The decoder uses the earliest one.

Prepare body 0 entangled with an isolated reference in $|\Phi^+\rangle$. Keep the other three bodies maximally mixed. At the first passage through position zero strictly after time 1 for the early group and 12 for the late group, swap the selected outgoing spins into stationary blanks. All arrive by times 2 and 13 respectively. They are isolated after emission, so commuting their swaps past unrelated gates is exact. Each pair of signed products drives a blank receiver by H, controlled Z product, H, controlled X product. The receiver controls each product, using a local phase for a negative sign. These are the two directions of controlled addition needed to transfer a qubit to a zero target.

| Intervention | Reference and early receiver | Returning spin and late receiver | Both Bell projections | Reference and returning spin |
|---|---:|---:|---:|---:|
| Coherent delivery | 1 | 1 | 1 | 1/4 |
| Copy every address to an inaccessible log | 1/4 | 1/4 | 1/16 | 1/4 |
| Reverse the last delivered bit's phase | 1 | 0 | 0 | 1/4 |
| Transpose all Y controls | 0 | 0 | 0 | 1/4 |

The two unit overlaps certify two distinct Bell pairs. The original entanglement has moved to the early receiver. The late pair concerns the new state on body 0. Dropping any one of these ten slots reduces joint overlap to $1/4$ or $1/2$. Merely dephasing either of the first two Z-only taps leaves it at one. [Exact signed expectations and delivery times](decode.json) use [small-gate matrices](decode.py) in the reverse propagation of observables.

Charge 28 physical rails, 312 fresh three-spin registers, ten receiving slots, two output blanks, a reference, mixed-state preparation, selective crossings, storage until delivery, clocks and controlled gates. The 501 effective gates count 156 logical crossings, 312 effective controlled phases, ten swaps and 23 readout gates. The ideal isometry absorbs the block implementation. Energy, switching duration, routing errors and restoration of all supplies remain open. No access to launch labels, the protected spins or the inspection log enters the decoder.

In separate reversal histories undo the effective orbit, including every record contact. Bell return to the original body is one. First copy the early X answer to a blank and give back the original slots before reversing. The escaped reading predicts reference X with unit correlation, and the original Bell overlap falls to $1/2$. See the [retained failure](runs.md) in this control.

Finally take spin axes $(Y\pm Z)/\sqrt2$ and memory products $Y_a Z_b,-Y_b$. For an unconditioned launch the four correlations give a CHSH expression $2\sqrt2\sin t$. At $\pi/2$ the [model score](readout.json) falls from $2\sqrt2$ to $\sqrt2$ on losing the first address. Halving the visibility of both terms gives the same score. Losing the last address gives zero. These are internal checks with specified gates. They make no claim of laboratory separation or independent physical setting choice.
