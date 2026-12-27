# Why seven spins, and what the local interaction does

[Question](README.md) · [Plan](protocol.md) · [Block evidence](block.json) · [Whole flight](flight.json)

## Scope of the minimum

On every crossing keep $G=(R_x(\pi/2)\otimes R_x(\pi/2))CZ$ on corresponding spin pairs. Require identical stabilizer subspaces encoding one qubit per body, invariant as a product under the aligned physical gates. Require exact recovery of the identity and every single phase flip of unknown position. No restriction to a particular check circuit is needed for the lower bound. Ancillas that travel as extra code degrees of freedom would change the count.

Write the binary stabilizer as $S$ with Pauli labels $(u,v)$ for X and Z support. For $(u,v)\in S$, conjugating its action on the first body alone gives labels

$$ (u+v,v)\quad\text{and}\quad(u,u) $$

on the two bodies, over the binary field. Both must belong to $S$. A Pauli fixing the entire product code can have only scalar action on each code separately. Subtract the original vector to get $(v,0)$. Apply the same argument to $(u,u)$ to obtain $(u,0)$. Applying the second output map to pure X vectors and subtracting gives their pure Z versions. Thus $S=A\oplus A$ for a self-orthogonal binary space $A$. With $a=\dim A$ we need $n=2a+1$.

A generator matrix of $A$ cannot have a zero column. Otherwise the corresponding single Z commutes with the stabilizer and lies outside it, an undetectable logical operation. This rules out $n=1$. At $n=3$ a single all-ones row has odd weight. At $n=5$ orthogonality of two rows forces even multiplicity of column 11, and then of 10 and 01. At $n=7$ orthogonality of each pair of rows makes the three weight-two multiplicities equal modulo two to that of 111. Row parity gives the same for each weight-one multiplicity. Seven columns force all seven multiplicities odd, so each nonzero column occurs once.

[Enumeration](block.py) separately checks whether each difference of two allowed errors is in the stabilizer or anticommutes with a check, the Pauli form of the [Knill–Laflamme condition](https://arxiv.org/abs/quant-ph/9604034). Of 11,811 binary dimension-three row spaces at length seven, 135 are self-orthogonal and 30 pass. These are labeled versions of the same column construction. The proof leaves other gates, subsystem codes, unequal blocks and approximate recovery open.

## Achieving the bound with the exact gate

Use the [Steane code](https://arxiv.org/abs/quant-ph/9605021), with $A$ spanned by the three rows just constructed. Set

$$ |0_L\rangle=8^{-1/2}\sum_{a\in A}|a\rangle,\qquad
 |1_L\rangle=-8^{-1/2}\sum_{a\in A}|a+\mathbf1\rangle. $$

Then $X_L=-X^{\otimes7}$ and $Z_L=Z^{\otimes7}$. Every nonzero row combination has weight four. Self-orthogonality and even weight give sign $(-1)^{ij}$ from the seven controlled phases on logical basis $i,j$. In the physical X basis the block has support on $A^\perp=A\cup(A+\mathbf1)$ by its X checks. At weights 0 and 4 the seven quarter turns give phase $e^{i\pi/4}$, and at 3 and 7 they give $e^{-i\pi/4}$. This is precisely the required logical X rotation in the stated convention. The result holds on arbitrary entangled inputs.

This uses [known transversal gates](https://errorcorrectionzoo.org/c/steane). The additional restriction here is keeping the very same signed collision at both scales. Direct amplitudes for all four input basis states give a joint matrix residual below $10^{-14}$. With the positive sign for logical one the state stays in the code but the trace overlap with the requested gate vanishes. Swapping two rails on only one side retains a mean code weight of 1/4. The three-spin phase repetition encoding retains 1/16. Adding 0.2 radians to both rotation and controlled phase retains about 0.8273 on one encounter.

## Local controller and allowed readings

The three X products on the rows of $A$ commute. Copy their signs reversibly into three initially zero bits. For a Z mask $z$ they produce $s=Hz$, the XOR of its nonzero column labels, with $H$ the three-row matrix. Correct with Z on column $s$ for $s\ne0$. The controlled gate reads only the local check bits. [Amplitude calculation](block.py) uses a change to the X basis, a permutation into the register, a controlled flip and the inverse basis change. A second three-bit register can do the complementary Z checks for X damage. For a definite Pauli fault the first register has a definite value, so its label may be held aside unchanged during the second extraction. Return the readout by decoding locally or coupling the detector to $X_L$. The full logical read on an uncorrected syndrome sector uses the same anticommuting $X_L,Z_L$ there, with the remaining degrees traced out.

The reference, target labels, fault history and trajectory log are inaccessible to the device. The phase-only terminal score in the [flight archive](flight.json) uses those logical observables with the bit syndrome ignored. The separate retained weight asks how often the block itself lies in the code. A wrong corrective address (XOR 3) on a column-1 fault leaves zero code weight in the local test.

When the entire input is localized on one body, replacing it with a fixed independent body leaves the remaining state independent of the input. Any subsequent isolated recovery then has Bell fidelity 1/4. The original unencoded mixed spectators cannot give a complete syndrome either. An undamaged logical state and a damaged alternative can be identical joint states of the four spins. All future operations with the same independent inputs must agree on them. This claim excludes access to the isolated reference or an incoming copy of the pre-damage state.

## Noise model and the complete route

At the receiver only, one physical Pauli anywhere in the flight can spread onto multiple bodies, but stays on just one column. Full local recovery therefore handles all 6,552 locations and types for the twelve-period flight. The shorter flight has 6,006. This property alone says little about repeated damage. Independent columns each carry a correlated X,Z pair at the end. [Receiver calculation](flight.py) inverts the three Pauli means to find their joint distribution and sums all $4^7$ output patterns. The parity reading needs phase checks alone.

For immediate phase checks put $t=1-2r$. Write $f(z)=|z|+[Hz\ne0]\pmod 2$ for the remaining logical flip. The numbers of wrong masks at weights zero through seven are $0,0,21,7,28,0,7,1$. Two different flips create a third on the XOR column, a logical triple. The exact logical probability $q$ satisfies

$$1-2q=(7t^3-3t^7)/4.$$

Thus a single Z per participant even at every crossing is correctable when each block starts clean. For independent flips the ideal active rule improves on the bare rule for $0<r<1/2$ precisely when $3t^4+3t^2-4>0$, by factoring the difference. A common whole-block Z passes every check and acts as a logical Z. Choosing that correlated model with probability $c$ independently per participant encounter, keeping the per-spin marginal fixed, gives effective rate $(1-c)q+cr$. At 1% physical error, $c=0.1$ lowers the active score from 0.744086 to 0.670535.

The [original route](../dependence.md) gives the two scores at rate $r$,

$$F=(1+t^{160}+2t^{80})/4,\qquad P=(1+t^{142})/2.$$

Substitute $q$ only when the checks restore the code at each step. The [periodic alternatives](schedule.md) require joint propagation. The [finite store](store.md) needs a separate bound.

Coherent Z rotations are another control. Use $e^{-i\theta Z/2}$ on every rail after a gate. For each of the eight unread local outcomes let $K_s$ be the corrected logical amplitude matrix. These are diagonal and $\sum_s K_s^\dagger K_s=I$. The logical off-diagonal multiplier is $\sum_s(K_s)_{00}(K_s)^*_{11}$. Propagating it through the four-body density operators at 0.2 radians gives $F=0.449038$, below the bare 0.676265. Replacing the rotations by independent flips of probability $\sin^2(\theta/2)$ would give 0.745395. The classical sparse-history bound assumes stochastic flips.
