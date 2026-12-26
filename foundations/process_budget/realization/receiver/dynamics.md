# Can the measurement be made by a local receiver?

[Study](README.md) · [Frozen designs](protocol.md) · [Static hardware](manufacture.py) · [Material exchanges](pointer.py) · [Clock](clock.py) · [Return](return.md)

## State and observables

Use three disjoint **modes** at lattice sites $-12,0,12$. They represent the centre and outer wave packets of [the finite source task](../finite.md) after ideal collection into traps. Reproducing the wave profile inside each trap and coupling a continuum wave into the device are outside this model. Start with $N$ bosons in one orbital with amplitudes

$$
(e^{i\theta}/\sqrt6,\sqrt{2/3},e^{i\theta}/\sqrt6).
$$

All receiving hardware is independent of the actual phase. One extra mobile particle has an internal clock label and a set of orthogonal internal levels, called colors in the code. A flag at each allowed outcome site is one excitation on a pair of initially degenerate levels. Zero is also an outcome. Keep every traversal, including zero and arrivals outside a requested window. The device never consults a count computed by the simulator.

The readout is the local occupation of the written flag level. The score for a simultaneous aperture is the expectation of the sum of those occupations inside it, with half weight at its edges. There is at most one written flag. Record transfer to an observer elsewhere is a separate task. We use the original laboratory query time 600, and the original allowance to report by 672. The calculation does not implement that communication or a process for estimating an ensemble mean from a finite sample.

## A static Hamiltonian

For each link use a unitary $U_j$ on the source, internal levels and local flags. Clock labels also locate the particle. For example, on a routing segment level $a$ moves along $x_{s,a}=\operatorname{sgn}(x_a)\min(s,|x_a|)$ for $s=0,\ldots,66$. On a mixing segment all participating levels are at the same site. The single-particle hopping notation below abbreviates a sum of site-local transitions or nearest-neighbour links. A flag rotation at one location acts as identity on all other flags.

Take $L=720$, $\omega=\pi/2400$ and use the autonomous Hamiltonian

$$
H=\sum_{j=0}^{L-1}J_j(|j+1\rangle\langle j|\otimes U_j
+|j\rangle\langle j+1|\otimes U_j^\dagger),
\qquad J_j=\omega\sqrt{(j+1)(L-j)} .
$$

This combines a [Feynman cursor](https://arxiv.org/abs/quant-ph/0610130) and an [engineered perfect-transfer chain](https://arxiv.org/abs/quant-ph/0309131). These are supplied mechanisms. Put $V_0=I$, $V_{j+1}=U_j V_j$. Conjugate by the block diagonal unitary with blocks $V_j$. The new hopping operator is the scalar chain tensored with identity. It is $2\omega J_x$ in spin $L/2$. Expanding a symmetric tensor product of $L$ rotated spins gives the exact state from a particle at the first site,

$$
\sum_{j=0}^L \sqrt{\binom Lj}\,(-i\sin\omega t)^j
(\cos\omega t)^{L-j}\, |j\rangle V_j|\mathrm{in}\rangle.
$$

The [solver](clock.py) therefore needs a path of unitary products and binomial weights. There is no time-dependent setter for the gates or the decisions. The endpoint at 1200 is an exact transfer up to a global phase. At 600 the cursor is delocalized. Let $a$ denote the label just after marking, with idle links through $L-a$. The weight outside this interval at 600 is exactly

$$
2^{1-L}\sum_{j=0}^{a-1}\binom Lj .
$$

It bounds the discrepancy from an ideal held reading of any effect of range $[0,1]$ diagonal in the clock labels. An unconditionally retained flag only loses the early tail. We also evaluate the moving pointer itself along the original four routes. A separate discrete implementation advances one link every $5/3$ units with the identical $U_j$. A reverse track can close the permutation at the endpoint. Its position at the 360th tick is already on the holding segment. This exact finite-speed update requires a supplied tick. The continuous chain has small immediate tails. Its mean link velocity has bound $2\max J_j<0.944$ from the commutator with link number. That inequality does not imply a relativistic light cone.

**Budget.** All rotations, shifts and marker gates conserve particle number separately for the matter, cursor and each detector. They are reciprocal through the adjoints. In units $\hbar=1$ the spectrum lies in $[-L\omega,L\omega]$. The initial interaction energy has mean zero and variance $L\omega^2$. A fixed $L\omega$ per cursor makes the spectrum nonnegative. Constant degenerate energies can be added per excitation. All these quantities are conserved. The chain is a manufactured inhomogeneous support with fixed positions. It can take momentum. There is no closed recoil calculation, fabrication cost in joules, or derivation of the dispersion of free matter. Reversibility does not remove the need for initial placement and a clock ready on the first link.

## How to build each link

1. Visit $-12,0,12,0$ in 36 links. The first and last traversals swap the occupied input mode into the next site on their respective rails. This is a local whole-mode swap conditioned on cursor transport. It can transfer several quanta together. Combine the two arriving modes by a balanced splitter. The antisymmetric output is exactly empty under the preparation contract. The solver rejects an occupied dark mode. It is a restriction on the input class.
2. **Collective receiver.** In the fixed-$N$ sector write $k$ for the population of the outer mode. For each manufactured layer $j=0,\ldots,N-1$ rotate the disjoint pairs $|k,j\rangle,|k-1,j+1\rangle$ through $\pi/2$ for all $k>0$. The second index is the cursor color. Unpaired states stay fixed. After the last layer $|k,0\rangle$ has become $|0,k\rangle$ in coherent superposition. All matter remains at the centre. This is a normalized shift with a specially specified amplitude. Ordinary hopping gives an extra factor $\sqrt{k(N+1-k)/N}$ at matched one-quantum calibration. We retain that failure. Joint control by the cursor and occupied modes is an extra interaction.
3. Given the earlier Gram data, put the preparation vectors in columns $X$, and stack square-root factors of the position blocks into $Y$. Equality $Y^\dagger Y=X^\dagger X$ gives an isometry on that span. Use QR to implement $X\mapsto Y$. Put every missing direction in its own orthogonal level at zero. The [expanded designs](return_path.py) instead rotate to the fitted centre and factor the small positive effects directly. High occupations go to zero. Consecutive two-level rotations implement the isometry. To eliminate matrix entry $(i,j)$ below the diagonal of a matrix with $D$ rows, mix rows $i-1,i$ at layer $2j+D-1-i$ in zero-based indexing. Simultaneous pairs are disjoint. Undo the triangularization starting with the diagonal phases. This is a programmed multiport, related to [unitary interferometer synthesis](https://arxiv.org/abs/1603.08788).
4. **Count receiver.** After one fixed rotation the positive mode has probability $(1+(2\sqrt2/3)\sin(\theta-\alpha))/2$. Leave the matter in place. Prepare a uniform pointer superposition on $d=N+1$ levels. Couple the positive occupation to the pointer level by the phase $2\pi k j/d$ in one clock link. An inverse Fourier multiport gives $|k\rangle|k\rangle$ from $|k\rangle d^{-1/2}\sum_j|j\rangle$. This follows by the finite geometric sum. Controlled real splitters on each level send the square roots of the fitted kernel row to distinct outcome rails. The source remains correlated with the cursor, so the normalized law is the binomial mixture. There is no external number measurement or stochastic map at run time. A phase with the wrong gain spreads the pointer over multiple levels. The bare coupling is dispersive. Its controlled link and the engineered memory levels are supplied.
5. Route internal levels to their assigned locations. Rotate a local blank there by angle $\gamma$, normally $\pi/2$. Use a second contact after the wait to undo it in the erasure control. Otherwise carry the record forward. The program and location are part of the one joint state. No signal is read to choose a gate. In the count calculation the final routing and orthogonal full mark are evaluated directly as sums of branch norms. Correlated return costs are [separate](return.md).

## Robustness and limits

A local two-mode matrix has columns $(c,s)$ and $(-\bar s,\bar c)$. The distance in operator norm after changing its controls is $\sqrt{|\Delta c|^2+|\Delta s|^2}$. Parallel pairs take the largest change. A telescope over unitary layers bounds total error by the sum including the initial phases. This bounds probability differences for any bounded aperture. The [finite precision test](scores.json) rounds phase and mixing angles to multiples of $2^{-b}$ radians. This is fractional precision, excluding integer range, the clock and the contact gain.

The actual $b=12$ rounding passed the original calibration inputs on all four devices. The conservative sum at $b=20$ lies below every corresponding margin. A common 2% overrotation of the capture links loses all four fits. At time 540 each original calibration still meets tolerance. At 480 the original three-phase two-sided receiver misses by more than 0.02 in absolute reading error. Precision, waiting and measurement design are separate resources.

These transitions reproduce bounded position means using one physical cursor in a specified discrete architecture. The work does not establish that the nonlinear wave itself is made of these particles, or that its propagation has been derived from this apparatus.
