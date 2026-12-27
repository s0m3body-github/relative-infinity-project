# Where does the evidence of a repair go?

[Study](README.md) · [Plan](store-plan.md) · [Local permutation](store.py) · [Capacity sweep](store.json)

## A finite store with no external clock

When an unknown single phase error is corrected, the state of the seven spins no longer tells us where the error was. A reversible device must leave that distinction somewhere. Here the body itself keeps the record. A good contact usually produces a zero. This permits a smaller store for a specified probability of failure.

Use three working bits, initially zero, and a register with basis labels consisting of length-$N$ strings over 0 through 7 with at most $k$ nonzero symbols. Its dimension is

$$ L(N,k)=\sum_{j=0}^k {N\choose j}7^j.$$

Initialize it in the all-zero label. At every encounter each body does the following.

1. Copy the three local X checks by XOR into the working bits. Apply the phase correction named by their resulting value.
2. Rotate the stored string cyclically by one position, making the last symbol the first.
3. Swap the first symbol with the working bits whenever the resulting string has at most $k$ nonzero entries. Otherwise leave the pair unchanged.

Step 3 is an involution. If the swap was admitted, its reverse is admitted too. Reverse step 3 and then the rotation to undo the storage operation. The [implementation](store.py) indexes labels by weight, rank of the occupied positions and base-seven digits for their values. Unused binary labels are fixed. The physical assumption is an ideal local permutation on this finite space, with $\lceil\log_2 L\rceil$ initialized binary cells and three working bits per body. The software manipulates strings to specify that permutation. No low gate count, preparation mechanism, energy bound or time to complete such a gate is derived.

For at most $N$ visits the slot rotated to the front is empty before each successful write. Induction gives clean working bits at the next encounter on every history with at most $k$ nonzero symbols. On exceeding capacity, a nonzero symbol can remain in the working bits. A later check then sees its XOR with the new result. Even with $k=N$, a 5 on the first visit followed by zeros returns a 5 to the working bits on visit $N+1$. The controller has no access to the analyst's success flag. These histories remain physical possibilities.

## How much blank state is unavoidable?

Consider a body required to restore the *same* arbitrary logical block after each of $N$ successive visits. Allow a clean visit or any of seven single phase faults. Assume a reversible local device with all retained state charged, no export, and no use of incoming partners as spare memory. The eight single-step alternatives occupy orthogonal syndrome sectors. For a fixed incoming history a restoring unitary must therefore take them to mutually orthogonal memory states, since the outgoing logical state is the same. Different earlier histories already have orthogonal records and remain orthogonal under the next fault on the block and the common unitary. Induction gives a dimension lower bound of $8^N$ for all histories or $L(N,k)$ for the stated sparse set. One can fix a pure test input throughout this argument.

The register attains the sparse count with the three working bits charged separately. This bound applies to exact restoration of the block at every step. It does not bound arbitrary final-only codes, dynamics exporting history to an environment or the optimal failure probability for a given approximate device. Different records can give identical present readings and differ on reversal, a later swap or inspection of the stored cells.

## Unconditional bounds

Take the independent stochastic phase channel in [the flight study](block.md). A nonzero syndrome occurs with probability

$$h=\frac78(1-(1-2r)^4).$$

Indeed each of the seven nontrivial binary products of checks has weight four. Averaging the eight characters gives the probability of zero syndrome. Before overflow the syndrome law is independent of the logical input, even when a previous error was logical. Coupling to the unlimited device up to its first obstructed swap gives independent binomial counts for the event of **no overflow**. The four visit counts are 84, 60, 60, 108 for the Bell experiment and 77, 55, 55, 99 for parity.

A nonzero syndrome and a logical error are correlated. To calculate the joint score, sum the 128 physical masks into four probabilities $a,b,c,d$ for empty and correct, empty and wrong, nonempty and correct, nonempty and wrong. On a given body let $n$ be the number of visits and $u$ the number sensitive to a particular propagated Pauli sign. The signed mass on surviving histories is the sum of coefficients through degree $k$ in

$$\big(a-b+(c-d)x\big)^u\big(a+b+(c+d)x\big)^{n-u}.$$

Multiply the four truncated sums. With $u=0$ on all bodies this gives total survival $S$. With the respective exposure counts it gives $E_X,E_Y,E_Z$ restricted to survival. The unconditional Bell fidelity lies between

$$B=(S+E_X+E_Y+E_Z)/4\qquad\text{and}\qquad B+1-S.$$

Use $(S+E_X)/2$ for the parity lower bound. This charges failures without postselection. The polynomial arithmetic and capacity choices use integers at the decimal rates. Reported bounds below round outward. The interval width measures unscored overflow histories.

| Per-spin rate | Common cap $k$ at depth 108 | Total blank bits | Overflow probability | Bell fidelity interval | Bits at overflow ≤ $10^{-6}$ |
|---:|---:|---:|---:|---:|---:|
| 0.01% | 2 | 88 | 0.00012027 | [0.999846, 0.999967] | 148 |
| 0.1% | 5 | 176 | 0.00015824 | [0.996507, 0.996666] | 256 |
| 1% | 17 | 464 | 0.00036534 | [0.743842, 0.744209] | 564 |
| 5% | 48 | 968 | 0.00057646 | [0.250345, 0.250922] | 1,060 |

At 0.1%, $k=4$ on each body would overflow with probability 0.001472, above the 0.001 target. At the same rate the shorter parity flight can use $k=4$ and 148 bits with success at least 0.996060. A different design assigns depths from the actual visit counts and splits allowed overflow equally among bodies. Caps 5,4,4,5 then require 154 bits for Bell recovery at 0.1%, with fidelity at least 0.996385. Tailoring gives the apparatus extra information about the orbit.

The separate-blank reference charges three bits per participant encounter, 936 or 858 bits in all. It assumes successive clean registers can be supplied in that order. The common finite store needs neither a pointer advanced by a remote controller nor an eraser. Its size, cleanliness and complex local operation are supplied. Indefinite service would need a further physical mechanism.
