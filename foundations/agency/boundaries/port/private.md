# Exactly how many private bits does an observer need?

[Experiment](README.md) · [First prediction](marker-protocol.md) · [Refinement](spacing-protocol.md) · [Receiver](spacing.py)

## Contract and result

A path goes through, or two arms reflect independently. The [site equations](dynamics.md) are known. Any initial layers are allowed, fixed independently of the observer's private preparation. It receives $b$ independent fair bits once. Conditional on these bits it is deterministic. It may use any causal probing strategy, with exact local timing and unlimited deterministic working storage. The hidden world cannot see the seed before initialization. All local readings are noiseless.

The flight time $n$ is unknown, even and between 4 and a public even cap $H\ge32$. Take an integer $4\le r\le64$. Require success with probability at least $1-1/r$ on **each** allowed world. Only the first declaration counts. A wrong, absent or late answer fails. The deadline is $n+L-1$ where

$$
L=\lceil\log_4(256rH)\rceil,\quad
D=2\lceil L/2\rceil,\quad
J=\left\lfloor\frac{H-4}{D+2}\right\rfloor.
$$

**Claim.** With this deadline, the minimum number of private fair bits, for either the geometry alone or the geometry together with the flight time, is

$$
b_*=\lceil\log_2(rJ)\rceil .
$$

At fixed risk this is $\log_2 H-\log_2\log H+O(1)$. The deadline is a design choice. We make no claim that its additive constant is optimal. A relaxed deadline of $H$ for all sizes needs **zero** private bits by the deterministic latch. The price here is for deciding promptly even in unexpectedly small worlds.

## Lower bound allowing adaptive control

Fix a proposed policy with $K=2^b$ deterministic seeds. Construct a common sequence of **incoming** pairs $I$, which the port can convert to raw readings given its earlier drives. The first $s-2$ such pairs can be prescribed arbitrarily in a world of either type of length $s$. Two more pairs complete both parity constraints. After that, the emitted signals and geometry determine the rest. This follows from the [prefix characterization](dynamics.md). In particular a prescribed initial sequence works simultaneously for every seed, even though their raw readings and emitted signals may differ.

Run the following construction on paper, without observing the realized seed.

1. For round $i=0,\ldots,J-1$ set $s=4+i(D+2)$. Keep the sequence constructed so far. Pad with zeros if necessary and repair both parities in slots $s-2,s-1$. This defines a possible **arms** world of length $s$.
2. In that world at least $(1-1/r)K$ seeds have to declare arms by $s+L-1$. Choose one such seed that has not already been marked. Append to the sequence exactly the incoming symbols that this seed encounters up to and including that deadline. Extend a stopped policy by idle drives if necessary. Mark the seed. The sequence now has length $s+L\le s+D$.
3. At each step the sequence still fits in $H-2$ slots. Complete it as the initial activity of **one through path of length $H$**. Every marked seed makes the same first declaration as in its own short world, because the prescribed common inputs reproduce all its local reactions up to that declaration. This holds even if it committed before the short world's first genuine return.

If more than $K/r$ seeds are ever marked, this long world already contradicts the guarantee. Otherwise an unused successful seed exists in the next round since $1-1/r>1/r$. Therefore $J\le K/r$. The long world may depend on the public strategy. It is fixed before sampling any actual seed. This proof only used the binary answer.

## First upper bound and the missing bit

Prepare one of $K$ distinct length-$L$ pilot words, emit it once, then emit zeros. The four symbols are silence, left, right and both. Search for the selected word or its side swap at even starts $s\ge4$. Each tick finishes one more rolling window after an initial fill. The first match declares its orientation and start. The true match starts at $n$, including if the word is longer than the line.

Use a family whose words and their side swaps are all distinct, with **no proper nonempty suffix of any word equal to a prefix of any word**, including itself. The starting construction is a variant of established [non-overlapping codes](https://arxiv.org/abs/1303.1026). A false match cannot extend into the true word, even if the overlap is only one symbol. Hence every potential earlier match over **all** seeds lives entirely in the common initial sequence. Distinct possibilities occupy starts at least $D$ apart. At most $A=\lfloor(H-4)/D\rfloor$ seeds can fail.

The [first detector](marker.py) used $\lceil\log_2(rA)\rceil$ private bits. The [first tests](marker.json) attained the full $A$ false matches in both geometries. This left nine one-bit gaps against the lower bound. A better detector can use a constraint imposed by propagation itself.

## Closing the gap with one running parity

For a pair, call its XOR the pooled bit. Every allowed initial sequence has zero pooled parity over its even indices. Require **odd** pooled parity over even offsets in every emitted word. Swapping the sides preserves this property. Test that the even pooled parity strictly before a candidate start is zero. This uses one extra accumulator updated as symbols leave the comparison window.

Two possible matches cannot now start exactly $D$ apart. The first word flips the check. When $L$ is odd, the remaining padding slot is at an odd offset and cannot repair it. The next valid start is at least $D+2$ away. The real start also passes the check. Thus at most $J$ different seeds can have earlier matches. Taking $b_*$ bits suffices if enough words exist. This upper bound supplies **both** answers.

For a matching adverse preparation put distinct words of opposite orientation at $4+i(D+2)$ and use the two repair pairs after each block to restore even and odd sums on both sides. Fill unused slots with zeros. The [layer inverse](watch.py) realizes this as one starting state on either geometry of length $H$. There are exactly $J$ wrong seeds. Packing at spacing $D$ with two initial repair pairs instead tests the original readout, with and without the new gate on the very same signals.

## Supply of words

Take $k=\lceil\log_4(2L)\rceil$. Begin with $k$ double pulses and a left pulse. End with a symbol other than a double pulse. Forbid a run of $k$ double pulses anywhere in the remaining tail. These rules also hold after side exchange with a right orientation symbol. Short overlaps fail at the last symbol. A longer overlap would repeat the starting run inside the word, impossible because of the orientation symbol and the tail restriction.

Among the $4^{L-k-1}$ tails exactly half satisfy the parity requirement. For $L\ge8$ the tail contains two even positions at least $k$ apart. For 8 use offsets 4 and 6, for 9 use 4 and 8. For $L\ge10$, $L\ge2k+4$ (also at every subsequent jump of $k$), so the first and last even tail positions suffice. After imposing parity every specified block of $k$ tail symbols still has uniform marginal law, since at least one even position lies outside. The same holds for the last symbol. By a union bound, with $x=4^k/L\in[2,8)$, the supply is at least

$$
\frac{4^{L-k-1}}2\left(\frac34-\frac{L}{4^k}\right)
=\frac{4^L}{L}\frac{3/4-1/x}{8x}
\ \ge\ \frac{4^L}{128L}.
$$

The last factor takes its minimum over the closed interval at an endpoint. This gives at least $2rH/L$ words, enough for $2^{b_*}\le2rJ$. The [implemented construction](spacing.py) also counts valid tails independently by tracking the trailing run length and current parity.

## What was paid for

The exact minimum counts **private random input**, including any hidden initial observer variable used as its substitute. It assumes equal seed weights. It puts no upper bound on the resources of a competitor. For the construction one can store a $2L$-bit word, a $2L$-bit window, one parity bit, local clock, seed, comparison logic and output latch. The public codebook can be enumerated or built into hardware. The comparison and update must finish within a tick. The simulator charges ticks, registers and private alternatives, with no physical gate-delay calibration. Preparing and restoring blanks, constructing an independent source and supplying the energy remain open. The count excludes these costs and the external verifier.
