# Can each site learn how large its group is?

[Study](README.md) · [Plan](extent-plan.md) · [Local measurements](extent.py) · [Results](extent.json)

The [formation experiment](ring.md) verifies groups by interventions from outside. A site has only its own claims. Give it a way of measuring the extent of its current group. The verifier retains the old graph for scoring. The local rule receives no group size, position, address list or site identifier.

## A group with ends

On a copy of the state at epoch 16, hold search closed. Launch one bit per site in both directions. Each tick forward the incoming signal to the opposite face. A signal takes one tick per edge. A site counts successive carrier arrivals separately on the two ports, stopping a count at the first silence. A zero payload is distinguishable from silence in the first control.

Suppose the working component is a path. With $d$ working edges between the reader and one end, exactly $d$ sites send it a signal from that direction before the first silence. After silence on both sides its size reading is

$$
1+d_\text{left}+d_\text{right}.
$$

The count is one on an isolated site. The same calculation works on a path covering the entire ring except for one missing edge. Every tested path gave the right size with reliable silence. Identity of distant sites is a different question. A window with just one end seen gives an undecided reading. Seeing neither end leads to a revisable period estimate below.

## What silence costs

A separate payload carrier is a strong physical assumption. A silent unavailable neighbour can already reveal a failed contact with a deterministic test pulse. It would be circular to assume such a signal when arguing that only private uncertainty can reveal a connection.

On the same working links let a closed transmitter instead supply a permanent counterfeit carrier with bit zero. A mistaken open receiving shutter can now admit that stream and forward it. Before the count, repeat the local word comparison on existing offers only. An unmatched claim survives $r$ independent rechecks with probability $2^{-br}$ in the uniform model. A genuine reciprocal contact is preserved. Conditioned on $u$ unilateral claims the union bound for at least one survivor is $\min(1,u2^{-br})$. These rechecks do not create a new payload link. Under exact copying they cannot expose an imitation.

The table reports worlds with at least one wrong **or undecided** local size out of 4096 at 12 sites. No intact cycles occurred in these three batches. The readout was taken after 32 ticks.

| Imitation of the comparison probes | No recheck | One | Two | Three |
|---|---:|---:|---:|---:|
| Independent, one-bit probes | 1992 | 1232 | 702 | 388 |
| Independent, four-bit probes | 327 | 19 | 2 | 0 |
| Perfect copy, four-bit probes | 4090 | 4090 | 4090 | 4090 |

Among the 336 affected individual readings without rechecks in the four-bit independent case, 333 were undecided. The zero after three checks is a finite observation. It is not a zero error guarantee. The perfect copier also faces a restricted observer here. A constant counterfeit carrier could be challenged by a different code. The table measures the stated detector, without asserting impossibility against every extension.

## No ends and no names

On an intact ring of size $n$, consider the successive bits arriving from the left, prefixed with the reader's own launch. They are rotations of one cyclic word. No other site's index reaches the reader. A first match to the reader's single bit is a poor test of having travelled all the way around. The first return is correct only when all $n-1$ other bits differ from the reader's. There are exactly two such words for one specified reader and none where every reader succeeds for $n>2$.

Instead store the stream and take the smallest positive shift consistent with all overlapping bits so far. A shift with no overlap is the provisional upper choice. After at least two circulations the estimate at every site equals the least cyclic period of the launch word. The true size always fits. Any shorter candidate $d<n$ must already pass at every residue modulo $n$ since at least $n+d$ bits are present. This is equivalent to invariance under the cyclic shift by $d$.

A word is primitive if it has no shorter repeating block. Every length-$n$ word repeats a unique primitive block of some divisor length $d$ of $n$. Therefore the number of successful binary preparations is

$$
P(n)=2^n-\sum_{\substack{d\mid n\\d<n}}P(d),\qquad P(1)=2.
$$

This counts words with a specified origin, without dividing by the number of rotations. The [exhaustive tests](extent.json) compare against a separate cyclic-shift check at every site on every binary word from size 3 to 14.

| Intact ring | All correct after two circulations | All binary words |
|---:|---:|---:|
| 4 | 12 | 16 |
| 6 | 54 | 64 |
| 8 | 240 | 256 |
| 12 | 4020 | 4096 |
| 14 | 16254 | 16384 |

At size 12 the shorter 16-tick read succeeded jointly on 3444 words. At 24 and 32 ticks it succeeded on 4020. A finite record still cannot certify a size with no limit or preparation promise. A ring twice as large with the pattern repeated twice gives the same local stream forever. This is a symmetry problem of [anonymous networks](https://www2.cs.sfu.ca/~tiko/publications/anonyPt1.pdf), independent of what the system is made of.

## Replace the sources

Fix all but $k$ consecutive initial bits at zero and enumerate the rest. On the 12-site ring, one free site gives one successful word out of two, six give 63 out of 64, and twelve give 4020 out of 4096. More source entropy can lower this success fraction. The location of the fixed block is an external resource in this control.

All-zero launches give a period of one everywhere. Flipping one designated launch to one makes the word primitive for every tested size. A single asymmetry can do that job deterministically. Preparing the exact same tape in advance also preserves every recorded history and estimate. The asymmetry in a pinned single mark must be supplied somehow if the system initially has no distinguished site.

The physical readout requires a carrier state, two counters, a finite stream memory, a launch clock and the ability to suspend contact search. All sites perform it concurrently. A verifier still decides whether an estimate was correct. No site has learned to infer a unique subjective or material boundary from this protocol.
