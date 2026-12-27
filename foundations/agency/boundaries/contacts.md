# Can contact be inferred from what four cells do?

[Initial predictions](protocol.md) · [Device](contacts.py) · [All schedules](issued/contacts.json) · [Intervention budget](queries.md)

## A boundary for a declared task

Assign each input bit and its local action record to a port. A partition is compatible with independent operation if, for every block, varying all inputs outside the block while holding its own fixed never changes any of its outputs. The outputs may be a single snapshot, a transcript or the responses to later disturbances. Different choices give different questions. All public drives and clocks are held fixed across a comparison.

Draw a directed edge $i\to j$ if a change to bit $i$ alone changes output $j$ in at least one context. A partition meeting the condition cannot cut any such edge. Conversely, if no edge crosses, changing exterior bits one at a time leaves every interior output fixed. This proves that the **finest** compatible partition consists of the connected components after ignoring edge direction, and that every coarsening is compatible. It requires the complete product of independent preparations. Keep the whole set of compatible answers. Even one-way influence joins blocks under this definition.

The inference procedure sees prepared bits and pairs of local challenges and committed answers. It receives no pairing, schedule or required number of groups. It uses five trials under an affine promise, then a different check compares all sixteen preparations, including the eleven withheld joint changes, on every candidate partition. Ports are also renamed and a varying local target is supplied in a separate control. This is external verification. The physical units have no access to the inference procedure.

## One fixed world, three different answers

Each cell predicts its local reply from a stored bit. Its answer XOR the challenge gives that bit. A reply is the challenge XOR the target drive XOR the incoming neighbour bits. Flipping the prediction by the observed mismatch makes the next bit the drive XOR the arrivals. On a continuously connected line with one tick per edge, fixed zero drive and sites labelled 1 through 4, the initial word $(a,b,c,d)$ evolves as follows.

| Tick | Observable word after local challenge cancellation | Finest blocks | All compatible partitions |
|---:|---|---|---:|
| 0 | $(a,b,c,d)$ | 1 / 2 / 3 / 4 | 15 |
| 1 | $(b,a\oplus c,b\oplus d,c)$ | 1234 | 1 |
| 2 | $(a\oplus c,d,a,b\oplus d)$ | 13 / 24 | 2 |
| 3 | $(d,c,b,a)$ | 14 / 23 | 2 |
| 6 | $(a,b,c,d)$ | 1 / 2 / 3 / 4 | 15 |

The six-step map is the identity even though signals continue to cross. The [path theorem](path.md) gives a family of such recurrences. A six-step snapshot is also consistent with four independent bits held in place. Retaining the first update forces all four into one block. Flipping just site 2 before the last update alters sites 1 and 3. The same terminal record therefore has different implications depending on which interventions are available.

For uniformly distributed initial bits every intact snapshot here is itself uniformly distributed, since the maps are invertible. Even the joint histogram at one time cannot distinguish this propagation from four isolated cells. A pairing of inputs with their outputs is essential. The [earlier replay test](../feedback.md) concerns a different conditional law.

## What changes with distance?

Connect 1 to 2 and 3 to 4 permanently. Independently allow or suppress each of six launches in each direction across the bridge between 2 and 3. Packets cost $d$ ticks to cross, with a pipeline of $d-1$ retained positions per direction. A closed gate blocks new launches and lets earlier packets finish. The final read is at $5+d$. An interruption of the whole circuit instead holds every cell, packet and launch index for two slots before resuming.

| Delay $d$ | Schedules with a single compatible partition at the final instant | Schedules allowing all 15 at the final instant | Both directions visible over time | Both visible, no two-crossing trip |
|---:|---:|---:|---:|---:|
| 1 | 0 | 121 | 3,969 | 98 |
| 2 | 3,335 | 64 | 3,969 | 197 |
| 3 | 0 | 256 | 3,969 | 449 |
| 4 | 3,645 | 1 | 3,969 | 1,169 |

All 4,096 calendars per delay are given equal weight as test cases. The full history requires one block for 4,095, with the two exterior pairs separate only for a never-opened bridge. The first possible crossing is visible at its first arrival because its source still depends on a local bit. For odd delays every route changes site parity with elapsed tick parity. At the even final deadline only same-parity inputs can appear. This accounts for the zeros in the first column. Even delays break that parity restriction. Comparing the final columns without considering the different deadlines would be misleading.

The last column counts schedules that permit influence in both directions but lack even one allowed outward trip followed by a return. For launches $t,u$ in opposite directions, a two-crossing walk requires $u\ge t+d$ and $u-t-d$ even. A carrier can only spend the intervening time bouncing along the adjacent pair. The walk must return by $5+d$. This is a geometric opportunity for feedback. Multiple allowed paths can cancel by XOR, so the existence of a walk alone does not establish a net returned effect. For example, two simultaneous sends with no later launch cannot form a round trip.

## Controls that can defeat a boundary claim

* **Parallel copies.** Prepare $(a,b,b,a)$. At unit delay a live bridge and two disconnected pairs feeding each inner bit back locally have exactly the same history by reflection symmetry. Flipping just one inner copy breaks the equality at the next update in each of six timing tests. The copied preparations alone violate the independent-input premise of the partition argument.
* **Traffic.** Two identical contributions to the receiving XOR cancel. Sending duplicate packets is indistinguishable from silence through these action ports. Cutting just one duplicate would be a different instrument. The model counts the duplicate as two contributions with a shared delay.
* **Storage.** A chain of fresh cells, including the global pause, gives the same scheduled logical records as a reused cell at matching active ticks. At tick two a disturbance to the original physical cell still affects actions only for the reused implementation. The pause is a stipulated hold, with no free evolution during a stopped tick.
* **Nonlinear contact.** Replace one output by $a\oplus bc$ and keep the other three unchanged. Baseline plus four singleton pulses suggests all 15 partitions. Exhaustive interventions leave only two. This adverse control motivated the [next theorem](queries.md).

Across 16,384 pairs of directional calendars and delays, the workers checked 2,228,224 initial-word and read-time combinations, plus control treatments. The issued reduction has a failing test from passing a list to a cache. Its independent worker used a tuple and the 15 versus two result is in the reduction. [Failure and recovery](runs.md).

These tests distinguish functional dependence, timely reciprocal contact and material persistence. None supplies a criterion for which physical states feel like a single subject.
