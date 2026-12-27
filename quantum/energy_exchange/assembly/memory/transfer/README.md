# Can a record move without a designated carrier?

**Yes, in a finite collision model.** Four moving bodies obey the same rule whenever two meet. In one repeating example the information in a single spin spreads across three bodies, becomes readable on a different body, then returns intact to the original one. There is no bus, reset or new incoming wave. Geometry and timing do a great deal of work.

[The particle question](../../README.md) · [Earlier carrier](../README.md) · [Rule and classical control](gate.md) · [Free trajectories](geometry.md) · [Return experiment](ring.md) · [Loss and visibility](dependence.md) · [Checks and reproduction](runs.md) · [Assumptions](inventory.json)

## The surprising part

Imagine disturbing one particle at a time to find the memory. In one phase every individual reading is independent of the stored spin. Even two bodies together tell us nothing. Yet replacing **any one** of three particular bodies destroys the ability to recover the spin. The fourth can be replaced without damage.

In a later phase one body reveals a component of the spin, but all four are needed to recover the entire state. The [full history](dependence.md) shows that the particles needed for recovery change with time even though the apparatus, trajectories and microscopic law remain the same.

| Time in the selected experiment | Smallest set carrying the entire spin | What a single body can reveal |
|---|---|---|
| Start | 0 | All components on 0 |
| Period 1 | 1, 2, 3 | Nothing |
| Period 4 | 0, 1, 2, 3 | One component on 1 |
| Period 11 | 1 | All components on 1 |
| Period 12 | 0 | All components on 0 |

We checked the complete transfer by starting with an entangled reference that never took part in the collisions. The reference and receiving spin recovered the same Bell state. Taking an unread copy of one component could leave the eventual answer to that question perfect and halve the Bell overlap. This separates a successful classical reading from preserving the full quantum state.

## Why this is a demanding example

The rule combines a conditional phase and the same quarter turn on each of two internal spins. Free motion supplies their order. The first experiment on a line asks the bodies to compute the parity of three initially fair signs. Whichever particle misses the first of three pairwise encounters eventually holds the bit. A reversible deterministic model with four internal states per particle also succeeds. For this task no fresh choices are required.

The [five-body calculation](geometry.md) shows how rarely reading a fresh particle really implies that the memory moved there from one earlier holder. Under the stated continuous distribution only 1 in 19,200 launches first localized the bit before meeting the receiving pair and later delivered it to a new body. Other successful outputs formed directly from a shared pattern.

Letting bodies meet again on a ring removes the requirement for a prepared receiving pair. The example above was selected from that search. For the corresponding speed set 1,2,3,5, the chance of an X record first being accessible on an original body at some period boundary and later on the receiver is 13/864. A fixed detector without knowledge of the route, choosing the best common period through 64 after reviewing the data, succeeds only 589/1152 of the time on the parity test. These are different questions. [Population results and tolerances](ring.md)

## Interpretation for the emerging self

The distinction between where a record is visible and where it is vulnerable gives an operational way to locate a distributed memory. It is relative to what will be asked later. Tests of a single binary answer can miss the loss of other alternatives.

We supplied the initial spins, the crossing law, free paths, timing and detector. The mechanism requires no special species of carrier. It still relies on ordered motion, and the system has no way to correct a disrupted route. The model establishes no learning in real atoms, physical origin of randomness or subjective experience.

The [local repair experiment](repair/README.md) keeps the route and collision law, equips each body with seven spins and gives it a finite reversible memory. This can protect the moving state against independent phase errors. An extra check at the wrong time can also destroy a return that would otherwise have succeeded.

The [returning environment](repair/bath/README.md) experiment keeps the four unencoded spins. At selected speeds the source of the disturbance comes back and reverses the damage. A joint phase on two passing spins survives the return and can be detected without recording their starting positions.
