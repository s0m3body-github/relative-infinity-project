# How Much Calibration Information Can Waiting Replace?

**A Hamiltonian Model of Measurement, Predictive Memory and Physical Information Acquisition**

Relative Infinity™ · Working paper for independent review · 25 December 2026

[Read the paper](waiting.pdf) · [Source](manuscript.typ) · [Review questions and prior work](review.md) · [Standalone check](check.py) · [Witnesses](witnesses.json)

At an unknown stopping time a machine must predict whether a target will move. At 353 possible gains, connected to 352 probes, an ideal observer with simultaneous velocities can do without a supplementary message after ten contact-time units. It still needs 18 bits for the future questions. Allow two parts per million of unknown threshold error and even that same time-ten snapshot can be ambiguous.

The paper studies **distributed availability**. It assumes an exact independent laboratory clock and correlated driver placement, one sample, a simultaneous velocity vector and a helper who sees the true gain. Position, the writer itself, instrument tags and later readings are unavailable. A separate [project investigation](https://github.com/s0m3body-github/relative-infinity-project/blob/c54cf36e033a9da04e3d190dd5c0be1e1f42af81/synthesis/consolidation/world/relational/observer/collection.md) studies bringing information to one body.

## Reproduce the two tables

From this directory, or inside the extracted review kit, use Python 3.10 or later with the standard library. The checker reads only the adjacent JSON hints. No installation, random seed, network, or project imports are required. The kit adds two original result packets in `evidence/` and a digest manifest.

```sh
python3 -I -S check.py
```

With the kit, check integrity using `sha256sum -c SHA256SUMS`. To typeset the text use `typst compile manuscript.typ draft.pdf` with Libertinus Serif and DejaVu Sans. PDF metadata can differ across builds.

* Each denominator cap prints the gain count, state count and exact least gap. The next two lines give symbol counts at times 0, 2, 4, 6, 8, 10 and 12 with sample error zero and one quarter of the minimum gap. For 1,024 expect 353 gains, 241,169 states and quarter-gap counts `353 353 232 30 5 1 1`.
* The unfinished pair at station 174 prints integer bounds in units of ten to the minus 120. False in the last field means the calculation used the in-contact formula. Both velocity intervals are strictly internal to the encounter.
* The final six rows give the settled test and the six snapshot guarantees at times 10, 12, 14, 16, 20 and 24. Manufacturing radii are **tenths** of a nominal gain ppm. Row 45 must end with two true entries. Rows 50 and 100 must have no true entries.
* A failed interval comparison raises an exception. The indices in the hints are proposals. Try changing a separating index to a distant station and check that an invalid proposal is rejected. Each accepted witness is proved by the computed inequalities. Independent searches can use other valid witnesses.

The checker evaluates the reduced equations in Sections 6–8. The earlier solver used a squared Jacobi coordinate. This one propagates all three functions. Both use the same physical reduction. Matching answers give an implementation check within the project. They cannot establish uniqueness of the physics, the asymptotic proofs, the design of the earlier launch arc or independent human replication.

For the original physical description see the [bank](https://github.com/s0m3body-github/relative-infinity-project/blob/c54cf36e033a9da04e3d190dd5c0be1e1f42af81/synthesis/consolidation/world/relational/observer/cost-time.md) and [launch arc](https://github.com/s0m3body-github/relative-infinity-project/blob/c54cf36e033a9da04e3d190dd5c0be1e1f42af81/synthesis/consolidation/world/relational/observer/writer-math.md). The paper specifies its own simpler terminal mechanism at that arc. The acquisition theorem uses only its binary contract.
