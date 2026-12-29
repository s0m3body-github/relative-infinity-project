# How Much Calibration Information Can Waiting Replace?

**A Hamiltonian Model of Measurement, Predictive Memory and Physical Information Acquisition**

Relative Infinity™ · Working paper for independent review · 25 December 2026

[Paper · 10 pages](waiting.pdf) · [Supplement · 4 pages](snapshot.pdf) · [Download the complete review packet](https://raw.githubusercontent.com/s0m3body-github/relative-infinity-project/main/synthesis/consolidation/world/relational/observer/calibration/review-packet.zip) · [Questions for reviewers and prior work](review.md)

[Later verification of the finite counts and instrument assumptions](../../../../../../repo/publication/diligence/papers/calibration.md) · [Unsigned review sheet](../../../../../../repo/publication/diligence/papers/signoff.md)

**Can waiting make prediction harder?** On one fixed instrument a snapshot at time 10 distinguishes every gain. At time 14 three gains produce identical velocities at all 352 stations, yet call for different future decisions. [When Waiting Hides a Distinction](snapshot.md) explains why retaining an earlier observation helps and when five permanent bits about the instrument suffice. This extension has its own proof and numerical checks. The original paper is unchanged.

## Physical resources of prediction

At an unknown stopping time a machine must predict whether a target will move. At 353 possible gains, connected to 352 probes, an ideal observer with simultaneous velocities can do without a supplementary message after ten contact-time units. It still needs 18 bits for the future questions. Allow two parts per million of unknown threshold error and even that same time-ten snapshot can be ambiguous.

The paper studies **distributed availability**. It assumes an exact independent laboratory clock and correlated driver placement, one sample, a simultaneous velocity vector and a helper who sees the true gain. Position, the writer itself, instrument tags and later readings are unavailable. A separate [project investigation](https://github.com/s0m3body-github/relative-infinity-project/blob/c54cf36e033a9da04e3d190dd5c0be1e1f42af81/synthesis/consolidation/world/relational/observer/collection.md) studies bringing information to one body.

For an unknown constant writer and a horizon of $H$ identical writes, the minimum number of calibration messages grows as $K(H)=\Theta(H^2)$ and the number of predictive states as $M(H)=\Theta(H^3)$. For the rational catalogue with denominator cap $Q$ and horizon $3Q$, the minimum number of supplementary gain symbols under the stated worst-case velocity errors satisfies

$$
S(Q,T,\delta,\rho)=\Theta\left(1+Q^2[\delta+\rho+e^{-\lambda_0 T}]\right).
$$

Here $T$ starts at contact entry, $\delta$ bounds sampling error, $\rho$ bounds static threshold error and $\lambda_0$ is the slowest nominal barrier instability rate. A longer wait reduces the exponential term. The order estimate permits individual deadlines at which the snapshot loses information. Retaining past samples for free changes the observation contract.

The [physical memory experiment](https://github.com/s0m3body-github/relative-infinity-project/blob/main/synthesis/consolidation/world/relational/observer/snapshot-physical.md) asks how a moving observer can use a transient distinction. Its [evidence ledger](https://github.com/s0m3body-github/relative-infinity-project/blob/main/synthesis/consolidation/world/relational/observer/snapshot-runs.md) includes the initial failed preparation, intervention controls and reset errors. This separate simulation has no laboratory validation.

## Reproduce the paper and supplement

Use Python 3.10 or later with the standard library. Run these commands from this directory or the extracted packet. Keep the two checkers and [witnesses](witnesses.json) together. No installation, random seed, network or project imports are required.

```sh
python3 -I -S check.py
python3 -I -S check_snapshot.py
```

The [supplement checker](check_snapshot.py) reuses the [paper checker](check.py) and computes its own indices. Expect three equal late vectors with answers 11, 01 and 00, 496 pairs of instruments and a final PASS. The separate [supplied implementation](https://github.com/s0m3body-github/relative-infinity-project/blob/main/synthesis/consolidation/world/relational/observer/snapshot_supplied.py) is included in the packet as `snapshot_supplied.py`. Run it there with `python3 -I -S snapshot_supplied.py`. The finite checks leave the continuous arguments for mathematical review.

The packet includes four project result files in `evidence/`. Verify the extracted files with `sha256sum -c SHA256SUMS`. The earlier [paper-only kit](https://raw.githubusercontent.com/s0m3body-github/relative-infinity-project/main/synthesis/consolidation/world/relational/observer/calibration/review-kit.zip) remains available. To rebuild the [paper source](manuscript.typ) and [supplement source](snapshot.typ) use `typst compile manuscript.typ draft.pdf` and `typst compile snapshot.typ companion.pdf` with Libertinus Serif and DejaVu Sans. Keep both sources together. PDF metadata can differ across builds.

### Reading the paper check

* Each denominator cap prints the gain count, state count and exact least gap. The next two lines give symbol counts at times 0, 2, 4, 6, 8, 10 and 12 with sample error zero and one quarter of the minimum gap. For 1,024 expect 353 gains, 241,169 states and quarter-gap counts `353 353 232 30 5 1 1`.
* The unfinished pair at station 174 prints integer bounds in units of ten to the minus 120. False in the last field means the calculation used the in-contact formula. Both velocity intervals are strictly internal to the encounter.
* The final six rows give the settled test and the six snapshot guarantees at times 10, 12, 14, 16, 20 and 24. Manufacturing radii are **tenths** of a nominal gain ppm. Row 45 must end with two true entries. Rows 50 and 100 must have no true entries.
* A failed interval comparison raises an exception. The indices in the hints are proposals. Try changing a separating index to a distant station and check that an invalid proposal is rejected. Each accepted witness is proved by the computed inequalities. Independent searches can use other valid witnesses.

The checker evaluates the reduced equations in Sections 6–8. The earlier solver used a squared Jacobi coordinate. This one propagates all three functions. Both use the same physical reduction. Matching answers give an implementation check within the project. They cannot establish uniqueness of the physics, the asymptotic proofs, the design of the earlier launch arc or independent human replication.

Martin Hajduch leads Relative Infinity™. The [review record](review.md) describes the mathematical and computational contributions, including assistance from OpenAI Codex and ChatGPT. Independent specialist assessment and human author approval remain open.

For the original physical description see the [bank](https://github.com/s0m3body-github/relative-infinity-project/blob/c54cf36e033a9da04e3d190dd5c0be1e1f42af81/synthesis/consolidation/world/relational/observer/cost-time.md) and [launch arc](https://github.com/s0m3body-github/relative-infinity-project/blob/c54cf36e033a9da04e3d190dd5c0be1e1f42af81/synthesis/consolidation/world/relational/observer/writer-math.md). The paper specifies its own simpler terminal mechanism at that arc. The acquisition theorem uses only its binary contract.
