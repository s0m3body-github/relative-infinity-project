# Hidden Phase · Open review

[Current paper (PDF)](../hidden-phase/Hidden-Phase.pdf) · [Read online](../hidden-phase/paper.md) · [Original release](https://github.com/s0m3body-github/relative-infinity-project/releases/tag/v2026.12.22) · [Open a review issue](https://github.com/s0m3body-github/relative-infinity-project/issues/new?template=hidden-phase.md) · [Read existing reviews](https://github.com/s0m3body-github/relative-infinity-project/issues?q=is%3Aissue%20%22Hidden%20Phase%22)

**[Arb and direct propagation](../../../../synthesis/consolidation/returns/pattern/compact/balls/README.md)** · [Hypotheses and the remaining uniformity question](next.md)

**[The missing pole factor](norming.md)** · [Download the illustrated addendum](../hidden-phase/Hidden-Phase-Addendum.pdf) · [Read the coefficient proof](coefficient.md)

**[Four crossings the pulse forecast missed](returns.md)** · Three of the four missed distinctions persisted on every grid. One changed with refinement. A fifth pair outside the planned comparison explains why one receiver needs 16 labels instead of 15. The [replay](returns.py) includes the original reflection failures and the [boundary controls](data/boundary.json).

[![Aperture cuts near the four unexpected peaks](crossings.svg)](returns.md)

**[When sharing a label stops saving information](offsets.md)** · A receiver one unit behind the matched pulse can give two opposite departures the same prediction. For the entire preparation interval, coding the two directions separately still achieves the optimal leading cost. The [unit-offset argument and witnesses](one-unit.md) cover every interior speed under the uniform aperture assumptions.

[![Moving receiver cost by distance from alignment](receiver-offset.svg)](offsets.md)

The [field comparison](offset-field.md) tested twelve positions with 21 new inputs. Compare the [forecasts](data/launch-forecast.json) with the [recorded contrasts](data/launch-score.json) and [full pair audit](data/all-pairs.json).

**[What changes when the receiver starts a few units ahead?](dilation.md)** Under the uniform scattering assumptions, a receiver starting at the origin needs **more than twice as many preparation labels** asymptotically as a pulse-centred receiver at the same exact interior speed. The [strict convexity argument](curvature.md) bounds the ratio above by 2.0922 in combination with the disk enclosures. This concerns continuous histories. Both costs grow as the double logarithm of the deadline in bits. [Inspect all 132 disks](data/dilation.json) · [Check the 1,855 numerical comparisons](data/curvature.json)

**After the addendum.** The [zero-offset receiver argument](matched.md) gives a conditional lower bound of 36.9898% on the limiting matched reading throughout the phase interval. It uses exact speed. The [complex phase note](complex.md) compares four predictions with archived signals. Both arguments require independent review.

The [267 initial predictions](data/outgoing.json) preceded the [long field comparison](prospective.md). At 6400 the corrected profile improved the complex field error on all 45 tested inputs against each alternative. [Five-deadline results](data/panel-score.json) · [Exact counts](data/panel-counts.json) · [Short Fourier checks](data/phase-controls.json)

**Counting correction.** The geometric set specified in the frozen protocol contains 19 inputs. Seven also occur in the uniform set of 33, giving 45 distinct preparations. The archived text says five shared inputs. The code already followed the stated phase formula.

Hajduch’s choice of either edge works at a separation of 0.68. A centred comparison reduces it to 0.67, improving the original lower coefficient by **71.64 times** for the full reading history. The [earlier derivation](history.md) remains available. The improvement concerns labels. The bit growth order is unchanged.

The [new speed check](speed.md) encloses the velocity integral between **0.038776385 and 0.039235489**. Under the individual scattering assumptions this integral bounds the full-interval label count per unit deadline from below in the limit. The [proposed uniformity proof](uniform.md) would turn that bound into an equality. The analytic passage to the measured charge is the priority for independent review.

**Revised Part III** incorporates Hajduch’s [first-column cancellation](uniform.md#7-the-first-column-cancellation-at-zero). It separates [the scaled residue lemma](uniform.md#5-the-scaled-residue-lemma) from the norm estimate. The full equality remains a claim for independent review.

**Normalization correction.** On a pulse prescribed at 3.75, the earlier conversion returned 4.0723258073. The corrected formula recovers 3.75. The [derivation](norming.md) separates the direct upper residue from the parameter in the matrix. [Nine translated and stationary controls](data/norming.json) preserve both predictions. The displacement changes. The coefficient integral is unaffected.

## What should a reviewer try first?

The supplied check addressed Sections 3, 8 and 9, the endpoint spectra and field propagation. It left Sections 6–7 and the norming conversion unchecked. The current [specialist question](next.md#question-for-a-scattering-specialist) specifies which uniformity in the initial data and in the observation ray would strengthen the conclusion.

| Question | Where to start |
|---|---|
| Does the initial spectral count cover the entire phase interval? | [Contour proof](../hidden-phase/certificate.md) · [1,659 endpoint rows](../hidden-phase/endpoints.csv) · [217,809 original cells, CSV.gz](data/cells.csv.gz) · [Exact minima](data/cells.json) |
| Does the two-pole reduction really give the measured charge? | [Section 6](../hidden-phase/paper.md#6-from-two-poles-to-one-measured-pulse) · [Section 7](../hidden-phase/paper.md#7-from-the-tail-integral-to-a-common-start) · [Saalmann’s theorem](https://arxiv.org/pdf/1807.00623#page=3) |
| What does the revised coefficient assume? | [Snapshot and full-history comparison](history.md) · [Rational inequalities](contrast.py) |
| Is each speed counted once, and how large is the integral? | [Derivative proof](speed.md) · [2,112 integer evaluations](data/speed.json) · [Resolution bounds](band.py) |
| Is the proposed equality justified? | [Exact counting argument](coefficient.md) · [Uniform limit for integrated charge](uniform.md) · [Specific questions](question.md) |
| Does a fading linear signal ever cost another bit? | [Four-time calculation and error model](https://github.com/s0m3body-github/relative-infinity-project/blob/main/foundations/hidden_phase/review/linear/README.md) |
| What did the extra window, nine packets and twelve frozen cases show? | [Results and controls](https://github.com/s0m3body-github/relative-infinity-project/blob/main/foundations/hidden_phase/review/experiments.md) · [Held-out frequency test](https://github.com/s0m3body-github/relative-infinity-project/blob/main/foundations/hidden_phase/review/experiments.md#does-a-second-frequency-resolve-1511) |
| Is there a matching upper bound on the full phase interval? | [Open questions and next test](next.md) |

## Reproduce the checks

Start in this directory of a checkout of the current main branch. Keep the parent directory with the paper and its verifier. The original release ZIP predates this supplement. An alternative is the [current source ZIP](https://github.com/s0m3body-github/relative-infinity-project/archive/refs/heads/main.zip). No account or network is needed for the standard-library programs after download.

~~~sh
python3 ../verify.py
python3 ../endpoints.py --check ../endpoints.csv
python3 ../precision.py
python3 cells.py --check data/cells.csv.gz
python3 contrast.py
python3 edges.py
python3 resolution.py
python3 speed.py
python3 visibility.py
python3 band.py
python3 dilation.py
python3 curvature.py
python3 strip.py
python3 one_unit.py
python3 jump.py
python3 norming.py --archive
python3 linear/verify_bits.py
python3 linear/budget.py
python3 check.py
~~~

For the new addendum, **speed.py** is the long check. Use **python3 speed.py --quick** to trust the transfer table and verify the enclosures only. **band.py** checks rational bounds on the integral. **resolution.py** supplies a floating-point comparison on a sampled branch. **jump.py** tests algebraic identities, including adverse examples for an unweighted estimate. The limiting argument in Part III requires mathematical review.

Use Python 3.10 or later. To inspect the uncompressed original table, run `python3 cells.py --write cells.csv`. The table includes the closing chord. The most constrained entry is j13, edge 68, from (0.245, 0.073) to (0.244, 0.073), with cosine between −0.832 and −0.831. Subtracting the reserved 0.001 from the minimum projection on minus the real axis leaves **0.001609623598517337794125600**. The shorter endpoint proof recovers all four original minima exactly.

The optional numerical replay uses NumPy and SciPy.

~~~sh
python3 replay.py
python3 norming.py --all-levels
python3 column.py
~~~

For the fixed-step direct scattering test alone, **python3 norming.py --method rk4** needs only the standard library. The adaptive comparison and the independent analytic column probes use SciPy. The archived results are floating-point diagnostics.

The original replay computes the sampled spectral branch from the initial profile and refits the temporal predictions from the archived field samples. The other scripts check arithmetic, recorded observations and detector decisions. They do not prove the scattering theorem or rerun the long nonlinear field simulations.

## How to contribute

Start one [public issue](https://github.com/s0m3body-github/relative-infinity-project/issues/new?template=hidden-phase.md) per claim, or reply to a related issue. Identify the commit, section and equation, or the data row and the first comparison that differs. For a numerical check include precision, units, software versions and a small reproducible example. A mathematical objection needs no code. For corrections, a pull request can link the issue. Please share only material you are free to publish.

The original tag preserves the paper and its certificate as released. The [contribution statement](../hidden-phase/README.md#scope-and-credit) identifies Hajduch as the author of the mathematical proposals and distinguishes project software and AI assistance. This is open mathematical review. No external certification or laboratory result is implied.
