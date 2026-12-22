# Hidden Phase · Open review

[Current paper (PDF)](../Hidden-Phase.pdf) · [Read online](../paper.md) · [Original release](https://github.com/s0m3body-github/relative-infinity-project/releases/tag/v2026.12.22) · [Open a review issue](https://github.com/s0m3body-github/relative-infinity-project/issues/new?template=hidden-phase.md) · [Read existing reviews](https://github.com/s0m3body-github/relative-infinity-project/issues?q=is%3Aissue%20%22Hidden%20Phase%22)

**The time adjustment works.** The original proof samples the array at a common late time and uses a separation of 48. A reviewer’s suggestion reduces this to six by choosing a slightly earlier reading for each pair. A further improvement puts the nearer centre on the window edge. A separation of two then suffices. The resulting lower coefficient for labels is 24 times the one in the original release. The bit growth order is the same. [Proof and assumptions](history.md)

## What should a reviewer try first?

| Question | Where to start |
|---|---|
| Does the initial spectral count cover the entire phase interval? | [Contour proof](../certificate.md) · [1,659 endpoint rows](../endpoints.csv) · [217,809 original cells, CSV.gz](data/cells.csv.gz) · [Exact minima](data/cells.json) |
| Does the two-pole reduction really give the measured charge? | [Section 6](../paper.md#6-from-two-poles-to-one-measured-pulse) · [Section 7](../paper.md#7-from-the-tail-integral-to-a-common-start) · [Saalmann’s theorem](https://arxiv.org/pdf/1807.00623#page=3) |
| What does the revised coefficient assume? | [Snapshot and full-history comparison](history.md) · [Rational inequalities](contrast.py) |
| Does a fading linear signal ever cost another bit? | [Four-time calculation and error model](linear/README.md) |
| What did the extra window, nine packets and twelve frozen cases show? | [Results and controls](experiments.md) · [Held-out frequency test](experiments.md#does-a-second-frequency-resolve-1511) |
| Is there a matching upper bound on the full phase interval? | [Open questions and next test](next.md) |

## Reproduce the checks

Start in this directory of a checkout of the current main branch. Keep the parent directory with the paper and its verifier. The original release ZIP predates this supplement. An alternative is the [current source ZIP](https://github.com/s0m3body-github/relative-infinity-project/archive/refs/heads/main.zip). No account or network is needed for the standard-library programs after download.

~~~sh
python3 ../verify.py
python3 ../endpoints.py --check ../endpoints.csv
python3 ../precision.py
python3 cells.py --check data/cells.csv.gz
python3 contrast.py
python3 linear/verify_bits.py
python3 linear/budget.py
python3 check.py
~~~

Use Python 3.10 or later. To inspect the uncompressed original table, run `python3 cells.py --write cells.csv`. The table includes the closing chord. The most constrained entry is j13, edge 68, from (0.245, 0.073) to (0.244, 0.073), with cosine between −0.832 and −0.831. Subtracting the reserved 0.001 from the minimum projection on minus the real axis leaves **0.001609623598517337794125600**. The shorter endpoint proof recovers all four original minima exactly.

The optional numerical replay uses NumPy and SciPy.

~~~sh
python3 replay.py
~~~

It computes the sampled spectral branch from the initial profile and refits the temporal predictions from the archived field samples. The other scripts check arithmetic, recorded observations and detector decisions. They do not prove the scattering theorem or rerun the long nonlinear field simulations.

## How to contribute

Start one [public issue](https://github.com/s0m3body-github/relative-infinity-project/issues/new?template=hidden-phase.md) per claim, or reply to a related issue. Identify the commit, section and equation, or the data row and the first comparison that differs. For a numerical check include precision, units, software versions and a small reproducible example. A mathematical objection needs no code. For corrections, a pull request can link the issue. Please share only material you are free to publish.

The original tag preserves the paper and its certificate as released. The current manuscript credits the reviewer’s suggestions and separates the subsequent derivation. The [contribution statement](../README.md#scope-and-credit) covers the project, the collaborating reviewer and AI assistance. This is open mathematical review. No external certification or laboratory result is implied.
