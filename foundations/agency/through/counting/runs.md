# Evidence and reproduction

[Study](README.md) · [Dependencies](inventory.json) · [Replay](countingcheck.json)

### Before scoring

On 29 December 2026 UTC the team registered the [fixed-order ceiling and travelling block construction](https://github.com/s0m3body-github/relative-infinity-project/commit/01e1b00e880900c85895e63959527c510181b468). The [earlier paired and isolated meter comparisons](../imprint/runs.md) were already available. After the exact projections and rate calculations, a second [probabilistic error plan](https://github.com/s0m3body-github/relative-infinity-project/commit/a1e38e7e562e76f690511318d3ca65a82ff346ff) specified the blind route and the analytic continuation test. The four separated populations giving a 75% threshold were a later deduction. This is a theoretical investigation with internal numerical checks.

### Completed comparisons

| Evidence | Worker revision | Completed jobs | Coverage |
|---|---|---:|---|
| [Count windows](countingwindow.json) | 5401559e56 | 45 | 43 sizes, 17,363 exact windows, 679 direct projections |
| [Loss rates](countingrate.json) | 935079f791 | 62 | 922 combinations through 32,768 positions |
| [Ordered controls](countingwalk.json) | f015a7dfc0 | 70 | 68 designs in six modes, 26,628 short word entries |
| [Error contracts](countingrisk.json) | fcfe41859b | 62 | 140 count and error settings, 400 circuits in each of two orders, 272,000 word entries |
| [Replay](countingcheck.json) | c3f7c1977b | 270 | Four new studies and the [twenty previous studies](../imprint/runs.md) |

Five final studies used 509 completed jobs on three nodes. Their combined replay matched 1,340 comparison partitions and 91 unit tests across 24 studies. The numerical criterion on order failed in two batches. Matching the evidence requires reproducing those misses.

### Gaps and implementation checks

* At ee9d1cdae6 the one-site limit and zero-tolerance tests rejected the block loss. One projection contributes one cosine **squared**. The first implementation used the log of this squared factor twice and returned nearly two bits of loss for a one-bit example. The exact window calculation was independent of this error. The corrected rate study passed both tests with the original analytic formula.
* The 40 random control batches tested the XOR restriction and the sensitivity to reversing order. Batches 31 and 55 missed the latter 0.001 target. The order flag remains inside the risk evidence and the combined review separately identifies these two batches. They refute a diagnostic expectation about the size of the change. The polynomial identities do not require a minimum change under reversal. See the [control and analytical counterexample](risk.md#a-failed-order-check).
* A small floating residual can make a theoretically zero failure slightly negative. The displayed evidence leaves the sign intact. The bound for the strict task uses exact support, not a threshold applied to a numerical score. The rate study's largest discrepancy with the log inequalities was about $1.1\times10^{-11}$ bits. The ordered comparison's largest residual was below $2.2\times10^{-14}$. Both are distinct from the repeatability check below.

### Methods

[Exact polynomial checks](window.py) use rational arithmetic. The [loss calculations](rate.py) compare integer ratios before taking logarithms. Negative base-two log probabilities avoid underflow. The [ordered runs](walk.py) compare complete short histories, independent noise paths and projected density matrices. Long arrays use the recurrences. The [probability tests](risk.py) retain exact combinatorics for the constant reporter and blind-route mass, and use numerical evaluations of analytical inequalities. Seeded sample circuits challenge algebraic constraints. They supply no evidence that the underlying uncertainty is irreducible.

Worker revisions identify the computations. The public edition at this page contains the assessed sources, scheduler definitions, final results and file digests. The replay file retains the audit rather than duplicating the earlier data. No independent replication or claim of priority is implied.

### Run again

For external reproduction from the repository root with Python, NumPy and SciPy installed, run

~~~sh
python3 -m foundations.agency.through.counting.reproduce
~~~

Append **window rate walk risk** to select just these four studies or one of their names to reproduce a single study. The [driver](reproduce.py) checks source digests, complete part coverage, the tests, scientific flags and all archived outputs. It inherits the absolute $10^{-14}$ replay tolerance for floating numbers. Last digits can vary across numerical libraries. Absolute repeatability alone cannot establish relative precision for extremely small probabilities.

Within the project use the [scheduled replay](../../../../rip_queue/studies/agency-countingcheck.json) on the pinned sources. Read the scientific flags separately from execution and replay status.
