# Reproducing the two-reader experiment

[Main result](README.md) · [Assumptions](inventory.json) · [Replay](twinreplay.json)

On 29 December 2026 the following plans were recorded in sequence. The existing spin campaigns and earlier simulated feedback failure were already known.

1. [Two readers and fixed outputs](https://github.com/s0m3body-github/relative-infinity-project/commit/2f8531f20797d64467332a93164cf12210f57f63) before the new comparisons.
2. [Conditional entropy and changed inputs](https://github.com/s0m3body-github/relative-infinity-project/commit/7c6534f818be72148d7751608f72c647eca43bbe) before the channel and reader calculations.
3. [Repeatable instruments](https://github.com/s0m3body-github/relative-infinity-project/commit/17539bd32890a13db3505b5e4236a1270ccca8c5) before the extra-sector comparison.
4. [Untapped paths and common disturbance](https://github.com/s0m3body-github/relative-infinity-project/commit/b387ae887791f3df1d849d7c35cc57a0a31414b4) followed the early instrument analysis.
5. [Average information bound](https://github.com/s0m3body-github/relative-infinity-project/commit/cb12ff47035ec4b2f4ad85599e7f03f097c230fb) before the channel sweep.
6. [Wire intervention](https://github.com/s0m3body-github/relative-infinity-project/commit/dfc84b3be7d7cae4fdba8b1775f7c27c503bb13a) after the replacement counterexample, before the tagged calculations. The [later trial budgets](budget.md) are planning calculations.

### Evidence

| Reduction | Worker source revision | Jobs | Comparison |
|---|---|---:|---|
| [wins](twinwins.json) | 684bf93259 | 20 | Spin records and win ceilings |
| [pairs](twinpairs.json) | bf904927f4 | 83 | Classical table and endpoint census |
| [core](twincore.json) | 6141d2824b | 35 | Tapped channel bounds |
| [spin](twinspin.json) | 862091f573 | 52 | Spin ranges and realizations |
| [sectors](twinsectors.json) | 468a81264e | 43 | Extra sectors and tilt |
| [route](twinroute.json) | c012f15a86 | 67 | Finite signals, clock and bypass controls |
| [front](twinfront.json) | 0cab6d460c | 60 | Silent channel bounds |
| [mark](twinmark.json) | 3a3acbf6ca | 51 | Hidden tag interventions |
| [budget](twinbudget.json) | 6ed62f7915 | 34 | Prospective design |
| [replay](twinreplay.json) | 77526c6f94 | 72 | Fresh numerical comparison to archives |

The ten studies used 517 completed jobs, including tests and dependent reductions. Each reduction preserved its input file digests. Source revisions identify internal scheduler snapshots. The selected public files carry the same digests at issue. The last row reran all 427 calculations and 38 tests across the nine studies. No comparison or reduction flags remained. This checks reproducibility within the project. The analytic proofs, optimization checks and simulation use overlapping assumptions and code.

### Portable reproduction

From the repository root with Python, NumPy and SciPy installed, an outside reader can reproduce all nine reductions and check them against the issued evidence.

~~~sh
python3 -m foundations.agency.through.twins.reproduce
~~~

Append names from the first column other than replay to select comparisons. The [driver](reproduce.py) verifies the referenced files by SHA-256, evaluates the tests and all requested partitions afresh, checks coverage and reduction flags, and compares audits and archived detail where present. The comparison uses exact integer and text equality and absolute float tolerance $10^{-14}$. Different numerical libraries can change small residuals. Use the linked issued revision if later edits change a dependency. The sampled optimizations have separate tolerances in their tests. Only the integer enumeration and binomial comparisons are exact arithmetic where indicated.

For the project scheduler, use the registered study [agency-twinreplay](../../../../rip_queue/studies/agency-twinreplay.json) on the pinned sources. Keep the two spin campaigns separate. Preserve the earlier severed path, the imperfect calibration, common flip, whole source replacement, communication timing, both tag leaks, perfect repeat with a changed state, and unreachable design targets. No human recordings or private queue logs were added to this study.
