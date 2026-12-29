# Evidence and reproduction

[Study](README.md) · [Assumptions](inventory.json) · [Combined replay](keepcheck.json)

### Sequence on 29 December 2026 UTC

* [Controller contract](https://github.com/s0m3body-github/relative-infinity-project/commit/0d1de112e470ea062adb67b356636faf31fedf6e) before these studies. The previous separated-source tests were known.
* [Three-state challenge](https://github.com/s0m3body-github/relative-infinity-project/commit/c1de94978931854ef56a2021eccccafd6ae45b89) after submitting the bit solver, before the pointer and third-state runs.
* [Threshold predictions](https://github.com/s0m3body-github/relative-infinity-project/commit/5c1b018d9529ee59a76d6a81d61ec16e50d2cf1d) after inspecting the 99 bit cases. The ties and the gain at persistence 0.75 motivated the analysis. The exact half of the first payoff was an extension during implementation.
* [Compensation challenge](https://github.com/s0m3body-github/relative-infinity-project/commit/5e66f99b9a35ca64d23617e63606aa890b9c7bb2) before the path and audit calculations. The aligned calibration and terminal score above two are an added control.

### Reductions

| Evidence | Worker source | Completed jobs | Purpose |
|---|---|---:|---|
| [bit](keepbit.json) | 61cab53cdf | 101 | Optimal clocked bit, unlimited reference and 99 conditions |
| [First pointer](first-read.json) | 5a4953e1c0 | 30 | Readout forecast failed |
| [pointer](keeppointer.json) | d1405a6eac | 30 | Readout, full erasure, weak records and finite pointers |
| [three](keepthree.json) | 1f3e5ffa2a | 37 | Three states, timing and untimed counters |
| [edge](keepedge.json) | fe0bbf2443 | 90 | First payoff and correlated sensor failures |
| [wire](keepwire.json) | 87f7042820 | 44 | Delayed delivery, blocked and forged responses |
| [audit](keepaudit.json) | 9fec945a2b | 83 | Hidden compensation and isolated audit |
| Interrupted replay | 94d3a6846f | 168 | Partition zero rejected, reduction blocked |
| [check](keepcheck.json) | 50f11dc2a8 | 170 | All controller and paired-reader comparisons |

The worker hashes refer to the internal source snapshots. Public reproduction uses the included file hashes. The seven final studies used 555 completed jobs across Brain, D1 and D2 including the last replay. The first pointer attempt and incomplete replay are listed separately. All six final reductions and all nine [two-reader comparisons](../twins/runs.md) were rebuilt together. The final replay had 800 comparisons and 57 tests with no flags. These include both measured Delft campaigns across 18 cuts and the earlier broken-path counterexample. No human measurement was added.

The first pointer assertion equated projective reading with complete erasure. The original trace is retained. The corrected test verifies the exact surviving component and the depolarized control independently. The [device argument](devices.md) explains the discrepancy. In the first replay a scheduler grid numbered partitions from zero while the program reserved its first shard for tests and expected the remaining labels from one. The worker rejected zero and blocked reduction. The repaired driver verifies the complete ordered list against both scheduler manifests before dispatch. The incomplete output contributes no results.

### External reproduction

From the repository root at this edition with Python, NumPy and SciPy installed, run

~~~sh
python3 -m foundations.agency.through.keeper.reproduce
~~~

Append names such as **bit edge** or **wire audit** to run a subset. The [portable driver](reproduce.py) checks SHA-256 values, evaluates partitions and tests, rejects missing coverage, reduces the results and compares against the archived evidence. It includes the earlier nine studies by default. Floating comparisons use absolute tolerance $10^{-14}$ for replay, with separate physical and numerical checks inside each study. Numerical libraries can affect the final digits. The bit search, threshold gains, three-state masses and audit tables use exact arithmetic. State vectors, entropies, rotations, visibility mixtures and displayed probabilities use floating point. The multiple implementations share inputs and are internal consistency checks.

Within the project use the scheduler [combined study](../../../../rip_queue/studies/agency-keepcheck.json) at the pinned revision. The source archives at this edition contain every final partition. The combined replay stores its audit, with the original calculations accessible in their respective reductions. No novelty or independent laboratory replication is claimed.
