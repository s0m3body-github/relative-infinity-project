# Stationary memory evidence and reproduction

**Relative Infinity™ · 25 December 2026 · [Findings and derivation](isolation.md) · [Inventory](isolation-inventory.json) · [Previous experiment](phase-runs.md)**

Martin Hajduch supplied the initial analytical predictions. OpenAI Codex developed the calculations, code, further test, checks and text. This is a within-project test of an explicitly assumed classical Hamiltonian. Experimental comparison and independent scientific replication remain open.

## Decision order

| Frozen scope | Public GitHub revision | Push time, UTC |
|---|---|---|
| [Crossing, gaps, twelfth power, target, controls and integrated histories](isolation-protocol.md) | [9003752](https://github.com/s0m3body-github/relative-infinity-project/commit/90037524869003939d802ca890750e8e5a49ec24) | [16:42:20](isolation-push.json) |
| [All 18 labels under simultaneous errors, including launch misplacement](isolation-margin-protocol.md) | [7473773](https://github.com/s0m3body-github/relative-infinity-project/commit/747377345811765f1a8e3884fcd34deeefed449b) | [16:51:27](isolation-margin-push.json) |

The first forecast was public before the new scattering and simulation jobs. The second followed the first integrated results and preceded the wider interval calculation. The trajectory stress tests in the final audit are retrospective. GitHub push activity establishes ordering. It provides no external verification of the mathematics.

## Collection

The scheduler pinned the research revisions below. The public history has its own commit IDs. All integrations, tests, reductions and replays ran through the shared scheduler on Brain, D1 and D2. Counts include dependent reviews. All available results have been collected.

| Evidence | Study | Research revision | Final job | Completed |
|---|---|---|---|---|
| [Previous experiment replay](isolation-prior-audit.json) | `211dd96fe5104b34ad2bfd4a2ee02e42` | `8af63cd4097e287f351ce06ac458dc9a5f40a15b` | `81762ffb52ad4a978ab9b2233c6158f7` | 12 |
| [Simulator regression](isolation-regression.json) | `a18908cd930e439e92efb58e992467ca` | `19796af4ca9b145f8d9de45e74b482f36284ffb2` | `6a38b997931240a8814bb4507cd71236` | 6 |
| [Reduced solutions and position intervals](observer-isolation-bounds.json) | `4d6fbb930ba24337a0ebf735d9c4ed8e` | `2f5107b5b50ee35b0adbce90e2dc3a40ac0e1ecd` | `ef125091a3684f84bfa19baa8dd15e84` | 66 |
| [Integrated histories](observer-isolation.json) | `2474b5419f3e40b6a12937a009fdfd9f` | `10a670df786c80ce02e88ef0b47e69c252d02415` | `131fdd90b0e14f1094a77edad6860500` | 174 |
| [Decision over the continuum](observer-isolation-margin.json) | `8287b0a17c484f1f88f2e0ecb2a473d6` | `33d53560b83c5378ccfbff8efc33d5de6f312f73` | `e7d6f0c47d2947f2ac1edfd0595d0f82` | 38 |
| [Initial audit and failures](isolation-first-audit.json) | `29fa180cdafa4e54952a24068228b0e6` | `342f4af7c6c7ce84b8a7e01cac40ffdfb8559e3d` | `c86215156d574ccfb7969e1c300b4366` | 38, two failed and review blocked |
| [Corrected audit and joint limits](observer-isolation-audit.json) | `00619e31fc8a4f3386dd25f815a0a405` | `fb5abc8d31a837579e9130bfa6113daf5048c10a` | `fb46adfa52694fee949b3a711a42e3f6` | 41 |

## What the outputs check

The [reduced calculation](isolation_bounds.py) integrates flight time and solves the scaled overlap equations directly. A time-ordered rotation product and bounds on the amplitude check the very small positive signals separately. All eight nominal positions, five minimum gaps, two speeds and both sides of the phase threshold meet the forecast. At zero writes and speed 1/3, the reduced action is 0.0594421740. The independent ODE gives 0.0594421763 and the accepted split history 0.0594440139. For nine writes all three give zero.

The [complete world](isolated_world.py) uses the [existing exact pair flows](../../../../../simulator/observer_register.py) in a symmetric splitting. The [simultaneous equations](isolation_ode.py) implement the derivatives directly in a separate module with DOP853, relative tolerance $2\times10^{-12}$, absolute tolerance $2\times10^{-14}$ and maximum step 0.08. Both share the prepared initial conditions and graph. The [external comparison](isolation.py) uses eight common cuts through time 248, or 280 for the delayed probes. Neither solver receives the expected displacement, action or decision.

The 174-job study ran 25 jobs on Brain, 71 on D1 and 78 on D2. It contains 172 trajectories, one focused test job and one review. There were **524 rejected comparisons at coarser step sizes** across these trajectories. The flags remain in each trajectory's `levels`. Starting at 128 steps per unit, the first accepted resolutions were 256 for 20 histories, 512 for 26, 1024 for 46, 2048 for 69 and 4096 for 11. All passed by the registered ceiling. These are convergence diagnostics. They give no mathematical bound on every floating-point operation.

| Largest absolute deviation on accepted runs | Observed, rounded up | Limit |
|---|---:|---:|
| Peak energy residual of the split histories | $1.281\times10^{-6}$ | $2\times10^{-5}$ |
| Momentum residual | $2.85\times10^{-14}$ | $10^{-9}$ |
| Total mode action residual | $2.92\times10^{-13}$ | $10^{-8}$ |
| Displacement at declared cuts versus flight integral | $9.899\times10^{-6}$ | $10^{-5}$ |
| Refinement change in displacement, collector action or target speed | $9.925\times10^{-6}$ | $10^{-5}$ |
| Original body differences across nominal labels after export | $2.21\times10^{-14}$ | $10^{-7}$ |
| Split versus simultaneous ODE, 64 histories, all components at cuts | $3.467\times10^{-5}$ | $5\times10^{-5}$ |

The smallest monitored outward blank speed after time 100 exceeded 0.729 and the smallest separation from the original body was 4. The conservation check sums all kinetic energies, all mode actions and live contact energies. A separate [audit](isolation_audit.py) reconstructed the endpoint budgets for 236 stored traces including both implementations. The largest endpoint energy residual was below $7.09\times10^{-8}$. The largest error against the expected first-body state in these traces was below $3.85\times10^{-9}$.

The [decision calculation](isolation_margin.py) included 228 comparisons with existing numerical results. Three initial interval tests were unresolved. All separated on refinement. The audit replayed the integer enclosures, cross-checked 252 position endpoints to within $1.12\times10^{-15}$ by the arithmetic-geometric mean and passed 46 focused tests. It also chose 36 joint uncertainty endpoints at the two speeds, minimizing effective displacement for the slow zero and maximizing it elsewhere. Only the slow zero launched the target. There were 120 earlier flagged levels in this replay. The maximum final difference between implementations was below $9.32\times10^{-6}$. The trajectory selection tests the implementation. The continuum guarantee comes from the interval inequalities.

## Failed checks and retained discrepancies

* The [old eight returns](observer-phase-audit.json) remain adverse in the 35-test replay. The rerun has small floating-point differences from the old packet, with the same retained failures. The stationary arrangement has a new preparation and crossing proof.
* In the first audit the interval comparisons used in-memory tuples against arrays read from JSON. The corrected check normalizes the containers and compares every stored integer endpoint exactly.
* A strict comparison of the two historical report digests also failed for each preparation. The [previous](phase-regression.json) and [current](isolation-regression.json) reports have the same 1,012 passing simulator tests, observed values, uncertainties, scores and verdicts. For **each** set of 261 cases, 132 pass for both, 83 have gaps for both, 33 pass only for the reference and 13 pass only for the candidate. A measurement job can complete with a gap verdict.
* The [archived inputs](isolation-legacy-inputs.json) retain the individual digests and both versions of each differing result. The older runs used Brain with Python 3.12.3, the newer ones D2 with Python 3.14.4. The difference in hosts and runtimes leaves the exact numerical cause unresolved. The corrected audit requires identical case coverage, observations, discrete values and scores. It checks the hashes of the changed reports and lists every unequal floating-point field under `results.files.historical_differences`. The maximum shift of a predicted reading divided by the observation's quoted error was $7.05\times10^{-11}$ for `tungsten-source-phase`, $2.23\times10^{-12}$ or less for `three-cloud-gravity-phase` and zero for `stanford-ring-bragg-narrow`, where auxiliary calculations differed. **Byte identity remains a failed check.**

## Reproduction

External reviewers can use Python with NumPy, SciPy and Numba from the repository root. The default audit checks the archive and focused tests. Arguments select individual shifted histories.

~~~sh
python3 -m synthesis.consolidation.world.relational.observer.isolation_audit
python3 -m synthesis.consolidation.world.relational.observer.isolation_audit 3-0 3-9
~~~

For a full replay use the four submitted grids. The margin and audit stages also read the published packets so that a rerun can be compared against the original evidence.

~~~python
from synthesis.consolidation.world.relational.observer import (
    isolation_bounds, isolation, isolation_margin, isolation_audit,
)

for study in (isolation_bounds, isolation, isolation_margin, isolation_audit):
    parts = (*study.TRIALS, "tests") if study is isolation else study.PARTS
    rows = {p: study.evaluate(p) for p in parts}
    print(study.__name__, {p: r["flags"] for p, r in rows.items() if r["flags"]})
    print(study.review(rows))
~~~

On project hardware collect the existing results before scheduling any new trials. The research installation provides the client.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 2474b5419f3e40b6a12937a009fdfd9f --json
python3 -S -m rip_queue.client fetch 131fdd90b0e14f1094a77edad6860500
python3 -S -m rip_queue.client studies 00619e31fc8a4f3386dd25f815a0a405 --json
python3 -S -m rip_queue.client fetch fb46adfa52694fee949b3a711a42e3f6
~~~
