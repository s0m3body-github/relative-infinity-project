# Preparation, predictive states and calibration evidence

**Relative Infinity™ · 25 December 2026 · [Findings](writer.md) · [Derivation](writer-math.md) · [Inventory](writer-inventory.json) · [Transfer checks](writer-transfer.md)**

Martin Hajduch proposed the central experiments and resource distinction. OpenAI Codex contributed mathematical arguments, implementations, tests and writing. All checks here are internal. No external scientific replication or Level 5 credit is claimed. The [preceding study](lifetime-runs.md) was collected first. The original conservation flags and earlier numerical discrepancies remain in that archive.

## What was known at each step

| Public record | UTC push on 25 December | Information already available |
|---|---|---|
| [Writer, calibration, tandem and common power](writer-protocol.md) · [32c1a44](https://github.com/s0m3body-github/relative-infinity-project/commit/32c1a44f9711e0b8af28a5e08be9e1af057b950f) | [18:33:02](writer-push.json) | Earlier 18 labels, three-state proof, prior microwave comparisons and analytical proposals |
| [Window, gain partition and transfers](writer-window-protocol.md) · [570f429](https://github.com/s0m3body-github/relative-infinity-project/commit/570f429301bc56125daf3417a5a374ca6b1de3b2) | [18:41:28](writer-window-push.json) | First four studies including first ambiguity at 36 |
| [Mechanical class acquisition and shared minimum](writer-code-protocol.md) · [9274ffd](https://github.com/s0m3body-github/relative-infinity-project/commit/9274ffdf1bb595c7a33aa8f8ae799b0a253d0cc9) | [18:45:01](writer-code-push.json) | Gain partition and response strings |
| [Separate ODE comparison](writer-check-protocol.md) · [1a320f1](https://github.com/s0m3body-github/relative-infinity-project/commit/1a320f153e1f9214e0003a39d3162429d6947319) | [18:48:12](writer-check-push.json) | Published table, calibration velocities and in-sample replay. ODE comparisons had yet to run. |

## Scheduled results

All trials and reductions ran on Brain, D1 and D2. Each row gives the research pin and review packet. These identifiers differ from the curated public commits. All seven studies completed and their packets were collected. Host counts include reviews. Repeated settings, prefix comparisons and solvers are dependent checks.

| Result | Study ID | Research pin | Review packet | Brain / D1 / D2 |
|---|---|---|---|---|
| [Words and loop minima](observer-writer.json) | `b1bdf4da6ed84313a4406a83bc2dd0a2` | `30076dcbcbe4fddd2df74f90235e5fcea5cf644e` | `a5b6b07a0a204f6497763ffa4f20e975` | 16 / 33 / 25 |
| [Microwave power](observer-common-power.json) | `b4efb4b5be7941b994e6ba48893adb7e` | `a700f473d863585c5da3467a5b841f9153e2dcef` | `cbcdab2ead7540dc9f74e0e5558d8d7e` | 5 / 12 / 12 |
| [Physical registers](observer-tandem.json) | `7093b7d7d2184d899fb5989fccd949ac` | `6b704f70f0ae1570d7c060adbe409288a1dff062` | `9e748b851d7047a0823a8c3def99cce3` | 10 / 18 / 22 |
| [Integer enclosures](observer-writer-bounds.json) | `da1191bd1c2c4b1584a328229316ee0b` | `112995ffe9e790db39fe085d4790e6c3844b55be` | `c0f06228cd5340558194d7e68f184e83` | 16 / 41 / 44 |
| [Window and transfers](observer-writer-window.json) | `25ac6523604f46af9e337fcabd18c896` | `4cbaadff0de26ac4dc07d9e9d664876645c4d476` | `c196526b85f447c993d437c0d269abcd` | 12 / 20 / 26 |
| [Probe bank and tables](observer-writer-code.json) | `1dd267b74eaa4ae0bf571ca7d3d36f21` | `6c41692a164b09ed9bcad9998198f62b28875a88` | `c184667098704e64b966a3fd58a68bd2` | 8 / 22 / 26 |
| [Direct trajectories](observer-writer-check.json) | `0f3b79a13cc3400ba38e465b15d9adb9` | `d285f7f290ee909b9786501b0fe251a688f8eb45` | `177f522151cb461789d5601312208ddc` | 21 / 36 / 37 |

The [full simulator regression](writer-regression.json) passed 1,015 tests without failures, errors or skips. Job `40aaa27a10fa46ba960828a0ee3193f3` ran on D2 at the probe-bank pin. The common-power study separately replayed both 265-case supplementary registers. Each retained 134 joint passes, 84 joint gaps, 34 reference-only passes and 13 candidate-only passes. The original 261-case set stays intact.

## Numerical checks and failures

* [Writer](writer.py) compares independent quadrature plus scaled DOP853 overlap with repeated rotations, an elliptic integral and unscaled midpoint rotations at 512 and 1,024 slices with Richardson extrapolation. Across all words the largest discrepancies in storage, displacement and collector action were below $3.39,3.20,2.59$ times $10^{-13}$ respectively. The [outward replay](writer_bounds.py) resolved all 9,491 signs, using up to 8,192 cells on the words. It separately covered the gain continuum through 108. The [derivative and cuts](writer_window.py) give the second sign check. The first two window refinements left both endpoints open, then 32,768 cells resolved them.
* [Two complete registers](tandem.py) use symmetric splitting with exact contact subflows and separately coded simultaneous equations using DOP853. The first 24 comparisons retained 62 rejected earlier split levels. The extra 36-write low-gain comparison retained three more. Final maximum split energy, momentum and action defects were below $1.56\times10^{-7},3.02\times10^{-14},1.31\times10^{-12}$, respectively. Worst inter-solver difference across the compared speeds, displacements and collector actions was below $1.30\times10^{-6}$. Downstream decisions and the intended disconnected disagreement were preserved. The direct solver used relative tolerance $2\times10^{-12}$, absolute tolerance $2\times10^{-14}$ and maximum step 0.08. Split histories record budgets through live contacts. The direct comparisons monitor budgets at cuts.
* [Mechanical calibration](writer_code.py) uses 29 bodies, including 14 prepared barriers with speeds set by midpoints of gain-cut brackets. Both solvers recovered the 15 representative codes. Each split calculation used 128 then 512 steps per unit. Largest inter-solver speed difference was below $3.03\times10^{-7}$. Peak split energy defect was below $1.14\times10^{-6}$. The disconnected highest representative produced code zero. Its predictions failed at 36, 37, 54, 55, 71, 72, 73, 89, 91 and 107. A stationary bank alone does not establish a low-gain preparation.
* [Trajectory replay](writer_check.py) starts from exact-contact rotations evaluated in floating point. At eight units before export retain six bodies and evolve the full terminal Hamilton equations by DOP853 at relative tolerance $2\times10^{-13}$ and absolute tolerance $2\times10^{-15}$ with maximum step 0.08. The table sees the bank's velocity record only at initialization. The ODE receives no decisions. Both late cuts at 128 and 160 require separation. The nearest collector margin was 0.00031312 at class 8, stop 91. Maximum target speed error was below $2.90\times10^{-11}$ and displacement drift below $1.86\times10^{-6}$. Energy, momentum and action defects at cuts were below $1.31\times10^{-8},1.34\times10^{-15},6.96\times10^{-13}$. No stop disagreed. All trajectories share a model and known preparations.
* [Shared microwave offset](common_power.py) preserves the linear failure, the printed two-level transmission correlation miss, alternative calibration and thermal assumptions. The sampled offset window is a sensitivity result on known measurements.

## Reproduce

Use the study IDs to check existing packets before requesting fresh computation. For example, from the project root on the research controller run

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 0f3b79a13cc3400ba38e465b15d9adb9 --fetch
python3 -S -m rip_queue.client fetch 177f522151cb461789d5601312208ddc
~~~

For independent reproduction with Python, NumPy, SciPy and Numba, the archived inputs and reductions are in this directory. The following uses no scheduler credentials. On the research cluster put any replay through the scheduler.

~~~python
from synthesis.consolidation.world.relational.observer import (
    writer, writer_bounds, tandem, common_power, writer_window, writer_code, writer_check,
)
for study in (writer, common_power, tandem, writer_bounds, writer_window, writer_code, writer_check):
    rows = {p: study.evaluate(p) for p in study.PARTS}
    print(study.__name__, study.review(rows))
    print({k: r["flags"] for k, r in rows.items() if r["flags"]})
~~~

The later studies read the frozen earlier JSON. To audit the predictions without replaying the long integrations, inspect the tables and incompatible suffix count, or run the standalone compiler tests with Python's standard library. The [transfer tests](writer-transfer.md) describe which earlier results enter explicitly and which remain background assumptions.
