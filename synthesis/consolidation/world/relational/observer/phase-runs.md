# Exported memory evidence and reproduction

**Relative Infinity™ · 25 December 2026 · [Findings](phase.md) · [Dependency inventory](phase-inventory.json) · [Previous checks](runs.md)**

Martin Hajduch proposed the initial analytic tests. OpenAI Codex contributed to their development, the new predictions, implementations, checks and writing. The two integrations and interval methods are internal cross-checks. Independent replication and external experimental validation remain open.

## Decision order

| Forecast | Public GitHub revision | Push time, UTC |
|---|---|---|
| [Sign, action, reuse and geometry](phase-protocol.md) | [8b04351](https://github.com/s0m3body-github/relative-infinity-project/commit/8b04351eb9ddf4331d5e37fac73a26a11f3f8499) | [15:19:22](phase-push.json) |
| [Position and optimized angles](motion-protocol.md) after the first four reports | [061c285](https://github.com/s0m3body-github/relative-infinity-project/commit/061c2855abed132cfde62131106f9e46ed913d40) | [15:28:51](motion-push.json) |
| [Return and diagnostic check](return-protocol.md) after the failed blank monitor | [ce2928e](https://github.com/s0m3body-github/relative-infinity-project/commit/ce2928eca205a0b0451ff1f1c4d0a3070185f0cc) | [15:32:06](return-push.json) |

## Collection

Research revisions below are the pinned scheduler inputs. Public revisions above mark when the hypotheses were recorded. All trials, reductions and replays used the shared scheduler on Brain, D1 and D2. Counts include dependent reviews. A completed calculation can contain an adverse result.

| Evidence | Study | Research revision | Final job | Completed |
|---|---|---|---|---|
| [Export and reuse](observer-phase.json) | `c857fe00a9fd40ae82ad49b6240cc950` | `3c0a2daba5d64b348e469b305e4093458487a9ee` | `c006f5d844a843a98fff5f76b1916734` | 96 |
| [Failed indexing](initial-geometry.json) | `a8a48ca6ae2f4f8d9e6773a4cc0505e5` | `2c38d305f3fe6bc328c3451892ee25d588c41bf5` | `16986064b1b04131b32874207c8dca0f` | 1, 28 failed |
| [Action and S](observer-geometry.json) | `0839e08323d542f89eca06c257006c6f` | `164f0ac2ca293014013bea82e99d7e89ee296dc3` | `455d66d4bb1f4d54bad9510be8fd1f26` | 29 |
| [Detuning](observer-drift.json) | `d85e7a137e86430e9b1c85e13cd3e7b1` | `379f9f1e40b0e44211ea86d989ff5b87ea906a87` | `cd9f24936c6f41b2bd7e9e2a000ee386` | 47 |
| [Historical tests](phase-regression.json) | `623277036bce4f0ab374bf766bdab554` | `379f9f1e40b0e44211ea86d989ff5b87ea906a87` | `3b941efdc8714d5591864985f2740e02` | 6 |
| [Angle bounds](observer-alignment.json) | `aba1aace4799406fac206aed2eaf38d5` | `89a5d4d8415ab8531b044b0f46a33693d04a8f28` | `18799e6f2cc4465f809cedcda9bfad92` | 24 |
| [Motion and energy](observer-motion.json) | `4aaba91623414062b0323aa0ee195160` | `319aef8bcac99d5bea4e9f1d4d2cec61bbadfcde` | `11e36b5aac3a44a69f328468fc08f893` | 39 |
| [Return to body](observer-revisit.json) | `5b465dfadae34d0484f2f6be7ba76f59` | `b6b455ebb28fa2f5b9bc18ba3b3f1d13073dc0be` | `56459689ab0145d3ac3115395a1cbd9b` | 58 |
| [Evidence audit](observer-phase-audit.json) | `e1e64c177e8c4a5f8db2f717dd5c242a` | `f1b1f3882202cc8a93539080a001a2a06483e331` | `f3a09e3e6af44811997bc4c935cb194d` | 12 |

All reports are collected. The [observer-phase-audit](observer-phase-audit.json) verified the source digests, the six study grids and their reductions, the two historical preparations and all eight flagged motion cases. The focused run passed 35 tests. The full simulator run passed 1,012 tests. Each 261-case preparation retained 132 joint passes, 83 joint gaps, 33 reference-only passes and 13 candidate-only passes. The separate microwave supplement was unchanged.

## Failures and boundaries

* The first geometry job set indexed the snapshot using a reader–target pair instead of the reader index. All 27 trajectories failed in that diagnostic and the review could not run. The [failure record](initial-geometry.json) retains IDs and example tracebacks. A quiet-cut test and the indexing correction preceded the complete rerun. No force or forecast changed.
* The [detuning calculation](drift.py) adds the reference frequency offset as a constant Hamiltonian term. Free phase advance before contact is integrated exactly. Of 45 trials, 22 missed a numerical limit on the first two meshes. Adaptive refinement through 512 steps per unit resolved all. The maximum final energy residual was below 2.82 × 10⁻⁶ and the independent isolated-pair comparison of reference action and blank momentum differed by at most 4.37 × 10⁻⁵. This comparison alone cannot establish equal final positions after a return.
* The auxiliary field `radius_error` in the first detuning record used 4 as the initial squared radius. For two mode **vectors**, the squared population difference plus squared real and imaginary coherences starts at 4 cos²(θ−α) in these preparations. The archived field is invalid as a drift measure. [The corrected audit](phase_audit.py) recomputed all 45 reduced trajectories. The largest drift from their actual initial values was 3.71 × 10⁻¹³ or less. This diagnostic never entered the forces. In the three zero-wait reflected cases, the first encounter and the full history agreed before the return within 1.32 × 10⁻⁵ in separation, momentum and reference action. The retained later body and blank energies include a second encounter.
* The [mechanical read](motion.py) used the same exchange kernel with the reference phase changed at initialization. Eight settings failed the blank check through 4096 steps per unit. They remain flagged. The [continuation](revisit.py) compares the original integrator against a separate simultaneous Hamiltonian ODE for the moving body, blank and reference, with complex modes in the rotating frame. It starts before reset using the exact integrated write angle and outgoing writers already out of range. It also checks the two scattering integrals. The maximum difference from the ODE at the retained cuts was 3.90 × 10⁻⁵ or less. The final body mode and action differed from the analytic prediction by less than 9.61 × 10⁻⁷. The 16 earlier failed refinement comparisons remain visible. Both computations assume the same law.
* At ±1% gain the nominal 0–17 range and the reference direction are calibration inputs. Observation tolerances are per trial, with closed error intervals. The random-reversal accuracy calculation draws labels and independent orientations from the two simulated branches. It cannot infer an unrestricted count or a rate of experimental faults.
* The moment of inspection, energy meter, coordinate origin and scalar decoder are idealized diagnostics. Physical transfer of the sign, the outgoing motion and the later encounter occur under the local dynamics. No hypothesis about quantum saturation is scored by this classical study.

## Portable checks

From the repository root with Python 3.12, NumPy, SciPy and Numba, the following commands reproduce the archive audit, corrected invariants and focused checks. On project hardware run them in scheduled jobs. No scheduler access is needed for an external reviewer.

~~~sh
python3 -m synthesis.consolidation.world.relational.observer.phase_audit
python3 -m unittest synthesis.consolidation.world.relational.observer.test_alignment
~~~

For a full independent replay of any trial grid, substitute one of [phase](phase.py), [geometry](geometry.py), [alignment](alignment.py), [drift](drift.py), [motion](motion.py) or [revisit](revisit.py) below. Each can also be evaluated for a single part. For example, the old motion study must retain the eight adverse settings.

~~~python
import json
from pathlib import Path
from synthesis.consolidation.world.relational.observer import motion as study

name = study.__name__.split(".")[-1]
grid = json.loads(Path(f"rip_queue/studies/observer-{name}.json").read_bytes())
parts = grid["stages"][0]["grid"]["part"]
rows = {p: study.evaluate(p) for p in parts}
print({p: row["flags"] for p, row in rows.items() if row["flags"]})
print(study.review(rows))
~~~

Collect existing scheduler evidence first. The client is part of the research installation.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 5b465dfadae34d0484f2f6be7ba76f59 --json
python3 -S -m rip_queue.client fetch 56459689ab0145d3ac3115395a1cbd9b
python3 -S -m rip_queue.client studies e1e64c177e8c4a5f8db2f717dd5c242a --json
python3 -S -m rip_queue.client fetch f3a09e3e6af44811997bc4c935cb194d
~~~
