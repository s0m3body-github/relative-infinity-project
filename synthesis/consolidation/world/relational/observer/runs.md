# Evidence and reproduction

**Relative Infinity™ · [Physical observer](README.md) · [Access invariant](../../../../../simulator/observation.md) · [Inventory](inventory.json)**

Martin Hajduch proposed the physical memory question, two-lobe energy split and analytic tests, the distinction between observer and observation, and the matched-state invariant. OpenAI Codex contributed to the follow-up hypotheses, derivations, implementations and assessment. The studies are calculations by one collaboration. Independent review, a measurement of the proposed apparatus and a derivation of the assumed contacts remain open.

## Public order of decisions

Each time below is the GitHub push time on 25 December 2026 UTC. The [first protocol](protocol.md) now carries the correction. The first commit preserves the original statement. External data were already known. The numerical predictions were registered before the corresponding new runs.

| Decision | Revision on GitHub | Push receipt |
|---|---|---|
| Original split, register and jitter | [93adaf7](https://github.com/s0m3body-github/relative-infinity-project/commit/93adaf70f837768dcd679dd7262d56a122bac9f0) | [14:21:08](protocol-push.json) |
| Corrected absolute split | [dd0f362](https://github.com/s0m3body-github/relative-infinity-project/commit/dd0f362ac67525cd4a84fae60ed5e7bb9e85bd10) | [14:23:32](correction-push.json) |
| Readout and reset | [83fd122](https://github.com/s0m3body-github/relative-infinity-project/commit/83fd122a5b4aec7568ef8aa0adbc6f38ba2f3f03) | [14:29:27](readout-push.json) |
| Load-dependent timing | [5ddeb3e](https://github.com/s0m3body-github/relative-infinity-project/commit/5ddeb3efcf5dc6a4eaa16b3a634674afb859e5db) | [14:30:14](shift-push.json) |
| Wave decision | [41a07df](https://github.com/s0m3body-github/relative-infinity-project/commit/41a07df0a35757a2a7852283dbd73ccc074e7ce4) | [14:35:01](wave-push.json) |
| Observer access | [2ee1cea](https://github.com/s0m3body-github/relative-infinity-project/commit/2ee1cead4a6826d5027ffed67fad0e7c64ff3d1d) | [14:40:50](access-push.json) |
| Future prediction | [846c9b3](https://github.com/s0m3body-github/relative-infinity-project/commit/846c9b3bb6e3e51973ea843064350b9a97beac95) | [14:44:24](prediction-push.json) |

## Study ledger

All physics calculations, checks and reductions used the shared scheduler on Brain, D1 and D2. Study revisions are research-tree identifiers. The public commits above identify the corresponding protocols. The final job is the reduction, including a failed dependent job where noted. Completed jobs may contain physical discrepancies. Component results, source digests and raw scores travel with each report.

| Evidence | Study | Pinned research revision | Final job | Completed jobs |
|---|---|---|---|---|
| [Initial split](initial-passive.json) | `ea5a353a611d41da8a27e16fc31d501d` | `db1cd6167df0e802d25407275ce1815b314684ef` | `2dbb18a6ec0942d39872c935acf72e31` | 19 |
| [Corrected split and jitter](observer-passive.json) | `50459d823f7e4f109ffe0d1d44811a5b` | `6a4e274e4fb481498eea20128315613027df54aa` | `e0fe76e1895640d4b4984f32db730677` | 19 |
| [Partial loaded study](initial-loaded.json) | `8b4e09f63a764d48823069403f4f80dd` | `b589acf3d970e49e51e99d5058bcdff9571f15dc` | `5fbef89e8b684e90a90cda443bc480e4` | 99, 31 stopped, review failed |
| [Loaded receiver](observer-loaded.json) | `48025b56837f4d0cb74ef1a968ffd89e` | `446eae58f9c7c208db1a0caf73a358bf4828a94b` | `af016136c2cf4d7ca7764e8d9f466669` | 131 |
| [First simulator audit](register-regression.json) | `e3087d08f39a42e9a0113fbd91817ed6` | `446eae58f9c7c208db1a0caf73a358bf4828a94b` | `b6ab9c9153754f6fa196e106d73cb19c` | 6 |
| [Two-round memory](observer-decision.json) | `09def9b7178c456cbfce96e11418cffd` | `101e07353914377fd7fbda2407bf3373ec4db115` | `243a33e47a0a40798c2c2090c26ff928` | 64 |
| [Loaded timing](observer-shift.json) | `5c680c2ab18a43a9bea63d1b6be73fb1` | `f5ff99a0cb10ba108aed5891505f8bf815ec0354` | `eea2e39617c44ba9bd3b0b219c188d20` | 47 |
| [Wave pair](observer-wave.json) | `e27cacc04b1e4ba880baa7f488b7d2e1` | `fa67eb285f681d18755ca72c20ebe92780282bdf` | `d6095c49917c44768093086df2f6c0d8` | 26 |
| [Observer access](observer-access.json) | `ae2bfdca2e304bcf9ff3ab3249ff4f5f` | `ab1ea25528f7c4eed56b7dac374105f5d8bbc180` | `a3c14c0ac0664cc992f12281a90cc210` | 28 |
| [Second simulator audit](access-regression.json) | `b881e10cb0374ac494031c6c25f3ada8` | `ab1ea25528f7c4eed56b7dac374105f5d8bbc180` | `06850fd406d4437e9bef60b31fca4c42` | 6 |
| [Future responses](observer-prediction.json) | `d1fee6ccad024728a02dde8b37011789` | `ba8d66feb3fd957c9c2dc9eac2b42a74d0f60566` | `f67c326813cd49f6a6136fcf2bc0ac0f` | 83 |
| [Strict replay](initial-replay.json) | `660fc34c1eba4487b4636fdda49bcd3e` | `97568a48dd4285b88f42f99e0240ca8500c7a0b7` | `1b60c61fdc8642708d52d20b5a6337d8` | 28, trial and review failed |
| [Third resolution](observer-verify.json) | `d67d19365d1c47e786b73cf363d2ef23` | `782810ee31985a46e43314e7511764505cb05e19` | `ec945a15a366495baa453a1f4ab5eb45` | 13 |

## What failed and what was checked

* The initial absolute split failed even though all ratios passed. The [original record](initial-passive.json) isolates the factor of two. The [corrected replay](observer-passive.json) and the [loaded study](observer-loaded.json) keep both energy scales and their own numerical checks.
* The first integrator could stall at a proper-time cut when its remaining interval was one representable step. Subdividing the time increment could leave the clock unchanged. The [partial evidence](initial-loaded.json) preserves 99 outputs. We cancelled only the 31 stalled trials. A single clock addition, explicit no-progress detection and a [last-step test](../../../../../simulator/test_physical_memory.py) preceded the complete rerun. The shifted timing hypothesis followed inspection of the loaded residual.
* The assembly results preceded the three-port hypothesis. In the [wave study](observer-wave.json) the test for the envelope peak selected the first pulse tuple in place of its start coordinate. The stored exception remains. Only [the test](test_wave.py) changed. The [next study](observer-access.json) reran it with the observer controls. The data reduction for every physical wave case was preserved.
* The access study followed inspection of the two-round register. The [81-case prediction](prediction-protocol.md) was then fixed after observing the ambiguity of 2 versus 7 for three further writes. The original demonstration and its follow-up share inputs. The 81 combinations are related comparisons. Neither campaign supplies independent empirical evidence.
* [Simulator discovery](access-regression.json) passed 1,012 tests with no skipped cases. Both 261-case histories are unchanged. Each keeps 132 joint passes, 83 joint gaps, 33 reference-only passes, 13 candidate-only passes and 52 open parity targets. The [prior regression](register-regression.json) had 1,007 tests. The four optional microwave cases remain separate.
* The [strict replay](initial-replay.json) verified 24 selected rows, 41 focused tests, the report audit and two alternative wave solutions. One additional row failed on Brain. The absolute replay tolerance was 10⁻¹⁰ with relative tolerance 10⁻⁸. The measured coarse-to-fine change in the + probe fraction was 7.69348 × 10⁻¹⁰ versus the archived 9.67828 × 10⁻¹⁰ on D1. The mismatch concerned the estimate of step error. The failed strict comparison and its dependent review remain failed.
* The [verification](observer-verify.json) reused all 28 successful packets, checked the digests, re-derived the seven summaries and kept the exact strict test. It added 11 wave cases with relative solver tolerance 10⁻¹² and maximum step 0.125. The fresh comparisons included a + rerun on D2. The largest change in physical return fraction versus the archived fine run was 4.11 × 10⁻¹⁰ or less, inside the original forecast limit 10⁻⁵. This later agreement does not erase the discrepancy on Brain.
* The [proper-time implementation](proper.py) integrated the actual complex storage amplitudes with DOP853, obtained recoil momentum from the integrated outgoing and incoming radiation and used arrival-coordinate crossings. It uses neither the spin equations nor the rapidity equation in the [main LSODA implementation](wave.py). The fractions were 0.909570182834 and 0.003040102374. The maximum absolute difference in either return fraction was below 8.1 × 10⁻¹¹. The unrounded final and quiet excitations are in the verification report. The main mass-minus-one diagnostic can round a very small value to zero.

## Reproduction from a public checkout

Use the repository root, Python 3.12, NumPy, SciPy and Numba. Run these commands within a compute job on the project infrastructure. A separate reviewer can use the same commands in an equivalent external environment. The portable commands use no private scheduler credentials. The [audit](replay.py) checks archival digests, all study grids, aggregate decisions, retained adverse results and the two regression summaries. The full historical measurement suite has separate data requirements.

~~~sh
python3 -m unittest simulator.test_observation simulator.test_physical_memory
python3 -m synthesis.consolidation.world.relational.observer.replay
python3 -m synthesis.consolidation.world.relational.observer.replay access_alias-256 prediction_2-3 prediction_7-3
python3 -m synthesis.consolidation.world.relational.observer.verify
~~~

For a specific comparison select a part from the [prediction grid](../../../../../rip_queue/studies/observer-prediction.json). The archive includes both apparatus versions, the two refinements, measured channel values, future inputs and target speeds. To recompute a complete study without the scheduler, use the same trial and review functions. For example, inside a compute job

~~~python
from synthesis.consolidation.world.relational.observer import prediction as p

rows = {part: p.evaluate(part) for part in (*p.PARTS, "tests")}
for name, row in rows.items():
    if row["flags"]:
        print(name, row["flags"])
print(p.review(rows))
~~~

## Scheduler collection

The successful evidence is collected. Query any row using its study and job IDs. Use the private scheduler client only on the research installation.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies d1fee6ccad024728a02dde8b37011789 --json
python3 -S -m rip_queue.client fetch f67c326813cd49f6a6136fcf2bc0ac0f
python3 -S -m rip_queue.client studies d67d19365d1c47e786b73cf363d2ef23 --json
python3 -S -m rip_queue.client fetch ec945a15a366495baa453a1f4ab5eb45
~~~

Keep the [original clock counter](../reflector/README.md), [failed microwave comparisons](../reflector/microwave.md) and [microwave estimator limitations](microwave.md) when testing a successor. Physical transfers and control inputs are part of the apparatus budget. No inference from global logs is allowed inside the dynamics.
