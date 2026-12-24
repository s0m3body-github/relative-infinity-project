# Node handoff for the three laboratory experiments

23 December 2026 · [Findings](README.md) · [Calculations](method.md) · [Earlier field studies](../runs.md) · [Shared scheduler](../../../../../../ansible/README.md#queue-a-whole-study)

Collected the previous 312-job combined result before starting. Its trace cancellation and stability tests fix the spatial rule. The current studies use the private scheduler on Brain, D1 and D2. Each comparison checks parent identities, input hashes, completeness and absence of duplicate settings. Each archived JSON file contains the returned summary data. The original signed observations stay in their project locations. No publication or simulator registration was performed.

| Work | Jobs | Private revision | Study ID | Reduction ID |
|---|---:|---|---|---|
| [world-laboratory](laboratory_results.json) | 214 | `301ee179aec393d7a6d1bc95cea6c5313d8ac56d` | `278c7e9fb69444ddb58610c6cf20a409` | `da1a3334d0304ed58b6eb0f1622135d5` |
| [j0651-debug-regression](regression.json) | 6 | `301ee179aec393d7a6d1bc95cea6c5313d8ac56d` | `83058c64175b4fa58ac3eee92d1d95a4` | `52e86c3bbd2e4c2192874b179ca37d8d` |
| [world-isolated](isolated_results.json) | 94 | `5338c304689a2964f50779ef6451396005cfd7bb` | `26c1120c35aa4c5db806f0853eaad89b` | `3f2371788a9543dc8ffff8835a2446b4` |
| [world-closer](phase_results.json) | 101 | `e818d94a0519ea64d9d647d009a0119b59890e0c` | `be311d69a9ee47b49125736e1180f5fc` | `60ef87cb226646288cf5e0bf52a7b6cd` |
| [world-probe](velocity_results.json) | 110 | `7e13c6e7bce55a55f2b9faa8e6bc2299b9134410` | `59066514b70e416bb875c56ce9ddc9c5` | `f1effdd64ade40ae835a6ad4516205d1` |

## Collect the existing runs

From the repository root, fetch the completed comparison after checking the study. The verified packet appears at build/brain-compute/results/JOB.json. Read its .files["summary.json"].data entry.

~~~sh
python3 -S -m rip_queue.client studies 278c7e9fb69444ddb58610c6cf20a409 --json
python3 -S -m rip_queue.client fetch da1a3334d0304ed58b6eb0f1622135d5
python3 -S -m rip_queue.client studies 83058c64175b4fa58ac3eee92d1d95a4 --json
python3 -S -m rip_queue.client fetch 52e86c3bbd2e4c2192874b179ca37d8d
python3 -S -m rip_queue.client studies 26c1120c35aa4c5db806f0853eaad89b --json
python3 -S -m rip_queue.client fetch 3f2371788a9543dc8ffff8835a2446b4
python3 -S -m rip_queue.client studies be311d69a9ee47b49125736e1180f5fc --json
python3 -S -m rip_queue.client fetch 60ef87cb226646288cf5e0bf52a7b6cd
python3 -S -m rip_queue.client studies 59066514b70e416bb875c56ce9ddc9c5 --json
python3 -S -m rip_queue.client fetch f1effdd64ade40ae835a6ad4516205d1
~~~

For a fresh reproduction after material changes, inspect existing work first and reuse unchanged evidence. The following commands reproduce the historical versions with their scheduled reductions.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client start world-laboratory --revision 301ee179aec393d7a6d1bc95cea6c5313d8ac56d
python3 -S -m rip_queue.client start j0651-debug-regression --revision 301ee179aec393d7a6d1bc95cea6c5313d8ac56d
python3 -S -m rip_queue.client start world-isolated --revision 5338c304689a2964f50779ef6451396005cfd7bb
python3 -S -m rip_queue.client start world-closer --revision e818d94a0519ea64d9d647d009a0119b59890e0c
python3 -S -m rip_queue.client start world-probe --revision 7e13c6e7bce55a55f2b9faa8e6bc2299b9134410
~~~

## Reading the evidence

- The [first protocol](protocol.md) fixes the measured apparatus, uncertainty rules and adverse cases. The original result contains 34 tests on the rotating source and finite echoes, the Hanford, Saturn, gold and lead case replays, five new tests and the independent continuum calculations. The three pitch indices increase in resolution. Full sign and mirror conventions come from the [gravity study](../../../../../../gravity/rotating_source/derivation.md).
- The [boundary protocol](boundary.md) keeps the uncorrected readings. The three new tests compare the interpolation with exact polynomials, with a larger box at unchanged resolution and with zero correction. The geometry entries identify changed inputs. They retain the earlier reference with fixed nominal normalization. The next comparison supplies the matched conventional alternatives.
- The [phase protocol](phase_protocol.md) uses the [nine ring runs](../../../../../../foundations/five_dimensional_model/clock_and_fall/ring/fig2.csv) and [independent bands](../../../../../../foundations/five_dimensional_model/clock_and_fall/ring/reference.csv). Pitch labels are in millimetres. The result includes the earlier 8 Stanford timing and 17 clock and exchange tests, all six original phase panels and both occupation contrasts. Its eleven local tests include the earlier eight after sharing the field solver. The geometry entries give both endpoint scores and all 27 independent force enclosures.
- The [velocity study](velocity.md) keeps the full-sector position allowance and the measured statistical errors. Keys identify the ascending height index, phase channel, assumed prior spreading time in milliseconds and time panels per half. Signed changes refer to the unshifted trajectory. The deliberate mean bias lies outside the analytic guard.
- The [registered regression](regression.json) replays the original test suite, measurement checks and parity in both preparations. It tests the pinned simulator, which was unchanged throughout. The later studies share no new predictor with the register. Compare the hashes to the [previous regression](../regression.json). The original failures and calibration choices remain in force.
