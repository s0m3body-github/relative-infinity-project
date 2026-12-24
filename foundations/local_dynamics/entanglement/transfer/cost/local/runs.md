# Collection and reproducibility

22 December 2026 UTC · [Results and assumptions](README.md) · [Study inputs](jobs.json) · [Follow-up inputs](followup.json) · [Scheduler snapshot](node-status.csv) · [Pilots, comparison IDs and receipt hashes](receipts.json)

Use the shared scheduler from the project root. Keep calculations, reductions, pilots and tests on Brain, D1 and D2. Study totals include each dependent score. The parallel studies below contain 2,776 scheduler jobs in total. Additional pilots and the two comparisons across studies are separate. Early pilots ran the study's tests and a worker with its own reduction. The score for each full study verifies its pinned grid, parameters and data hashes. The final cross-check verifies job IDs, revisions and parent sets. Use the dashboard for the live assignment, since the snapshot records last host and leaves unassigned jobs blank.

| Study | Total | Brain / D1 / D2 at completion | Revision prefix | Score |
|---|---:|---|---|---|
| [origin-link](https://scheduler.invalid/?study=8a3bd5606cb64e9989464aa1e4ebf12c#studies) | 161 | 141 / 9 / 11 | d950bc91 | `bb5a3583a400496283fdb31ee407faea` |
| [origin-exchange](https://scheduler.invalid/?study=433cb8eb489649fe8afa6b4eba46f40a#studies) | 487 | 461 / 17 / 9 | 3f9cdebe | `6198ef60331f483eb6a1ef57bd1d6283` |
| [origin-amplitude](https://scheduler.invalid/?study=a96fe905159e4307ac88fa9c93f2f9dc#studies) | 433 | 396 / 22 / 15 | 8716f400 | `86a32f82a98d40f6b08be274a1b3253e` |
| [origin-loop](https://scheduler.invalid/?study=c331e2437f83495e8fa8bd719b103eae#studies) | 481 | 468 / 7 / 6 | f9f780c0 | `cfa983cd7b0a4c1ba100a6dbd91aabb5` |
| [origin-ceiling](https://scheduler.invalid/?study=a02055cbc26049a492193f5c14cd6bf6#studies) | 161 | 161 / 0 / 0 | 48da3aa3 | `aa8ed4d00f564d72a792defe88b8b29a` |
| [origin-angular](https://scheduler.invalid/?study=ea5948bc1ad1458580d0adb2cedf6e14#studies) | 385 | 366 / 4 / 15 | 877937de | `091ac98f8b3246f38e4827c03025b4a9` |
| [origin-sideband](https://scheduler.invalid/?study=8c79fa99ddb84f5c93c7025ac5340fc6#studies) | 217 | 197 / 8 / 12 | 570030fc | `753fe198ea1e4a78ac0069dbe020ebe8` |
| [origin-validation](https://scheduler.invalid/?study=1fe05e8e75e44fb586f31f3173d28401#studies) | 451 | 272 / 74 / 105 | 519bc7b2 | `a7d5ed0158094c9488757883c2b04fc2` |

## Completed verification

D1 completed the final validation score `a7d5ed0158094c9488757883c2b04fc2`. Brain completed [the joint verification](verified.json) `a364336d2326406e9640dcfec882bd99`. The table and scheduler snapshot include the last reported host for every job. Use the following commands to collect the original results again.

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 1fe05e8e75e44fb586f31f3173d28401 --json
python3 -S -m rip_queue.client status a364336d2326406e9640dcfec882bd99
python3 -S -m rip_queue.client fetch a7d5ed0158094c9488757883c2b04fc2
python3 -S -m rip_queue.client fetch a364336d2326406e9640dcfec882bd99
python3 -S -m rip_queue.client status f635319511424fa3897e559f7177b51d
```

Read the returned files in `build/brain-compute/results`. The initial single-setting pilot `109658e7805247c4a5accb6fff8e0a44` at `d9390100695e26da02e978ea77850580e0e5457d` generated [the primary example](panel-pilot.json). The original 901-job submission exceeded the scheduler limit and created no study. Pairing detector settings keeps all 900 cases in 450 workers and one dependent score, at `519bc7b292165ee460b18bb2204d468321a8aefc`. Paired pilot `c06e7fa5d4604108937332759a3406e4` passed. The two grids of 48 and 72 share a coarser 24 grid. They are not nested in each other.

The [six-study comparison](review.py) `8540fd7ac19943379524cd0e59cc69aa` completed on Brain at `ff972cb7071e4681cc7970d67d5e4cdbdd6a3f9f`. It reuses the unchanged 968 simulator tests and ideal and stage-survival measurement and priority controls. The base suite has 260 cases, distinct from the 261-case publication. No simulator law was changed. The [final comparison](verification.py) `a364336d2326406e9640dcfec882bd99` at `95e17c4d090e9049758bee613d104fc582f062ae` follows that report and the last two scores. D1 passed the comparison pilot `723fff1cdfcd4931bb7b77655ed963dd`. Inspect the count by source loss fraction and calibration panel, the largest changes on refinement, the signed failures and the separately reported cases that survive every calibration choice. Passing each choice permits separate fits. A single common setting requires inspecting its signed readings. Keep the 5,000-attempt and independent Z discrepancies even if all receiver panels pass.

The final status command covers the [earlier optical order study](../../../../motion_phase/connected_pump/links/circulation/probes/transverse/cloud/resolve/beam/order/README.md), which has independent dependencies. It was still queued at this handoff.

## Data and reduction notes

[Hermans et al., 4TU ResearchData v1](https://doi.org/10.4121/16645969.v1), CC0. The archive is `build/dec21-links/hermans-data.zip`. For [the signed decoupling tables and AB control](data/) and the [site-resolved photon counts and correlations](sideband/), retain original numeric columns and remove instrument-path comments, blank lines and trailing spaces. The archive notebooks are named Communication qubit coherence, Figure 2b,c and Figure 2d. The AB table whose filename includes No_TH has conflicting filtering metadata. Its use is diagnostic. The [existing link and receiver sources](../results.md) include archived timing and detector data from partly different dates.

[Detector directions](sideband/directions.json) are the two minimax fits from `5c973a5fb6cd41c7b4a9e81847a75196`. [The transferred phase histories](validation/storage.json) are exact trajectory arrays from the primary amplitude score. The [comparison](comparison.json), [storage](storage.json), [baseline](baseline.json), [bounds](limits.json), [restored measurements](restored.json), [weight controls](alternatives.json) and [panel pilot](panel-pilot.json) are selections of returned evidence. Use the full scheduler outputs for other settings. Counts in `allowed` concern the diagnostic two-share scan and cannot be interpreted as probabilities. The full sideband and validation scores stay separate so the original calibration remains recoverable.
