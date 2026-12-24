# Clock and light records on the shared scheduler

24 December 2026 · [Findings](README.md) · [Frozen choices](protocol.md) · [Endpoint control](contrast.md) · [Scheduler](../../../../../ansible/README.md#queue-a-whole-study)

Checked the completed [cell studies](../capacity/runs.md) first. Brain, D1 and D2 shared the runs. Revisions on the private scheduler repository include the necessary input files.

| Study or recipe | Revision | Study ID | Final job | Output |
|---|---|---|---|---|
| `world-expansion-standards` | `ffd3c968728960943cce5255cfa4788feec17f62` | [`10b05f809a3c49f182ab5d535512d37b`](https://scheduler.invalid/?study=10b05f809a3c49f182ab5d535512d37b#studies) | `b37f5aa64af341e8966dcc56b027bc4f` | 12 jobs, [all distances](distances.json) |
| `measurement-replay` | `ffd3c968728960943cce5255cfa4788feec17f62` | single | `df854bc07dc54978b4623da744e5b92d` | [DESI case](desi_replay.json) |
| `world-expansion-radial` | `19849b2480ae0e96abbf37cd781b85b66360b846` | single | `a3a9d03bc7424858a9d6d31de90ad140` | [endpoint control](contrast_results.json) |
| `j0651-debug-regression` | `ffd3c968728960943cce5255cfa4788feec17f62` | [`fa7d1bcbecdb4c85822e43b98910fd3e`](https://scheduler.invalid/?study=fa7d1bcbecdb4c85822e43b98910fd3e#studies) | `8313d96738a949cf88a79f8bcc98bcc2` | 6 jobs, [full replay](regression.json) |

## Collect from the project root

All results have been collected. The 980 simulator tests passed, and the ideal and stage-survival results agree with the [preceding full replay](../capacity/regression.json).

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 10b05f809a3c49f182ab5d535512d37b
python3 -S -m rip_queue.client studies fa7d1bcbecdb4c85822e43b98910fd3e
python3 -S -m rip_queue.client fetch b37f5aa64af341e8966dcc56b027bc4f
python3 -S -m rip_queue.client fetch df854bc07dc54978b4623da744e5b92d
python3 -S -m rip_queue.client fetch a3a9d03bc7424858a9d6d31de90ad140
python3 -S -m rip_queue.client fetch 8313d96738a949cf88a79f8bcc98bcc2
jq '.files["summary.json"].data | {tests, flags, table, max_difference}' build/brain-compute/results/b37f5aa64af341e8966dcc56b027bc4f.json
jq '.files["measurements.json"].data | {cases, observations, scores}' build/brain-compute/results/df854bc07dc54978b4623da744e5b92d.json
jq '.files["summary.json"].data | {ok, tests, band, necessary, unit:.rows.p100}' build/brain-compute/results/a3a9d03bc7424858a9d6d31de90ad140.json
jq '.files["summary.json"].data | {tests, results}' build/brain-compute/results/8313d96738a949cf88a79f8bcc98bcc2.json
~~~

The time comparison ran 13 tests including simulator.test_acoustic_distances. The signed endpoint test ran three more. No check flagged a failure. The largest prediction difference between 4,096 and 16,384 intervals was 5.43 × 10⁻⁷ in units of the acoustic ruler. In the JSON labels p or m denotes plus or minus, followed by the power in hundredths. The relabelled case at each power uses q = −p. The fitted column is a one-normalization diagnostic. Retain the gap on the original DESI case and the four scientific gaps on the suite and parity replays.
