# Node handoff and reproduction

23 December 2026 · [Findings](README.md) · [Derivation](derivation.md) · [Previous jobs](../runs.md) · [Shared scheduler](../../../../../ansible/README.md#queue-a-whole-study)

Collected the prior reaction, propagation and retarded-pulse results first. Preserved the original publications and their calibrated selection. The new studies used Brain, D1 and D2 through the private scheduler. The controller prepared inputs and read returned evidence. The archived results below are the summary data from the scheduler packets, including input hashes. Use the specified private revisions for historical results.

| Scheduled work | Jobs | Private revision | Study ID | Reduction or standalone job |
|---|---:|---|---|---|
| [world-links](link_results.json) | 114 | `c1a49e90f54c17fd21cc0f44391f1c55140f4469` | `0d9166a325de4b0c982b7c80811992a4` | `adb7152c0405486f91664297125fff85` |
| [world-release](release_results.json) | 162 | `45737bf72ef542d63238bcb1976d8b5f359bd086` | `079c2de1182d431483f50e0c1e6476e5` | `e33e42f93e9541669edcfd3c5401a249` |
| [j0651-debug-regression](regression.json) | 6 | `45737bf72ef542d63238bcb1976d8b5f359bd086` | `aafbd2c3e9cb4c46a6dbe17e8e93e495` | `f3bbdc42790149b0ae5478240a19abaf` |
| [world-moment](instrument_results.json) | 18 | `94d3e27b126604b25dd7975fd928008e040d0304` | `1901f634930d4b988eaa268d0ebea680` | `8bc2705ad842450a83b826e3985b06cf` |
| [world-tensor](tensor_results.json) | 26 | `1a1b50a2214049da9c57a674f7fdea8e5fda2de7` | `58878b20c63c412f9d498dba3f4965bc` | `ab40483184144c90b4b4d0bce9c5c0f6` |
| [world-directions](direction_results.json) | 1 | `ea5015d0c30d8f54bd2ad73a4e31b425d4108a8d` | single submission | `0640253f61df43529f620fce3dbec885` |
| [world-combined](combined_results.json) | 312 | `5e1dc3787096a733d6e88730c677a0e0cc8f4b1b` | `23f721c75dcb4d73b6be31df8bc7f6dd` | `207b64d2fb7344c4a449545a72d9f0f2` |

## Collect

Run from the root of RelativeInfinityProject. The fetch command validates each response and stores the packet in build/brain-compute/results. The summary object is at .files["summary.json"].data in the packet.

~~~sh
python3 -S -m rip_queue.client studies 0d9166a325de4b0c982b7c80811992a4 --json
python3 -S -m rip_queue.client fetch adb7152c0405486f91664297125fff85
python3 -S -m rip_queue.client studies 079c2de1182d431483f50e0c1e6476e5 --json
python3 -S -m rip_queue.client fetch e33e42f93e9541669edcfd3c5401a249
python3 -S -m rip_queue.client studies aafbd2c3e9cb4c46a6dbe17e8e93e495 --json
python3 -S -m rip_queue.client fetch f3bbdc42790149b0ae5478240a19abaf
python3 -S -m rip_queue.client studies 1901f634930d4b988eaa268d0ebea680 --json
python3 -S -m rip_queue.client fetch 8bc2705ad842450a83b826e3985b06cf
python3 -S -m rip_queue.client studies 58878b20c63c412f9d498dba3f4965bc --json
python3 -S -m rip_queue.client fetch ab40483184144c90b4b4d0bce9c5c0f6
python3 -S -m rip_queue.client status 0640253f61df43529f620fce3dbec885
python3 -S -m rip_queue.client fetch 0640253f61df43529f620fce3dbec885
python3 -S -m rip_queue.client studies 23f721c75dcb4d73b6be31df8bc7f6dd --json
python3 -S -m rip_queue.client fetch 207b64d2fb7344c4a449545a72d9f0f2
~~~

For a fresh reproduction after a material change, inspect existing jobs first. Keep unchanged inputs from completed runs where possible. Each study starts the comparison after all of its trials finish. The single angular calculation carries its tests and both roots together.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client start world-links --revision c1a49e90f54c17fd21cc0f44391f1c55140f4469
python3 -S -m rip_queue.client start world-release --revision 45737bf72ef542d63238bcb1976d8b5f359bd086
python3 -S -m rip_queue.client start j0651-debug-regression --revision 45737bf72ef542d63238bcb1976d8b5f359bd086
python3 -S -m rip_queue.client start world-moment --revision 94d3e27b126604b25dd7975fd928008e040d0304
python3 -S -m rip_queue.client start world-tensor --revision 1a1b50a2214049da9c57a674f7fdea8e5fda2de7
python3 -S -m rip_queue.client submit world-directions --revision ea5015d0c30d8f54bd2ad73a4e31b425d4108a8d
python3 -S -m rip_queue.client start world-combined --revision 5e1dc3787096a733d6e88730c677a0e0cc8f4b1b
~~~

## How to read the records

- The [link protocol](protocol.md) includes the old centred operator, the mixed control and the first common square. The [instrument check](instrument.md) compares the first displacement moment on that square with two interpolations.
- The [release trial](release.md) uses integer inverse time steps, with 0 for a point and 16 or 32 for the reciprocal half-width. The last index selects 2 × 10⁷ or 2 × 10⁹. At N = 32 the width 1/32 reduces to one nonzero sample and shares the point calculation. Missing rates have an explicit stability exclusion. The [component test](tensor.md) independently propagates the retarded fields with the smaller inertia.
- The [directions job](directions.md) records rational polynomial coefficients and both numerical roots. Its original bound column is valid for the positive branch only. The combined revision makes the entry for a sign-changing factor null. The sign-changing case was already excluded by two independent criteria.
- The [combined run](combined.md) uses the smaller root throughout. The words half and quarter mean Δt/h of 1/2 and 1/4. The clock setting uses √(40 b/3) evaluated for the operator under test. The tests include all the studies in this directory. The force readout compares the same physical time samples and preserves the nearest actual ticks. Peak errors and changes in each direction remain available even where a new rule is worse.
- The [registered regression](regression.json) is separate. Its five parents consist of full test discovery and both measurement and parity preparations. The measurement and parity commands report existing discrepancies. The combined field study does not change those registered predictors. The [orbit selection](../selection.json) and [original adverse controls](../README.md) concern the previous leading approximation.
