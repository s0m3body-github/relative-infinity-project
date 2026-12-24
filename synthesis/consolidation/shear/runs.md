# Shared shear studies and collection

22 December 2026 UTC · [Findings](README.md) · [Derivation](derivation.md) · [Frozen jobs, inputs and full revisions](jobs.json) · [Host snapshot](nodes.csv) · [Tests](checks.json)

The controller prepared sources, retrieved published tables and submitted jobs. All calculations, tests and comparisons ran or were scheduled through the shared API on Brain, D1 and D2. The snapshot reports the actual host, status, parameter choices, CPU time and revision that the scheduler returned per job. A blank host means the job had no assignment at that snapshot.

| Study | Jobs including comparison | Study ID | Revision | Comparison ID |
|---|---:|---|---|---|
| [shear-vacuum](vacuum.json) | 181 | 973af339627b4802b576cd2547ff56d0 | f711fd86 | e79cefa849e4431ebc9ea34aba2057f4 |
| [shear-receivers](receivers.json) | 82 | d5283184c76a49388d3d40bad33e52a6 | a2b6777c | 9db6ce1578a74820942192cbf85294b8 |
| [shear-axial](axial.json) | 451 | bf582be9f02249d8b5b867335018b5c6 | f777f956 | 7bf3ab47b2c14e76b0f137553476c51e |
| [shear-binary](binary.json) | 55 | 444528897f124bfe9a29c7825956d14b | a8526776 | 803c6fabb2ab49e5b85c143a88d401ed |
| [shear-nicer](nicer/README.md) | 451 | 8749b38df8d840c2a6428d71f550b303 | d13d6a6a | 136d8bbceff649799ba879085bff9da4 |

The first four studies completed with no numerical flags. Each score lists the hashes of its raw packets. The [arrival subset](arrival.json) copies the original tensor and finite-arm comparison from a3c01d1d9a344828ad65d6b9c3f0deed, including all 401 coarse samples. The [joint review](review.py) checks this against its scheduler parent. It also checks the previous stellar audit bfe48fc6fe53454ab7a5667fe451408d, both selected materials, the common rotation, all five new scores and all five successful test groups. It retains adverse cases and reports numerical flags separately. The first J0614 unit test f1345d34dbd044d383c2d9f5904be2ad had a wrong expected sign below a contour. The corrected test checks the signed vertical residual separately from the edge distance. All 17 final tests passed before their corresponding production studies.

All 1,220 scheduled study jobs completed. [J0614 score](nicer.json) · [Final comparison](comparison.json). The original review 3023e919679e4651a207b1750fd40055 at e43fe94abc5924602b6c7e74899643a7a695a449 failed because it looked up the receiver file in the wrong module. Brain ran the corrected comparison a8361f39179646ef82cc855f5013d039 at 28845aa949add1707242fc058c6d9f6448bd7f88 with all twelve original dependencies and the saved fifth score. No physical run changed. The verified envelopes have SHA-256 822e234dc2e4e002267a4f9c65126cf1e77e52742f07ee00ce9cb8ada349845b for J0614 and b69fa132ea9afbd56be33e47728c76c68aab2c379e43acc74298d6f3f7de68fe for the comparison.

Keep both marginal readings, all disconnected contour segments, both mesh families, physical spin versus static, the cold companion miss, all 129 timing controls and the extra eclipse criterion. The 33 settings of the new linked timing analysis fix both angular coefficients. Only compare common samples. The unit-response result is conditional on the conventional terms in the binary code. No simulator law or archived parity score changed.

~~~sh
python3 -S -m rip_queue.client studies 8749b38df8d840c2a6428d71f550b303 --json
python3 -S -m rip_queue.client status a8361f39179646ef82cc855f5013d039
python3 -S -m rip_queue.client fetch 136d8bbceff649799ba879085bff9da4
python3 -S -m rip_queue.client fetch a8361f39179646ef82cc855f5013d039
~~~

Read files["summary.json"].data and files["comparison.json"].data respectively in build/brain-compute/results under those IDs. Check flags, issues, the two selected stars and missing roots. For reproduction use the study names above with the full revision from jobs.json in the shared scheduler. Pin the new IDs in the dependency manifest before a fresh review. For a transient API failure, repeat status or fetch by ID. The server continues independently of this session.
