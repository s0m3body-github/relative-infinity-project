# Stanford single-shot evidence on Brain, D1 and D2

23 December 2026 · [Findings](README.md) · [Raw measurements](protocol.md) · [Prior transfer experiments](../transfer/runs.md) · [Scheduler](../../../../../../../../../ansible/README.md#queue-a-whole-study)

Collected the previous return-association result `0db5ce9d48c24decaecfc257d3751ef3` at revision `d4102d72dfb9a1115fdaeb201162746e588e31ce` before proceeding. Its 90-recoil minimum at the central loss scale is 0.10289. The controller prepared the two vector extracts, source and submissions. All calculations, checks and reductions used the shared scheduler. All listed jobs completed and the seven returned summaries were fetched. Each archive retains its input digests.

| Study or recipe | Private revision | Study ID | Reduction | Evidence |
|---|---|---|---|---|
| world-trials | `703154286cc8a6c5aebcc7ab44df1f3b0b0a9d15` | `c6abc9a832e646269291b4f99178c8a9` | `16f2260bd34043d2a30e667454c99677` | [trials_results](trials_results.json) |
| j0651-debug-regression | `703154286cc8a6c5aebcc7ab44df1f3b0b0a9d15` | `d6b3d3b652fd414c8cd84a2f8e1e6c41` | `c1787ed94b7b4fb89dda36c405298389` | [regression](regression.json) |
| world-trial-range | `0275ce0bfd9a184a90956df50d8c233736bba1ff` | standalone | `213db68d34214138a76d6f3ff517d8fd` | [range_results](range_results.json) |
| world-trial-sampling | `19ef53876fc4d88bab86e918128a761b21168feb` | `a009f3e379bc4fb6b0c16d2c03eda5a5` | `dfb4efc11bc3469c8ec7d750c0d2b7b5` | [sampling_results](sampling_results.json) |
| world-trial-refit | `f9f782949191cf320f85c788c5ece440d533f213` | standalone | `2e8f461e49de43539a10ba0202ccb6b9` | [refit_results](refit_results.json) |
| world-trial-windows | `0c045113ff4424953eeae2e802402c01b551f2c4` | standalone | `f2943a4cef7a40ea973e94e58c476941` | [windows_results](windows_results.json) |
| world-trial-refine | `10c59e5afd58a437f3dc81a4556445d44f1e1cfd` | `1d022734ede34c85b96f419ae7e0f376` | `746e49bf7b2042f88caf091550de406d` | [refine_results](refine_results.json) |

## Checks and adverse results

* All 93 initial jobs completed. Five extraction and likelihood tests, 14 timing and Bragg tests, 13 phase tests and 17 clock tests passed. The two likelihood resolutions changed estimated contrast by less than 0.00000002. The red 30-recoil trace discrepancy remains.
* Six registered regression jobs completed with 976 tests passing. Both preparations retain 260 cases, 8,926 readings, 33 case-level candidate gaps where the reference passes, and 55 open priority targets. The later changes are confined to the separate study, scheduler templates and documentation.
* The range calculation reused the 144 velocity blocks of study `4dd0be0b75134bb4b599a59b1e5f8f1f` at `b042d1680dd5264347a18afa0fc66bf66b3ac382`. Four tests passed and the peak replay agreed to 5.56 × 10⁻¹⁶. The earlier failed 512-slice control and higher-resolution audit remain in the [transfer handoff](../transfer/runs.md).
* All 170 sampling jobs completed. Five tests passed. Four independent batches covered 42 order, model and centre combinations. The first reduction flagged 12 combinations with missing fits. The [repair](refit.md) used the same 169 parents, reconstructed each failed sample, tested the projected initialization and restored 1,657 fits. The four checks passed. The complete sets have 512 widths each, including fits on the amplitude boundary. The reduction verifies identical scatter scores.
* The first window calculation reused all 316 parents of study `39f727402d5d4a5e9c568b636a2f2f4d` at `4928501c28f0813899054c2e4c991039df986b38`. All four tests passed but six order and detection combinations were flagged. At 60 the coarse off-peak bound differed from the fine one by up to 0.500. Preserve the aliased result. The subsequent 38 jobs fixed the fine zero-delay counts, varied velocity spacing independently of the trajectory seeds and tightened the far-delay test. Four tests passed, with no remaining resolution flag. This is a numerical check on the prescribed grids and optical assumptions.

## Collection

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies c6abc9a832e646269291b4f99178c8a9 --json
python3 -S -m rip_queue.client fetch 16f2260bd34043d2a30e667454c99677
python3 -S -m rip_queue.client studies d6b3d3b652fd414c8cd84a2f8e1e6c41 --json
python3 -S -m rip_queue.client fetch c1787ed94b7b4fb89dda36c405298389
python3 -S -m rip_queue.client fetch 213db68d34214138a76d6f3ff517d8fd
python3 -S -m rip_queue.client studies a009f3e379bc4fb6b0c16d2c03eda5a5 --json
python3 -S -m rip_queue.client fetch dfb4efc11bc3469c8ec7d750c0d2b7b5
python3 -S -m rip_queue.client fetch 2e8f461e49de43539a10ba0202ccb6b9
python3 -S -m rip_queue.client fetch f2943a4cef7a40ea973e94e58c476941
python3 -S -m rip_queue.client studies 1d022734ede34c85b96f419ae7e0f376 --json
python3 -S -m rip_queue.client fetch 746e49bf7b2042f88caf091550de406d
~~~

Read the corresponding `files["summary.json"].data` in each verified fetch beneath `build/brain-compute/results`. Use the later refit for the 12 flagged timing sets and the later refinement for the finite windows. The first reductions retain the original flags.

## Reproduction

The following pinned studies include their dependent reductions. Check existing results before restarting. Each revision already contains the archived evidence it reads.

~~~sh
python3 -S -m rip_queue.client start world-trials --revision 703154286cc8a6c5aebcc7ab44df1f3b0b0a9d15
python3 -S -m rip_queue.client start j0651-debug-regression --revision 703154286cc8a6c5aebcc7ab44df1f3b0b0a9d15
python3 -S -m rip_queue.client start world-trial-sampling --revision 19ef53876fc4d88bab86e918128a761b21168feb
python3 -S -m rip_queue.client start world-trial-refine --revision 10c59e5afd58a437f3dc81a4556445d44f1e1cfd
~~~

The three standalone reductions require the original archived parents. Their exact identities and digests are part of the checks.

~~~sh
mkdir -p build/one-rule
python3 -S -m rip_queue.client studies 4dd0be0b75134bb4b599a59b1e5f8f1f --json > build/one-rule/4dd0be0b75134bb4b599a59b1e5f8f1f.json
python3 -S -m rip_queue.client submit world-trial-range --revision "0275ce0bfd9a184a90956df50d8c233736bba1ff" $(jq -r '.stages[1].jobs[].id | "--after " + .' build/one-rule/4dd0be0b75134bb4b599a59b1e5f8f1f.json)
python3 -S -m rip_queue.client studies a009f3e379bc4fb6b0c16d2c03eda5a5 --json > build/one-rule/a009f3e379bc4fb6b0c16d2c03eda5a5.json
python3 -S -m rip_queue.client submit world-trial-refit --revision "f9f782949191cf320f85c788c5ece440d533f213" $(jq -r '.stages[0].jobs[].id | "--after " + .' build/one-rule/a009f3e379bc4fb6b0c16d2c03eda5a5.json)
python3 -S -m rip_queue.client studies 39f727402d5d4a5e9c568b636a2f2f4d --json > build/one-rule/39f727402d5d4a5e9c568b636a2f2f4d.json
python3 -S -m rip_queue.client submit world-trial-windows --revision "0c045113ff4424953eeae2e802402c01b551f2c4" $(jq -r '.stages[0].jobs[].id | "--after " + .' build/one-rule/39f727402d5d4a5e9c568b636a2f2f4d.json)
~~~
