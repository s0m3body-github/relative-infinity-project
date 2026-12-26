# Verification of the simulator migration

**26 December 2026.** The named and original dispatchers gave identical normalized reports for **all 261 cases in both preparations**. The stricter comparison with the previous research checkpoint remains **GAP**. Three ideal-preparation reports have a known second numerical version. Both dispatchers returned that version. No measurement verdict changed.

[Architecture](../../ARCHITECTURE.md) · [Reproduction guide](README.md) · [Review results](review.json) · [Historical comparison](history.json)

## What was compared

The [review study](../../rip_queue/studies/architecture-review.json) ran 11 checks and one dependent reduction. The original dispatcher and the named providers were run separately. Both use the same underlying physical calculations. The [reducer](../../rip_queue/architecture_review.py) required equality by case ID and equality of the complete ordered report, including signed residuals. It also checked the published source captions, criteria, verdicts, observation counts and the [reference priority register](../../cosmology/emergent/observability/sequence_regression.json).

| Preparation | Observations | Named vs original case hashes | Each vs [prior checkpoint](../../quantum/electron_current/radiation/moving/transport/records/regression.json) | Both pass | Both gap | Reference alone passes | Candidate alone passes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Ideal | 9,284 | 261/261 | 258/261 | 132 | 83 | 33 | 13 |
| Stage survival | 9,284 | 261/261 | 261/261 | 132 | 83 | 33 | 13 |

In [review.json](review.json), `matched_case_digests` compares the two dispatchers on the same revision. The separate `same_report` field compares with the binding study's archived hash. The two preparations reuse measurements. The case totals cannot be added as independent evidence.

## The unresolved numerical difference

The [follow-up audit](../../rip_queue/architecture_history.py) took the four existing report receipts and looked for an exact match to the [earlier archived reports and case hashes](../../synthesis/consolidation/world/relational/observer/isolation-legacy-inputs.json). The ideal report from both dispatchers on D2 matched the earlier variant beginning `d529d765`. The binding study on Brain recorded `1bdfa0a6`. The stage-survival report matched `d847c001` throughout.

The [earlier field audit](../../synthesis/consolidation/world/relational/observer/observer-isolation-audit.json) records the differences between these variants. The following values come from its `reading_shift_in_errors` field.

| Case | Absolute reading shift in quoted errors |
| --- | ---: |
| `stanford-ring-bragg-narrow` | 0, auxiliary fields differ |
| `three-cloud-gravity-phase` | 2.22 × 10⁻¹² |
| `tungsten-source-phase` | 7.05 × 10⁻¹¹ |

The audit locates the discrepancy without identifying the operation that caused it. No fields were rounded away or excluded to pass the check. Resolving the gap requires tracing the first differing intermediate value across execution environments. The original and named dispatchers both remain available for that investigation.

## Scientific controls and coverage

* **1,034 simulator tests and 23 moving-ion and transport tests passed.** The impact index examined 3,533 Python files, including 1,043 test modules, 1,862 recipes and 668 studies at the review revision. These figures describe indexing coverage. The later historical audit adds one recipe.
* **Five versioned experiments** declare 18 assumptions and pin 53 distinct source files. The 261 historical cases resolve to 88 source files. Only two historical IDs have explicit mechanism links in the existing assumption inventory. The other links require scientific review.
* For the two ion lifetimes the laboratory coupling missed both readings. The comoving coupling and conventional reference passed. A second calibration reuses the second reading. The model change did not reduce the assumption count. Duration, energy and reuse costs remain open.
* The four microwave comparisons remain separate. The power discrepancy and photon-correlation failures survive. The transport checks rescore existing evidence for 120 cases and 720 perturbations. They retain the negative squared frequencies and the failed filter-only check alongside the passing combined result. The two-frame check covers 36 comparisons, with one retrospective and five withheld configurations. See the [original integrations and adverse controls](../../quantum/electron_current/radiation/moving/transport/records/README.md).

## Attempts and provenance

The following IDs identify research runs. The public checkout contains the reviewed source and the selected results. The source hashes and input receipt digests in the two JSON files connect them to those runs.

| Research revision | Study or job | Result |
| --- | --- | --- |
| `d17e01a4` | `74ee1a762d014ce3a3fd4a7d4fe5512d` | The impact check incorrectly linked a microwave study through shared software. Scientific dependencies and import coverage were separated. |
| `bf00a277` | `7d9513625fee49aabbd2fabb31ce9c34` | The regression for this distinction exposed a missing graph entry for the model file. The index now handles that case. |
| `902827db` | `3d899a840688495b95f0d42d4bc4f228` | Both named runs rejected different source strings. Thirteen published locators and their corresponding executable captions are now pinned separately. |
| `c51d650f97523d30c968697e28ea139465d5f724` | `cb68774f9ff24b66a099a24273316933` | All 12 jobs completed. Reduction `94b1bfa97ad24b42ae414c921dce0caf` retained the historical gap. |
| `036ae7ffcaea1f01b33fc9597cb4618ead5f7517` | `094c0f848fe44007a3ff4a21f11d0454` | The comparison with archived variants confirmed the three affected cases. The strict result remains open. |
