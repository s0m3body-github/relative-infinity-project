# Unattended Stanford studies and collection

23 December 2026 · [Findings and next check](README.md) · [Earlier balance and repeat study](../balance/README.md) · [Queue](../../../../../../../../ansible/README.md#queue-a-whole-study) · [Dashboard](https://scheduler.invalid/#studies)

Brain, D1 and D2 completed all 2,031 jobs in the seven studies below, including their reductions. All seven final packets were collected. The moving-cloud reduction reported 33 numerical flags, retained in the [audit](review_cloud.json). Two superseded attempts and the [six follow-up jobs](#follow-up-jobs) are outside this total. The preceding balance summary `b9caba5ebcc44f5e83a6e4a2314c14b6` at `6139e0795e347856ed0389f855f11557e0f9324b` matched byte for byte.

| Study | Jobs | Private revision | Study ID | Final job |
|---|---:|---|---|---|
| world-crosscheck | 2 | `9cc99e1d2ea1c09910f9db709d396fa78fcc45d8` | [`5db20c1decfb49b1a2e3337d6e415b62`](https://scheduler.invalid/?study=5db20c1decfb49b1a2e3337d6e415b62#studies) | `e16e555c25cc4893b0ebdab09ab7ab7e` |
| world-cloud | 449 | `20f015c570895b630e512a90ac06c67d3c4010a1` | [`bcd0c44ab98e4f818287dbf92d824162`](https://scheduler.invalid/?study=bcd0c44ab98e4f818287dbf92d824162#studies) | `edc79d65090a4bc790902296dc58ae6a` |
| world-steer | 372 | `7fc9c1c9da5188e6d65e9980f0cedd4348cbb20c` | [`fc13744f8773497092e0329aa37ee911`](https://scheduler.invalid/?study=fc13744f8773497092e0329aa37ee911#studies) | `1f42f43043c54e15bb542327b3d85ec6` |
| world-coupled | 403 | `9cd11409b9d2b217a237c1daa29743f685f3765f` | [`ca87dd811f0949b89c5a95708e965673`](https://scheduler.invalid/?study=ca87dd811f0949b89c5a95708e965673#studies) | `86c67254d21245ad9678ea3c886a8aa3` |
| world-shapes | 74 | `b3a95ee185d2ec58ac11818282e6567b28e072e0` | [`f02b059c2bc44ff1bc0e84ff0253e3f7`](https://scheduler.invalid/?study=f02b059c2bc44ff1bc0e84ff0253e3f7#studies) | `8c333a7e13614f66971eced3ab58c972` |
| world-fountain | 435 | `02a97633e56c40c24a2cdb93f4164524584fcfb5` | [`f8a52396155f42ee8c84c21a9dfd901d`](https://scheduler.invalid/?study=f8a52396155f42ee8c84c21a9dfd901d#studies) | `516b0e92499a4a9fb9da04ff74dc78e9` |
| world-reentry | 296 | `0c8ff7437012edf274ce7be534ce94a4c9d8e41d` | [`ef5a858d533e40569a4facdb38ed6c54`](https://scheduler.invalid/?study=ef5a858d533e40569a4facdb38ed6c54#studies) | `638908d190994952b7fe0100747afa99` |

## Collect the original evidence

Run from the root. This checks every study, downloads each finished comparison and preserves the original packet with its input hashes. Inspect any failures and comparison flags before using results. The dashboard and studies command show the original assignment for each candidate and its controls.

```sh
python3 -S -m rip_queue.client studies
mkdir -p build/one-rule/relocation
while read -r name study reduction; do
    report="build/one-rule/relocation/$name.json"
    python3 -S -m rip_queue.client studies "$study" --json > "$report" || continue
    jq '{study,revision,counts,waiting}' "$report"
    if jq -e --arg id "$reduction" '.stages[-1].jobs[] | select(.id==$id and .status=="completed")' "$report" >/dev/null; then
        python3 -S -m rip_queue.client fetch "$reduction" || continue
        jq -e '.files["summary.json"].data' "build/brain-compute/results/$reduction.json" > "build/one-rule/relocation/$name-summary.json"
    fi
done <<'STUDIES'
world-crosscheck 5db20c1decfb49b1a2e3337d6e415b62 e16e555c25cc4893b0ebdab09ab7ab7e
world-cloud bcd0c44ab98e4f818287dbf92d824162 edc79d65090a4bc790902296dc58ae6a
world-steer fc13744f8773497092e0329aa37ee911 1f42f43043c54e15bb542327b3d85ec6
world-coupled ca87dd811f0949b89c5a95708e965673 86c67254d21245ad9678ea3c886a8aa3
world-shapes f02b059c2bc44ff1bc0e84ff0253e3f7 8c333a7e13614f66971eced3ab58c972
world-fountain f8a52396155f42ee8c84c21a9dfd901d 516b0e92499a4a9fb9da04ff74dc78e9
world-reentry ef5a858d533e40569a4facdb38ed6c54 638908d190994952b7fe0100747afa99
STUDIES
```

## Follow-up jobs

The five `world-reading-review` reductions at `f085582249c9ff5c6c94b7e06208bfc057488602` checked the original input IDs, parameter records and source manifests. All parent packet digests agreed. The three [review tests](test_review.py) passed in each reduction. The last job used `world-reading-isolate` at `c77acc97d4de42b3c23b699a5efe24baa5791c1a`. It read four of the original optical packets and evaluated the four separation and time combinations. All six jobs completed with diagnostic verdicts.

Run the following at the project root to verify the stored summaries against the scheduler packets.

```sh
set -eo pipefail
folder=synthesis/consolidation/world/reaction/source/laboratory/response/crossing
while read -r name job; do
    python3 -S -m rip_queue.client fetch "$job"
    jq -e '.files["summary.json"].data' "build/brain-compute/results/$job.json" | cmp - "$folder/$name.json"
done <<'JOBS'
review_cloud 0194b4ceded2444aba18d7a9477f19f2
review_steer 115e22ab9cef40aeb6ce0fc020a821af
review_coupled 119d09398dd84c9fbe17d6287b83ea9d
review_fountain 4fedbcbb60754dfd9f74c881d2a504cd
review_reentry e63ed098a50e4cdc8e77da1099d61154
isolate_results 289bb62bfd274d73b45024b366debcb5
JOBS
```

<details>
<summary>Original Bash submissions using the study reports above</summary>

```bash
set -eo pipefail
out=build/one-rule/relocation
rev=f085582249c9ff5c6c94b7e06208bfc057488602
for kind in steer cloud coupled fountain reentry; do
  (
    mapfile -t ids < <(jq -r '.stages[0].jobs[].id' "$out/world-$kind.json")
    after=()
    for id in "${ids[@]}"; do after+=(--after "$id"); done
    python3 -S -m rip_queue.client submit world-reading-review --revision "$rev" --param study="$kind" --key "crossing-$kind-$rev" "${after[@]}" |tee "$out/review-$kind-start.json"
  ) &
done
wait

mapfile -t ids < <(jq -r '.stages[0].jobs[] |select(.parameters.part|startswith("main_axis_long_"))|.id' build/one-rule/relocation/world-coupled.json)
args=()
for job in "${ids[@]}"; do args+=(--after "$job"); done
rev=c77acc97d4de42b3c23b699a5efe24baa5791c1a
python3 -S -m rip_queue.client submit world-reading-isolate --revision "$rev" --key "crossing-isolate-$rev" "${args[@]}" |tee build/one-rule/relocation/isolate-start.json
```

</details>

## Interpretation and checks

* [Cold cloud and moving source controls](cloud.md) reproduce all four historical phase calculations within 6.2 × 10⁻¹² archive rad at zero width. The [control summary](limit_results.json) retains the original discrepancies and regression tests. Compare both independent scrambles, detector throughput and integration resolution in world-cloud.
* [Recoil timing](steer.md) resolves the wide and narrow paths. The [completed comparison](steer_results.json) gives a best on-axis worst absolute residual of 1.96142 combined errors across the 22 reference successes with no extra trigger or velocity shift. A timing choice selected from the grid is conditional. At a single displaced position, using statistical errors alone, the best worst residual is 2.21719 for that search and 2.08279 even allowing the wider shared trigger and velocity scan. Inspect actual pulse calibrations before promoting any timing. Keep the two shared +4.31 cm failures and the separate second-repeat and upper-only results.
* [Laser and gravity](coupled.md) applies each laser pulse to the same atoms that supply the gravity phase. Separate common settings from changed illumination on one source state. Check signal strength and refinement before interpreting any fitted recovery.
* [Compact radial responses](shapes.md) reuse 52 atom calculations with the mounted balances. [The completed comparison](shapes_results.json) found no candidate on the six specified shape grids satisfying every primary interval, even with the common strength free in the distant calibration range. This is a grid result.
* [Independent fountain](fountain.md) addresses the separate count, contrast and delay measurements. [Coherent returns](reentry.md) includes histories that rejoin a detected momentum after a missed kick. The camera acceptance and optical phases are conditional.
* These studies are external to the registered predictor. Keep the 980-test and two-preparation [regression](../balance/regression.json), all nine triples, the original scale and position errors, the shared failures and both reference bands. No new parity credit follows from fitted parameters.

## Superseded attempts

The first world-crosscheck study `f93d981f367540dc919ac0eeca360df0` at `e5c1e49fefe74e38ac683074ae0adfd90530a75f` misrouted the phase replay to a geometry parser. The [twelve completed controls](control_receipts.json) were fetched with their checksums and reused. The corrected graph above ran the missing phase replay and final comparison.

The first world-reentry study `6608e8f9aaf44f228dfce84ff648ad75` at `6fbf505b10f0d5b1f859fa502e87aa60539d0793` failed the independent path traversal in `b375021a9bdd432aa899dc6ea37be0a7`. The descending path omitted its stay amplitude at its first link below the top. The corrected revision includes that factor on both the full and midpoint-filtered paths. Exclude all outputs from the old revision. Cancellation was requested for its remaining jobs. The replacement includes a new independent traversal test and all dependent work.
