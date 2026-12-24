# Rotation studies and collection

23 December 2026 · [Findings](README.md) · [Scheduler](../../../../../../ansible/README.md#queue-a-whole-study)

Collected the [status studies](../../../status.md#reproduction) first. The computational work and checks run on Brain, D1 and D2 through the shared queue. Each graph includes its final reduction. The original measurements and parity entries have their own replay. All revisions below refer to the private scheduler repository.

| Study | Jobs | Pinned revision | Dashboard and study ID | Reduction |
|---|---:|---|---|---|
| [world-turn](results.json) | 510 | `2aca592f2368212e6b7bdebd73306321b4874fa7` | [`043a15e275d34ba49e2e41b6a6ce25a0`](https://scheduler.invalid/?study=043a15e275d34ba49e2e41b6a6ce25a0#studies) | `b7aaeda393c14d54be8bb0b1cc084d11` |
| [world-turn-local](local_results.json) | 338 | `74232f83706f5c9c85b98d7af46885c01ebe8342` | [`e2460bb7f508424cb68a2e5b0e702b89`](https://scheduler.invalid/?study=e2460bb7f508424cb68a2e5b0e702b89#studies) | `b795d58ab4f34bcda3d89b3f59e9b1bc` |
| [j0651-debug-regression](regression.json) | 6 | `74232f83706f5c9c85b98d7af46885c01ebe8342` | [`a01e7237674343e48b3db8a72da1e1c9`](https://scheduler.invalid/?study=a01e7237674343e48b3db8a72da1e1c9#studies) | `0d6a5bcb54384223a23ccc2e311f7f63` |
| [world-turn-pairing](pairing_results.json) | 123 | `afef18c8cccce11e4b76ea759cfda4c875a9a1cc` | [`f27c223a271c4b00a11a48f740475fbc`](https://scheduler.invalid/?study=f27c223a271c4b00a11a48f740475fbc#studies) | `33967f9a60284bfe98e6bcbecc09bab1` |
| [world-turn-boxes](boundary_results.json) | 230 | `e5c0ca50df29487f9c6ed4cb1df73ac494d9b111` | [`07c70a8a0a0b48698c36ac7638257098`](https://scheduler.invalid/?study=07c70a8a0a0b48698c36ac7638257098#studies) | `577ab3feb395448ca425137275b52d00` |

## Collect first

All five studies have been collected. The ten-component propagation and volume comparisons passed their tests, with no flags or volume remainders above threshold. Keep the 36 displaced controls distinct from the centred and axial checks. The two [additional reductions](#additional-reductions) read the archived evidence.

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies e2460bb7f508424cb68a2e5b0e702b89
python3 -S -m rip_queue.client studies 07c70a8a0a0b48698c36ac7638257098
```

To recover the two most recent study reductions use the following commands.

```sh
python3 -S -m rip_queue.client fetch b795d58ab4f34bcda3d89b3f59e9b1bc
python3 -S -m rip_queue.client fetch 577ab3feb395448ca425137275b52d00
mkdir -p build/one-rule/rotation
jq -e '.files["summary.json"].data' build/brain-compute/results/b795d58ab4f34bcda3d89b3f59e9b1bc.json > build/one-rule/rotation/local_results.json
jq -e '.files["summary.json"].data' build/brain-compute/results/577ab3feb395448ca425137275b52d00.json > build/one-rule/rotation/boundary_results.json
```

For the [local check](check.py), inspect `flags`, `maximum`, `minimum_adverse` and `displaced`. Compare the old oblique transfers separately. Each trial also retains the full path and signed material record. For the [volume comparison](boxes.py), read `flags` for arithmetic checks and `remainder` for the separate attribution threshold. Keep both native values and the one-term controls. Each row gives the signed peak for each box, then errors in displacement and mechanical rotation for the two native runs, either change in isolation, both changes and the reverse direction. A change of static calibration does not supply an observation.

## Completed reductions

```sh
python3 -S -m rip_queue.client fetch b7aaeda393c14d54be8bb0b1cc084d11
python3 -S -m rip_queue.client fetch 33967f9a60284bfe98e6bcbecc09bab1
python3 -S -m rip_queue.client fetch 0d6a5bcb54384223a23ccc2e311f7f63
```

The committed summaries contain `.files["summary.json"].data` including the contributing job IDs and hashes. The [first reduction](study.py) indexes rows by cells, inverse half-width, shape, placement, normal, clock and inertia index. Use its `columns` list. The [pairing comparison](count.py) uses domain, radial cutoff, clock resolution, step, inverse radius and inertia index. The unbounded choices `space` and `fine` use radial pitches 1/2 and 1/4 cycles per unit length. The two inertia indices 0 and 1 are 2 × 10⁷ and 2 × 10⁹. The regression has the same results and tests as the [prior replay](../laboratory/response/crossing/flight_regression.json). Each measurement or register job reports retained gaps.

## Direct readings

In [the local study](local.md) the test job was `cc79df6f82a343c69eae5fede2c62669`. The following four packets are the rows in the [direct comparison](README.md#repeating-the-measurement-with-all-ten-field-components), in the same order. Their records are in `.files["reading.json"].data.row`.

```sh
python3 -S -m rip_queue.client fetch ef7a5ddf140649ea9361a45195b758f5
python3 -S -m rip_queue.client fetch e402dfb600234572b2c56ceee581fb2d
python3 -S -m rip_queue.client fetch fb5543eeb4dc4ac5b9090901ae2d49a2
python3 -S -m rip_queue.client fetch 682b3ac5367a43368ed1a1886b0bed06
```

The [boundary tests](test_boundary.py) ran in `2442e9e6a8a14982a481366f02a09e6b`. The individual tests include the two-way static exchange at n = 64, L = 1 and 2, radius 1/16, spherical profile and four-site placement. Retain the grid results as the broader check.

## Additional reductions

The [comparison](comparison.py) on D1 at `3f3ebbbd5578c5fff3e43c2e74a20cd3f43fbc0a`, job `ba76526eb5994152b1dd99b5b295c567`, verified the study source hashes and [matched the same preparations](comparison.json). It compared 120 distinct unit boxes with the original release, 20 signed peaks with the direct field and 74 direct peak magnitudes with the original release. The respective differences were at most 1.26 × 10⁻¹⁵, 1.15 × 10⁻¹⁵ and 2.60 × 10⁻¹⁵. It retains [123] and spherical unshifted axial controls as direct-only where the first release has no counterpart. The first attempt `5ce5f04ed4d24e77a46dcceb380826cb` at `e9c39ce0efd1fc223aaf630c3c4a7fe698de1df9` requested an absent spherical unshifted row and produced no comparison. The corrected job keeps every direct control and limits the overlap to shared inputs.

The [initial rotation check](first.py) on D1 at `6e4b356d9e83a89175aa5d98208d95f237a7e273`, job `d91546c8ff9948f88f42073de95b06c8`, used the [first archived half-step readings](first_readings.json) of all direct releases without a kick. Each entry lists the source job and its receipt hash from the queue. Read the signed values, the predictions from the inertia matrix and the final values in [the results](first_results.json). The tolerance applies to the prediction error. The separate `above_tolerance` count describes the magnitude of the rotation.

```sh
python3 -S -m rip_queue.client fetch ba76526eb5994152b1dd99b5b295c567
python3 -S -m rip_queue.client fetch d91546c8ff9948f88f42073de95b06c8
```

To reproduce the input selection, collect the first sample of each unforced direct history with its receipt. Run from the project root.

```sh
mkdir -p build/one-rule/rotation
python3 -S -m rip_queue.client studies e2460bb7f508424cb68a2e5b0e702b89 --json > build/one-rule/rotation/world-turn-local.json
jq -r '.stages[0].jobs[] |select(.status=="completed" and (.parameters.part|endswith("-still")))|.id' build/one-rule/rotation/world-turn-local.json > build/one-rule/rotation/still-jobs
xargs -P 5 -n 1 python3 -S -m rip_queue.client fetch < build/one-rule/rotation/still-jobs > build/one-rule/rotation/still-receipts
jq -s --slurpfile receipts build/one-rule/rotation/still-receipts '
    ($receipts | map({key:(.path | split("/")[-1] | rtrimstr(".json")),value:.sha256}) | from_entries) as $sha
    | map({job:.run.id,sha256:$sha[.run.id],part:.run.parameters.part,first:.files["reading.json"].data.row.J[0]})' \
    $(sed 's|^|build/brain-compute/results/|;s|$|.json|' build/one-rule/rotation/still-jobs) > build/one-rule/rotation/first_readings.json
cmp build/one-rule/rotation/first_readings.json synthesis/consolidation/world/reaction/source/rotation/first_readings.json
```

## Reproduction

The following commands specify the pinned graphs for historical reproduction. Collect existing jobs in preference to repeating them.

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client start world-turn --revision 2aca592f2368212e6b7bdebd73306321b4874fa7
python3 -S -m rip_queue.client start world-turn-local --revision 74232f83706f5c9c85b98d7af46885c01ebe8342
python3 -S -m rip_queue.client start j0651-debug-regression --revision 74232f83706f5c9c85b98d7af46885c01ebe8342
python3 -S -m rip_queue.client start world-turn-pairing --revision afef18c8cccce11e4b76ea759cfda4c875a9a1cc
python3 -S -m rip_queue.client start world-turn-boxes --revision e5c0ca50df29487f9c6ed4cb1df73ac494d9b111
python3 -S -m rip_queue.client submit world-turn-comparison --revision 3f3ebbbd5578c5fff3e43c2e74a20cd3f43fbc0a --key world-turn-comparison-3f3ebbbd5578c5fff3e43c2e74a20cd3f43fbc0a
python3 -S -m rip_queue.client submit world-turn-first --revision 6e4b356d9e83a89175aa5d98208d95f237a7e273 --key world-turn-first-6e4b356d9e83a89175aa5d98208d95f237a7e273
```
