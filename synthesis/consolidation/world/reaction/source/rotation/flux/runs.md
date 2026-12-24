# Angular momentum runs and collection

23 December 2026 · [Findings](README.md) · [Queue](../../../../../../../ansible/README.md#queue-a-whole-study)

Collected the [five previous studies](../runs.md) and their two follow-up reductions first. The following private scheduler revisions ran on Brain, D1 and D2. Each study includes its final reduction.

| Study | Jobs | Pinned revision | Dashboard and study ID | Reduction |
|---|---:|---|---|---|
| [world-flux](results.json) | 485 | `91c188f7d307f58b857fdc1ff6f089a470b04aa8` | [`b6a83b75008c4ebcbd6eca73bd195627`](https://scheduler.invalid/?study=b6a83b75008c4ebcbd6eca73bd195627#studies) | `8676a9c6f613478dab4462f0cabad916` |
| [world-flux-resolution](resolution.json) | 225 | `61eaf534f8451f2fc9c688ae8ed711dc1760594c` | [`78b56fd4dec24bcdae23f4921a0f75a2`](https://scheduler.invalid/?study=78b56fd4dec24bcdae23f4921a0f75a2#studies) | `bd81abc2078947a09b95acd1e3056a79` |
| [world-flux-adjusted](adjusted_results.json) | 86 | `3463d1da406bae6bf7cdd039857bfd3585f74a3f` | [`86c15e4a181c4d8bbdfaca08c0323470`](https://scheduler.invalid/?study=86c15e4a181c4d8bbdfaca08c0323470#studies) | `2b1c09e4946040779d47f776c1b108e7` |

## Collect first

All three studies and the overlap audit are archived. The [longer operator](adjusted.md) passed five tests in job `873d9a987e2649869d3dc46bb1b0fe5e`. The full reduction has no flags. Continue with the [independent calibration across boxes](isolated/runs.md).

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 86c15e4a181c4d8bbdfaca08c0323470
python3 -S -m rip_queue.client fetch 2b1c09e4946040779d47f776c1b108e7
mkdir -p build/one-rule/rotation
jq -e '.files["summary.json"].data' build/brain-compute/results/2b1c09e4946040779d47f776c1b108e7.json > build/one-rule/rotation/adjusted_results.json
```

Read `tests`, `flags`, `maximum`, `changes` and the signed `end` records. The peak and end comparisons use the [frozen spectral subset](matched.json) containing the original and corrected four-site readings, with the contributing job IDs. This subset was prepared after the spectral trials. Preserve cases where the change makes the discrepancy larger. Use the same input motion when comparing the two readings.

## Standalone checks

| Recipe | Revision | Job | Outcome |
|---|---|---|---|
| world-flux-operator | `f23e94f8db88e7a0c7e76cd6a13182c36355b9be` | `079bb11d6227400d807718de0916b298` | No C++ compiler on D1. No scientific result. |
| world-flux-operator | `5a9a1afe86d83717cc323c2229c9c60557fd73ff` | `e5b10e910093436abe34dae953d55e09` | Failed skew test across the periodic seam using the first endpoint. |
| world-flux-operator | `63dde87497b709e560c958a9ad4b03374721ec71` | `654647b7408f4b9dacdc77e64d059347` | Four checks passed with the endpoint average, including the coupled release. |
| world-flux-convolution | `3fb6a1482244386860b38f11d358299772dc001e` | `2163ed4d8d55459da997694123201301` | Three checks passed including eight entire torque traces. |
| world-flux-audit | `7c9ada81ac164ca0f52d3f6bb3b89e116d2ea602` | `ffcda1bbdc564904b0ce753162cf3636` | Verified 28 matched inputs and compared all 448 shared histories. |

The [arbitrary-field tests](test_flux.py) use the supplied numerical environment with Numba on the workers. The two failed attempts document a build failure and a genuine seam counterexample. The successful [operator](operator.json) and [convolution](response_tests.json) receipts are archived. The [eight comparison traces](anchors.json) are columns 4 through 7, zero-based, of the indicated direct jobs. The [audit](audit.json) keeps every unpaired direct setting and the largest change of each sign.

## Reading the evidence

```sh
python3 -S -m rip_queue.client fetch 8676a9c6f613478dab4462f0cabad916
python3 -S -m rip_queue.client fetch bd81abc2078947a09b95acd1e3056a79
python3 -S -m rip_queue.client fetch 654647b7408f4b9dacdc77e64d059347
python3 -S -m rip_queue.client fetch 2163ed4d8d55459da997694123201301
python3 -S -m rip_queue.client fetch ffcda1bbdc564904b0ce753162cf3636
```

Use `.files["summary.json"].data` for reductions and `.files["reading.json"].data.row` for trials. The compressed [resolution archive](resolution.json) has the same JSON content as the fetched summary. The direct recipe keys give cells, inverse half-width, envelope, stress placement, axis, step, mass index, preparation and component interpolation. A trace contains `columns` followed by `cut_columns` once per radius, in increasing order. The recorded field storage is at the forward half step and outward amounts are cumulative through that tick. The original duration convention includes the final tick covering the four-period interval.

For the spectral study, `rows` keys end with step and mass index. Each instrument has seven entries in the order of `launches`. Use the saved `columns` names. The first entry in a launch record is signed at the largest magnitude. The scalar, momentum and stress columns are cumulative contributions at the end. `main` keeps a compact view of the geometry clock and lower inertia. In the audit, each change group identifies the subset, stress placement, component interpolation and launch. The comparison varies only the orbital measurement.

## Reproduction

These commands identify the pinned graphs and successful single jobs. Reuse completed records in preference to repeating work.

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client start world-flux --revision 91c188f7d307f58b857fdc1ff6f089a470b04aa8
python3 -S -m rip_queue.client start world-flux-resolution --revision 61eaf534f8451f2fc9c688ae8ed711dc1760594c
python3 -S -m rip_queue.client start world-flux-adjusted --revision 3463d1da406bae6bf7cdd039857bfd3585f74a3f
python3 -S -m rip_queue.client submit world-flux-operator --revision 63dde87497b709e560c958a9ad4b03374721ec71 --key world-flux-operator-63dde87497b709e560c958a9ad4b03374721ec71
python3 -S -m rip_queue.client submit world-flux-convolution --revision 3fb6a1482244386860b38f11d358299772dc001e --key world-flux-convolution-3fb6a1482244386860b38f11d358299772dc001e
python3 -S -m rip_queue.client submit world-flux-audit --revision 7c9ada81ac164ca0f52d3f6bb3b89e116d2ea602 --key world-flux-audit-7c9ada81ac164ca0f52d3f6bb3b89e116d2ea602
```
