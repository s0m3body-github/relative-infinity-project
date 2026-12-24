# Isolated and periodic releases on the scheduler

23 December 2026 · [Results and interpretation](README.md) · [Queue](../../../../../../../../ansible/README.md#queue-a-whole-study)

Collected the [86-job corrected surface study](../runs.md#collect-first) before these runs. Each study uses a pinned private Brain revision, workers on Brain, D1 and D2, and a dependent comparison.

| Study | Jobs | Revision | Study ID | Comparison |
|---|---:|---|---|---|
| world-isolated-static | 58 | `c1c4fb94d874293db29c8f3b873c84d1b62d5658` | [`dec26dbff470440d967992414c53c7ed`](https://scheduler.invalid/?study=dec26dbff470440d967992414c53c7ed#studies) | `fba78e18543c4e92b0739507aee10248` |
| world-isolated-release | 89 | `0932503c573195b4ead943fb7f8a8a0de231bae2` | [`e4c7939e2ca149f8b319bebb7c9c2726`](https://scheduler.invalid/?study=e4c7939e2ca149f8b319bebb7c9c2726#studies) | `33b35f3e3bd0411f88173d8828e11030` |

## Collection

The [static reduction](static.json) and [release comparison](release.json) are archived. Both have no flags. The 32-cell sphere job `4ac4ca5b0205450fbe9bd73aee32a926` and the 256-cell sphere job `5f42d9c8c03e443b8b317992749a3b58` completed with diagnostic verdicts. The 128- and 192-cell wider spheres with the geometry clock are `6064a7fa6d604702ad5902a3970656b3` and `779bb6fd53c4482e8221a2e1552fe2be`.

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies e4c7939e2ca149f8b319bebb7c9c2726
python3 -S -m rip_queue.client fetch 33b35f3e3bd0411f88173d8828e11030
mkdir -p build/one-rule/rotation
jq -ce '.files["summary.json"].data' build/brain-compute/results/33b35f3e3bd0411f88173d8828e11030.json > build/one-rule/rotation/isolated_release.json
jq '{tests,flags,maximum,direct,sensitivity,changes}' build/one-rule/rotation/isolated_release.json
python3 -S -m rip_queue.client fetch fba78e18543c4e92b0739507aee10248
python3 -S -m rip_queue.client fetch 8190402dcb5a4b5aadd6c413872a8f4e
```

Check the flags and number of overlapping controls before interpreting any aggregate. Each key in `rows` specifies n, inverse radius, shape, placement, normal, clock and mass index. `nativeL` recalibrates the material for the box of side L. `fixedL` keeps the isolated mechanical calibration. `isolated` also removes the images from the held field and the pulse. Rows follow `launches` and `columns`. Peaks carry the sign at the largest absolute value. The comparison retains the three tilted launches for the corrected orbital and four-site component rotation. The `changes` counts compare that reading between the native unit box and isolation, for the geometry clock and lower inertia, with tolerance 10⁻¹⁰.

Fetch any trial using its ID in the scheduler study. Read `.files["reading.json"].data.row`. Each trial contains four normals, both masses, all seven [launches](../release.py) in their original order and all four [instruments](../response.py). See `trial_columns` in the comparison. Each change at fixed side lists the maxima over the history of the displacement, mechanical rotation and torque differences, in that order. The three rows change the mechanical calibration, remove the travelling images and finally remove the held images. The maxima need not add. In `images`, a number is a difference of raw unit pulses over all retained offsets. Some offsets have no overlap with the actual source. The word `outside` means the finite stencil cannot reach even the largest offset during this measurement.

## Independent check and reproduction

The first world-isolated-check attempt `305d5d687bc44f368d4bc17dbf9708c1` at `0793df66487772f20452c6100e45474c4d55a069` exited with signal 11 and supplied no evidence. The 32-cell folding table omitted the largest requested separation. Extend the lookup through that separation, retaining the half-box bound on stored sites, and turn on bounds checks. All four [tests](pulse_tests.json) passed in job `8190402dcb5a4b5aadd6c413872a8f4e` at `14b27c721fcb409a13ac8c806d280422db2a144c`, including a direct ten-component field with the fixed calibration. The static study includes [three more tests](test_green.py) in job `a40f0dbc7a3c46758df9139ccfee7a68`.

Use completed evidence first. The pinned requests are

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client start world-isolated-static --revision c1c4fb94d874293db29c8f3b873c84d1b62d5658
python3 -S -m rip_queue.client submit world-isolated-check --revision 14b27c721fcb409a13ac8c806d280422db2a144c --key world-isolated-check-14b27c721fcb409a13ac8c806d280422db2a144c
python3 -S -m rip_queue.client start world-isolated-release --revision 0932503c573195b4ead943fb7f8a8a0de231bae2
```
