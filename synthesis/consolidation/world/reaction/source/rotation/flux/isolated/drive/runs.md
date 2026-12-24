# Actuator studies and collection

24 December 2026 · [Findings](README.md) · [Queue](../../../../../../../../../ansible/README.md#queue-a-whole-study)

Collected [the 89-job release](../runs.md#collection) first, study `e4c7939e2ca149f8b319bebb7c9c2726` at `0932503c573195b4ead943fb7f8a8a0de231bae2`, comparison `33b35f3e3bd0411f88173d8828e11030`. Each following study has a dependent comparison. All four studies use Brain, D1 and D2 through the shared scheduler.

| Study | Jobs | Pinned revision | Dashboard and study ID | Comparison |
|---|---:|---|---|---|
| world-drive-exact | 63 | `3e31539cef46003cb2c492e68d887e22d2bd2cd3` | [`cd39bb40f0ab416bb47e0522ac530e4c`](https://scheduler.invalid/?study=cd39bb40f0ab416bb47e0522ac530e4c#studies) | `924558cf494d44da9beaa78a8454fabf` |
| world-drive-smooth | 52 | `9ba7392a866994d3b6b97b2725fffc4dae7acc83` | [`a14911c53fc74a34b930de51fefd86dd`](https://scheduler.invalid/?study=a14911c53fc74a34b930de51fefd86dd#studies) | `6855bfe1dc8e44e1ade175e1a7a5b351` |
| world-drive-direct | 309 | `d4250142d276f66fec7231eb5b1db2488e2d8207` | [`2a2f8efbf9d14b7ab4328f60d31ec88a`](https://scheduler.invalid/?study=2a2f8efbf9d14b7ab4328f60d31ec88a#studies) | `4f6a158db8374467bf33d1ed039e979d` |
| world-drive-placement | 58 | `cf4ef6af02fc48a11317eda425129466a72fdacf` | [`bc3f476718c94cffa1130ad528a08ecb`](https://scheduler.invalid/?study=bc3f476718c94cffa1130ad528a08ecb#studies) | `eaa16bf7d28943c0a203ac16b6c30cff` |

## Collect first

All 58 jobs in the [six- and eight-site test](placement.md) are complete. Job `645c2f676b344d42940b5011fabfbddb` passed four tests. The [comparison](placement_results.json) reports no flags and no misses on the 16 selected signs. All 1,128 common readings agree within 6.01 × 10⁻¹⁵ and the short-lag errors are below 4.85 × 10⁻¹⁵. The two 512-cell jobs are `5e56cc22b615441382775f2d0bab81df` and `0f4c89806ff84579a0b50774abc97a99`. Keep the 16 preselected sign tests separate from the extra high-resolution runs.

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies bc3f476718c94cffa1130ad528a08ecb
python3 -S -m rip_queue.client fetch eaa16bf7d28943c0a203ac16b6c30cff
mkdir -p build/one-rule/rotation
jq -ce '.files["summary.json"].data' build/brain-compute/results/eaa16bf7d28943c0a203ac16b6c30cff.json > build/one-rule/rotation/placement_results.json
jq '{tests,flags,maximum,direct,missed,cut,flips}' build/one-rule/rotation/placement_results.json
```

Check for failed jobs and reproduction flags first. The expected number of archival comparisons is 1,128. The comparison also returns a gap when a selected sign fails. Keep every failure. Each `cut` entry contains the signed work fraction, its precomputed leading estimate, and the ratio. `flips` identifies the coarser member of each sign reversal between doubled resolutions. The archived work came from the isolated pulse on the original two preparations. The new calculation uses the actual shifted array for all four preparations.

## Returned evidence

- The [exact result](exact.json) includes the four tests from `0023bff5442e4e9788a2e2db946057c7`. Row keys are twice the radius in sites. In lag order 1, 2 the field `exact` gives constant and linear rational coefficients in α. Multiply `value` by 2π n⁵ for the dimensional return difference at that lag. The comparison records each sign for both placements and all three steps.
- The [smooth result](smooth_results.json) preserves a gap in `22d111466f594a0bbf9b479c2deb46a6`. The [111] identity used an exact equality on floating-point data and returned −1.1398200890155382 × 10⁻²⁰. All 50 numerical jobs completed with diagnostic verdicts. The 39 enlarged comparisons and the exact short lags passed. The original comparison retains its parent flag.
- Job `411b499a29f041458314c1618ecd52b0` at `2836ce78587438d25772e4cbe97a26878c8bbbe4` passed [seven tests](checks.json), including the rational [111] geometry, the original 10⁻¹⁰ threshold applied to the numerical projection, and a direct force calculation. Job `22cb6001056d49e8a5e49da084c54db3` at `7d21ace85909d56e75998a32c3fafbcc723f1689` passed two additional tests, verified that only `test_smooth.py` changed in the smooth input manifest, checked every [111] value and performed the [leading-order comparison](leading_results.json). The physics calculation was unchanged. Each row gives the signed relative work, analytic leading value and ratio. The three factor arrays use quadrature order and cutoff pairs (160,16), (160,24), (224,24). Their entries are the two-site coefficient, four-site placement coefficient, gradient contribution and dispersion contribution.
- The [direct comparison](direct_results.json) retains all 308 real-field trials. Two drives in each trial give either the two principal works or the two signs of the second tilted pulse. Read `columns` for their units and order, with work in units of MΩ² and angular impulse in units of MΩ. The fixed, reflected, component and orbital controls each share a native reference. The peak generator contribution is a magnitude. The two applied impulses and their difference are signed.

In the smooth and placement archives, a row key contains n, step, inverse radius, shape and placement. Read `columns`. The two works refer to [001]. The next four readings are angular contrasts about the indicated normals. Pulse keys 8 and 16 denote inverse duration. Clock delays are in ticks. The seventh column is the work difference and the last is that difference divided by the mean. Preserve the cubic product as an adverse control.

## Reproduction

Prefer fetching completed comparisons to repeating jobs. Read `.files["summary.json"].data` for a comparison or check and `.files["reading.json"].data.row` for a trial.

```sh
python3 -S -m rip_queue.client fetch 924558cf494d44da9beaa78a8454fabf
python3 -S -m rip_queue.client fetch 6855bfe1dc8e44e1ade175e1a7a5b351
python3 -S -m rip_queue.client fetch 411b499a29f041458314c1618ecd52b0
python3 -S -m rip_queue.client fetch 4f6a158db8374467bf33d1ed039e979d
python3 -S -m rip_queue.client fetch 22cb6001056d49e8a5e49da084c54db3
```

The pinned requests are

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client start world-drive-exact --revision 3e31539cef46003cb2c492e68d887e22d2bd2cd3
python3 -S -m rip_queue.client start world-drive-smooth --revision 9ba7392a866994d3b6b97b2725fffc4dae7acc83
python3 -S -m rip_queue.client submit world-drive-check --revision 2836ce78587438d25772e4cbe97a26878c8bbbe4 --key world-drive-check-2836ce78587438d25772e4cbe97a26878c8bbbe4
python3 -S -m rip_queue.client start world-drive-direct --revision d4250142d276f66fec7231eb5b1db2488e2d8207
python3 -S -m rip_queue.client submit world-drive-leading --revision 7d21ace85909d56e75998a32c3fafbcc723f1689 --key world-drive-leading-7d21ace85909d56e75998a32c3fafbcc723f1689
python3 -S -m rip_queue.client start world-drive-placement --revision cf4ef6af02fc48a11317eda425129466a72fdacf
```
