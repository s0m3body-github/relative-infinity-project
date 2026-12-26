# Two temporal frequencies and a prospective comparison

22 December 2026 · [Internal reply](../../../../repo/publication/drafts/hidden-phase/Reply-on-the-two-frequencies.md) · [Earlier packet study](packets.md) · [Detector rules](frozen.md) · [All forecasts](forecast.json) · [Study assignments](receiver-jobs.json)

The user wants to wait for the full results before considering publication. Keep the work internal. No change to measured GR/SR parity.

## Questions to resolve

* For the known example, compare the [temporal fits](receivers.py) against both signed frequencies, their amplitude ratio and the full complex relation. Sample at integer times over three closed 400-unit intervals, with the shared boundary sample. The frequency band for each sign is 0.7 to 1.12 in magnitude. The scalar array uses nine positions within four units. Its retrospective speed 0.107214 uses the earlier flux reading. The equal-phase Thirring receiver uses thirteen positions within 24 units at speed 0.34144. Compare both sides and the centre channel of each array. Intensities are unweighted spatial sums averaged over time. Do not equate different detector normalizations. [First results](first-receivers.json) and [the signed mass residual](first-pairing.json).
* The [temporal comparison](receivers_score.py) includes the worst-case error forced on a single density-only answer by the two original central readings, expressed in percentage points. Treat this as a bound for these discrete readings. Numerical convergence is a separate issue.
* The [protocol](frozen.md) and [forecast rules](forecast.py) were fixed at `3190a321d2895348e7e710ba77e83a401448967d`. They precede all withheld field simulations. [Initial inputs and host assignments](forecast-jobs.json). The verified receipt of the initial calculation has SHA-256 `4207b670f5a82fab6168a2c67dc5bafa7ca5e2beaed2fce8ad4922a5de993088`. The [forecast archive](forecast.json) was committed at `457d930a9fb2f7cc35b1abffbe46215d9464279d` before submitting [the field runs](blind.py). [Comparison](blind_score.py) retains all 12. Two have unresolved winding cells at separation 15 and phases 16π/16 and 19π/16. At separation 15 and phase 11π/16 two roots predict nearly zero speed. A spatial detector can merge them. Keep missed components as failures under the declared criteria.

## Corrections and superseded IDs

The original frequency pilot `c807b24f833d49a9b21db30b1f1057f3` exposed leakage in the primary amplitude calculation on a known two-tone signal. After subtracting the secondary in that step, the same three tests passed at `a761de10b4a5a338048e0491b38222c053c9692d` on Brain, run `5c6fee997b95435ab94de4027252c9ec`.

[D1 diagnostic](spectral-probe.json) `92bd363e8d75483f9d1e9c6a0e02d441` at `2481e2448800b33b772501b36929b75261bad435` recorded a near-zero rapidity midpoint and iterations at −14.38 and +27.51 outside the scanned ±0.41. The new [refinement](moving_zeros.py) uses a bounded least-squares solve inside each winding cell, an absolute zero at tiny midpoints and three-point numerical derivatives. Escaped or unresolved roots cannot pass the original residual cuts. The original domain, field and scoring tolerances remain fixed. On D1 the two [regression tests](test_bound_roots.py) in `42cb8a9e061a48e493a4eddcf9b7b909` and two [exact-wave checks](test_moving_zeros.py) in `b619fce22aae4cf0bb4ecefad3adfa19` passed separately.

After verifying matching grids in the replacement studies, retired the unfinished work in `815fd1d587e54c13b4ea9f18518e8fb6` and `136b29980dc54354b76c2bf9df4dfcb4` including their reductions and the old review `fc0f77baac70425b8d5056be2f958cd6`. Preserve the 18 and 55 completed packets. [Original manifest](original-outgoing-jobs.json) · [Replacement manifest](outgoing-jobs.json). The bounded studies repeat the root calculation consistently at both grid spacings. The revised joint comparison reuses all three earlier evolution sweeps and the corrected short benchmark.

## What to collect

| Study | ID | Revision | Score |
|---|---|---|---|
| Temporal | 9c031b4c4bce441292c5d55f275fd04f | 9640d5af588397fa6e25de9fc708d4f0336d2875 | bbb32319bff34bf4ad18db4acee04340 |
| Initial forecast, complete | 71c1ecf1def84e04af7f45ae9b611e8f | b2fed37b2cf6a82e47f281feedb8c79593283a3f | bb439984d6604f12845e4528c2f9d1bb |
| Blind detector | bc276b48fb1846c29812b76065086a40 | d948c8b32e6f4be1c8033da1f361e8cbd3ce0dfe | 119b0c8eb71b4c208d9066e271f46d9f |
| Earlier spectrum replacement | 9133484bb3c54e2c87daf2114f69f97b | b2fed37b2cf6a82e47f281feedb8c79593283a3f | bc35ef28e6bc4738ad749085665915a3 |
| Revised joint review | 4295837c3b074e49993c121480ca811a | 44e137a72a0872aea8a535a7da50f578096cfe80 | same ID |

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies bc276b48fb1846c29812b76065086a40 --json
for id in bbb32319bff34bf4ad18db4acee04340 119b0c8eb71b4c208d9066e271f46d9f bc35ef28e6bc4738ad749085665915a3 4295837c3b074e49993c121480ca811a bbdf40fcb14a42e6a2b5538aa5e1897f b5335f7e716b453ab902834e7a73a934
do
    python3 -S -m rip_queue.client status "$id"
    # Fetch completed scores with python3 -S -m rip_queue.client fetch "$id"
done
```

Update host snapshots upon collection. Check the earlier Gaussian review as described in [the previous handoff](packets.md). Never silently substitute a new spectral search for an unresolved frozen prediction.
