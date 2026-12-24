# Observer changes, weak gravity and the caesium reversal

**18 December 2026** · [Original criteria and jobs](transfer.md) · [Five verified results](data/transfer-interim.json) · [Microwave results](../../../../quantum/energy_exchange/excitation_time/transfer/scans/results.md)

[Interim review](interim.py) `d9c0109d71484e78adff800bc5d3e256` at `bfc05b306b4765883a0dfef811bceb76aaa74bcf` verified the five completed evaluations against their frozen revisions, receipts and input counts. The three observer and mesh studies still feed the original combined review `b29786b824724865a29c5a26169ab241`. They were still running when this comparison was made. No conclusion on observer invariance follows from the clocks.

## What survives a change of coordinates?

The [combined review](data/transfer-review.json) subsequently verified all eight evaluations, including the 1,152 field jobs. The source revision and receipt IDs are in the [original manifest](transfer.json). At 16, 20 and 24 bits the reversible rule using the apparatus spacing (`marked-pair`) beat the old left-first control on **both** the reserved offset and the fine meshes. The exact-area choice at fixed gain 8 did so at 20 bits only. The first-contact gain code never did. No selected reversible rule beat the direct rotation in the same units on both reserved sets. At 8 bits no selection survived training. The 12-bit marked and exact-area choices left at least one fine preparation unchanged.

| 20-bit rule | Worst group RMS, reserved offset | Worst group RMS, fine meshes | Fine rewind error |
|---|---:|---:|---:|
| Old left-first | 0.00029250 | 0.00496987 | 0 |
| Marked direct | 0.00005472 | 0.00012385 | 9.07 × 10⁻¹¹ |
| Marked reversible | 0.00005834 | 0.00012383 | 0 |
| Exact area, reversible | 0.00022172 | 0.00311547 | 0 |
| Two-bit gain code, reversible | 0.00121348 | 0.00493800 | 0 |

The marked reversible rule has zero observed rewind error, no wrap and unchanged signed and squared readings on these 20-bit checks. Its slight advantage in the worst fine group is smaller than the paired standard error in squared error there. Across fine groups it lost to the matched direct calculation in 71 of 72 groups at 20 bits and 72 of 72 at 24 bits. The benefit in accuracy over the old control comes largely from the choice of units. Exact rewind remains a distinct advantage. The role bit is charged but the apparatus scale is supplied, and the passive coordinate factors cancel analytically before rounding. This cannot establish a physical boost law.

The [rounding comparison](rounding.py) freezes that marked calibration and separately the constant gain with exact area. With the same role cost, change only how the two outside increments of the reversible update are rounded. Compare the original ordering, nearest at both increments and the complementary ordering. The inverse uses reversed order. All three direct controls must coincide. [Tests](test_rounding.py) reproduce the old direct and reversible outputs and require the new rules to rewind. Both studies share fresh seed 113623 and retain the original coarse selection, two reserved groups, transformations and signed outputs. Count pairs of outcomes on the same inputs once. A reduction in error that requires an uncharged length still depends on that length.

## Weak fields reveal where the storage is spent

None of the four training procedures delivered a choice that passed all three quantities at 16, 24, 28 or 32 bits. Where there was no valid choice we count no transfer. Values below are maximum absolute errors against each law’s own unrounded dynamics over all three quantities, the work laws and phase origins. The test target is 0.01, with additional sign, wrap and norm requirements. The quantities are resting and moving responses of the clock frequency to the field, and normalized fall. This is a numerical test of possible implementations. It cannot determine a physical bit budget or establish experimental agreement with GR.

| 32-bit rule chosen on training inputs | Training | Reserved rest phase 0.30 at strong fields | Field 2⁻¹⁸ | Field 2⁻²² |
|---|---:|---:|---:|---:|
| Mixing, paired | 0.000363 | 0.000319 | 0.02486 | 0.47954 |
| Scalar phase, paired | 0.000507 | 0.000719 | 0.06596 | 1.75622 |
| Mixing, separate response, balanced | 0.06322 | 0.07382 | 0.05496 | 0.06131 |
| Scalar phase, separate response, balanced | 0.06966 | 0.05019 | 0.06964 | 0.06964 |

The first two rules transfer to a different rest phase in stronger fields. When the signal gets weak, a small absolute error in phase can overwhelm the response inferred by differencing. In all four rows the largest error at 2⁻²² is the resting clock response. For mixing, separating the carrier and response reduces that error from 0.480 to 0.061 while the normalized fall error goes from 0.0134 to 0.0142. There is a tradeoff even within that one field. The balanced representation assumes a separately prepared zero-field carrier and gain equal to the supplied field amplitude. It gives up accuracy on the stronger fields. The comparison does not yet justify a universal physical rule.

The [precision study](depth.py) freezes paired for both single records and balanced for both split records. Compare 36, 40 and 44 bits against the original four fields, then report a second flag including 2⁻²⁶. Keep the 512-site grid, three rest phases, nine origins and three work laws. Every score also reports a secondary selection trained only at 2⁻⁶ and 2⁻¹² on rest phases 0.05 and 0.15. Preserve failures of the frozen choices regardless of that secondary result. A gain calibrated to the known field will still need a local physical source if successful. Pilot tests include reversal, readout and separation of the new field from training.

## A central return by itself is insufficient

The observed caesium central bin in 4B is 0.421319 ± 0.027597, including background. All 14,950 parameter combinations were evaluated. Differences below use prediction minus observation divided by the reported statistical error of that bin. Bin correlations and systematics preclude assigning a joint significance from these values.

| Forward calibration | Spin probability, site probability, rotation error (rad) | 1D RMS | Early width RMS (sites) | Centre discrepancy across inverse conventions |
|---|---|---:|---:|---:|
| 1D histogram | 0.14, 0.24, +0.18 | 0.02735 | 0.43564 | −7.79 to −3.96 |
| Early widths | 0.03, 0, −0.03 | 0.05677 | 0.09774 | +16.11 to +17.39 |
| 1D, site probability at most 0.03 | 0.30, 0.03, +0.18 | 0.03023 | 0.42284 | −7.40 to −0.98 |

The 0.03 cap is a sensitivity assumption based on the excitation estimate. It is not a measured site dephasing probability. Under that cap, reversing the rotation error gives −1.87 or −0.98 depending on when the record is deposited. Keeping the error’s laboratory sign gives −7.40 or −6.97. Selecting the most favourable reversal after seeing it would hide the poor width score. Both histogram choices also hit the positive boundary of the original rotation scan.

The [joint calibration](joint_tags.py) keeps the entire old grid, extends rotation to ±0.30 rad, site probability to 0.40 and spin probability to 0.50. It first finds the best forward RMS for each of the 1D histogram and the first five widths. Divide each candidate’s two RMS values by the corresponding positive minima. Minimize the larger ratio, retaining ties. This dimensionless compromise is an explicit choice without an inferred covariance. A ratio near one would mean little compromise. Report both separate optima as well. Repeat on the old grid, with the site cap on each grid and at nominal rotation on the expanded grid. Retain the other initial state, randomized walk, all spin bins, later widths and all 13 return bins under all four inverse conventions. Only forward data enter selection. The procedure is retrospective because we have already seen the reversal.

## Eight scheduled studies

[Manifest with pinned sources and pilot IDs](followup.json). The [first six completed studies](precision-and-return.md) have 2,367 jobs. The two rounding studies add 770, bringing the total to 3,137 including eight reductions. Four precision studies share the same pilot. All pilots passed before the full submissions. The runs are independent of this session. Keep computation and collection through the shared scheduler.

| Study | Jobs | Evaluation ID |
|---|---:|---|
| [capacity-depth-ledger](https://scheduler.invalid/?study=a5e8f2bd8b5a4391b7ae7567ee3de8e2#studies) | 406 | `401b7af22c3740398572cfd77cef8e6e` |
| [capacity-depth-perturb](https://scheduler.invalid/?study=376df5cebf344de1945c9c243a65559f#studies) | 406 | `941b71dbb47346de86dc309d463057e3` |
| [capacity-depth-potential](https://scheduler.invalid/?study=f1434240aa8f4362803284ca554c625e#studies) | 406 | `a5f642eae1444f379a1c9c05a80f4e81` |
| [capacity-depth-splitphase](https://scheduler.invalid/?study=eec64083997e4ce58ce7ff1e15d931ac#studies) | 406 | `ee79109c83d74ea3bfca4bda6e54a987` |
| [capacity-joint-tags](https://scheduler.invalid/?study=ffc8d447b3d240a0af353a20c30ca710#studies) | 496 | `a8b0370cf29f465ba43a0c81f8e0a92e` |
| [signed-branches](https://scheduler.invalid/?study=9a5e5af82c5445829dc8996aafaf5acd#studies) | 247 | `770327dccd60438e940eccb332fb9dec` |
| [capacity-round-mark](https://scheduler.invalid/?study=45b9c720af6949658e53041ca5124e81#studies) | 385 | `a16c1628c9db409d8be1151c8a6e5fb8` |
| [capacity-round-area](https://scheduler.invalid/?study=bc3f4c84dab846e3a09e44d9f2e635a8#studies) | 385 | `96c0fdf1c2c94a62a77860a7c807c789` |

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client status b29786b824724865a29c5a26169ab241
manifest=gravity/material_universality/exchange_clock/capacity/followup.json
jq -r '.studies[].score' "$manifest" |
while read -r receipt
do
    if python3 -S -m rip_queue.client status "$receipt" | jq -e '.run.status=="completed"' >/dev/null
    then
        python3 -S -m rip_queue.client fetch "$receipt"
    fi
done
```

Open the verified reports in `build/brain-compute/results`. Read `files["depth.json"].data.outcomes` for the two flags at each precision, `files["joint.json"].data.selection` for the caesium choices and signed residuals, `files["branches.json"].data.trends` for the microwave comparison and `files["readings.json"].data.summary` for both rounding studies.
