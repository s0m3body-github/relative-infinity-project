# What survived the finite signal tests?

**18 December 2026.** The nine [studies](overnight.md) and their combined review finished. Choosing units that use more of the available range of each signal helped recover small exchanges and reduce forward error on reserved meshes while preserving exact reversal. Three tests exposed remaining problems. We changed coordinates, reversed a measured walk and lowered the field while keeping the clock fixed.

[Study receipts](overnight.json) · [Frozen screen](compare.py) · [Additional checks](readback.py) · [Results and hashes](data/readback.json)

## Which changes actually helped?

The receiver and both pulses are fixed before comparison. The first four studies share mesh draws. The table shows the largest group RMS error as a percentage of the incident signal, at 16 fractional bits per real word plus four sign and range bits. Each group combines meshes with the same resolution, layout, source separation and wave parameter. Compare methods within rows. The last two experiments change the required transformations. The score for the directly rounded rotation uses its original units and allows a lossy inverse.

| Study | Chosen on coarse meshes | Reserved coarse separation, left first → chosen | Fine meshes, left first → chosen | Fine, direct |
| --- | --- | ---: | ---: | ---: |
| Low bits retained but hidden | Left first, all bits visible | 0.4385% → 0.4385% | 7.009% → 7.009% | 6.610% |
| Counter paid from amplitude bits | Left first, no counter | 0.4364% → 0.4364% | 7.017% → 7.017% | 6.616% |
| Ray-dependent units | Scaled, right first | 0.4393% → 0.0545% | 7.023% → 0.2509% | 6.614% |
| Paired rounding | Scaled, right first, paired | 0.4393% → 0.0488% | 7.023% → 0.1231% | 6.614% |
| Transposed channels | Binary gains and spacing order | 1.1385% → 0.4878% | 12.817% → 3.199% | 6.596% |
| Same apparatus in transformed coordinates | Resolution-dependent units and spacing ratios | 0.7235% → 0.0781% | 11.398% → 0.2482% | 9.392% |

In the paired study the selected 16-bit rule beat left first in all 72 fine groups. Its worst group mean absolute relative flux drift for the signed pair fell from 0.001399 to 0.0000393. Worst group mean normalized squared superposition error fell from 0.001147 to 0.00000124. The largest absolute mean bias fell from 0.00454 to 0.000000828 for squaring the average, and from 0.00492 to 0.000000824 for averaging the square. These maxima need not coincide. The gains were obtained without storing an extra residue and with zero rewind error. Geometry, coefficients and temporary arithmetic still cost resources outside the word count.

**What did the work?** Pairing the two outside increments alone, right first, gave 6.596% on fine meshes. Scaling alone on the same draws gave 0.2509%. Together they gave 0.1231%. Scaling each incoming signal reduces the size of one rounding step in physical units. If the donor stays fixed during a crossing, paired increments sum to a single rounding of the combined amount. Both changes leave room for lost increments. At eight fractional bits the selected paired variant passed the relative improvement test while still giving **141.2% error**. Retain the [inactive wave](integer.md) and examine absolute accuracy even when the comparison says improved.

The two- and four-bit counters gave 7.24% and 7.65% on the 16-bit fine grids. Supplying the four-bit phase externally gave 0.741%. That improvement depends on where the counter is paid for. None of the screened low-bit or paid-counter choices improved both reserved sets at any tested precision. A residue stored below the visible threshold can accumulate increments only if the full word records them in the first place.

## Control added after selection

I repeated the selected paired rule's worst 16-bit group using the same 160 meshes, 512 nominal intervals with twice as many on the other axis, offset 8/16 and wave parameter 1. The [independent implementation](readback.py) reproduced six archived means, including both squared readings. With **the same scaling** a directly rounded rotation gave 0.12670% RMS against 0.12307% for the paired reversible rule. Mean paired minus direct normalized squared error was $(-9.07\pm0.16)10^{-8}$ with a Monte Carlo standard error on the paired draws. Direct rounding had mean normalized squared rewind error $1.22\,10^{-9}$. The paired version recovered every word. Mean signed flux drift remained slightly larger with pairing, $+9.90\,10^{-6}$ against $+9.82\,10^{-6}$. The large improvement over the original control came mainly from encoding. This additional comparison covers one selected group.

### Which rules survive a change of observer?

For $u'=hu$, $v'=v/h$, both physical flux amplitudes transform by $1/\sqrt h$. The leading paired rule scales R by $1/\sqrt{\Delta v'}$ and L by $1/(8\sqrt{\Delta u'})$. This cancels the boost on R and leaves a factor $1/h$ on L before rounding. Repeating the same 160 cases at $h=4/3$ changed the signed aperture reading by 0.000205 on average in absolute value after transforming back. The largest change was 0.000731. The nominal mean reading was 0.003976. Thus the rule that led on accuracy alone depends on the coordinates if it is applied afresh in each frame.

In the separate frames study, the selected 16-bit rule rescaled L with the square root of the edge length and used the interval count. It compared each spacing to the previous spacing on its own axis. Both factors are arranged to cancel the coordinate dependence. The recorded changes of the field and the two aperture readings were zero. Comparing the spacings on the two axes directly instead produced a worst group mean absolute aperture change of 0.00767. A zero shift alone is insufficient. A different covariant encoding reached 84.2% fine-grid error. These are passive changes of a marked experiment. They leave the [moving beam constraint](beam.md) in place.

Transposing the two signal channels is a separate control. The selected 16-bit binary rule reduced the largest group mean absolute change of signed readings from 0.08487 to 0.000164. It still chooses the same side first on exact ties. The selected rule from each study has only been tested under that study's transformations.

## A clock can move correctly and give the wrong redshift

At 24 fractional bits, the paired clock matched the unrounded moving rate to within $2.6\,10^{-6}$ across the numerical grid. That unrounded rate already differs from special relativity by up to 0.00574 on the 1,024-site ring. The difference comes from the chosen dispersion and finite gap. Increasing arithmetic precision cannot remove it.

The lift estimator divides the difference of two clock rates by twice the imposed potential. Errors that look small in either clock can dominate this difference. The [512-site example](data/clock-sign.json) uses rest phase 0.15, work $W=a$ and nine initial phases.

| Dimensionless potential amplitude | Mean moving rate, paired | Mean lift, paired | Unrounded lift | Range width of paired lift across phases |
| --- | ---: | ---: | ---: | ---: |
| $2^{-6}$ | 0.94997609 | +0.99974 | +1 | 0.00186 |
| $2^{-18}$ | 0.94997609 | −0.31188 | +1 | 5.43982 |

At the weakest setting the paired mean lift was nonpositive in four of eighteen configurations. All six finite rules had this problem in at least two configurations. None did at the two stronger settings. Treat this as a resolution failure. Gravity was imposed, and the same reference calculation supplies the expected positive sign. For the next model require convergence of the signed clock difference and the falling packet together, varying the initial phase and keeping the observation window fixed.

## Measured caesium reversal remains unexplained

None of the 360 finite combinations reached the central 4B bin within two reported statistical errors. The [archived measurement](../../../../foundations/local_dynamics/motion_phase/README.md) is $0.421319\pm0.027597$. The closest prediction was 0.680537, high by 9.39 quoted errors, with a simulation standard error of 0.00123 and up to 5.72% normalization error across its panels. A retrospective check retaining only the 281 combinations with at most 1% normalization error and no wraps gave a minimum of 0.685730. All 48 noisy 24-bit settings returned about 0.685757, the unrounded prediction with the loss fixed by the forward data.

The estimates use an analytic reference plus a paired correction. Raw simulation means are stored separately. Some low-precision trials violate probability normalization. The best forward training score even included a normalization error greater than one. The six separate Robens correlations at nominal angles remained within two statistical errors for both the unrounded and 24-bit paired one-pulse models. Keep their angle systematics separate. The published panels share controls and lack raw covariance, so these discrepancies are descriptive. A change to the reversal mechanism or instrument model needs independent calibration and must keep the spin and forward data.

## Which mass assignments survive free fall?

The [material tests](../../README.md) use the signed Earth contrasts from Seattle, rubidium and MICROSCOPE. For each of 200 constituent and schedule choices per work assignment, take the boundary allowed by the two ground readings and forecast Ti minus Pt in orbit. All 200 rest-phase and all 200 compensated boundary forecasts missed the flight interval. Shrinking the cycle recovered agreements. Conversely, at the boundary from Seattle and MICROSCOPE, every rubidium forecast was inside its interval. The inertia assignment makes the composition contrast zero by construction. All 200 inertia cases ran to the scan cap. These counts reuse the same measurements.

For [one exchange with separate neutron, proton and electron carriers and metric binding](data/ground-flight.json), rest-phase work allowed a cycle of $1.548\,10^{-29}$ s at the ground boundary. It predicted $-91.07\,10^{-15}$ in orbit against $(-1.50\pm2.75)10^{-15}$, a residual of −32.62 quoted errors. Including MICROSCOPE reduced this conditional upper edge to $4.255\,10^{-30}$ s. The single-exchange rest-phase limits span $3.94\,10^{-30}$ to $8.30\,10^{-30}$ s across binding and charged-carrier choices. The [earlier whole-atom model](measurements.md) has different assumptions. These are per-reading cuts and conditional scan boundaries. The zero-cycle limit still passes. No positive cycle was detected.

## Decision and reproduction

Prioritize one combined test of paired increments with the frame-compatible encoding. Charge the rule for any supplied scale or previous spacing. Use a matched directly rounded control at every resolution. Require both channel orders, transformed readings and weak clock differences to pass before crediting a common mechanism. The caesium reversal needs a separately constrained physical explanation. No registered simulator law or parity score changed.

The [combined evaluation](overnight.json) verified the nine pinned evaluations. Additional Brain job `173cec36f6d04b34a15eaf20c8f6275e` on revision `284894aae9cd14482a1f5634fd77b3b38fe2a64f` passed both [audit checks](test_readback.py) and produced the [archived extract](data/readback.json). To repeat the audit through the scheduler, use the following command from the project root.

```sh
python3 -S -m rip_queue.client submit capacity-readback --revision 284894aae9cd14482a1f5634fd77b3b38fe2a64f \
    --after b8bf38eca11447df9fd5e82d9ba5e096 \
    --after 1316c0e7d790490280cf45025f42ac3a \
    --after aee34b4baba84571bbdb1d1c9406995e \
    --after 2e934446955944e0a88fa8542ec5c3ab \
    --after c85c2739120245319d24e2530c9adfa5 \
    --after 67980a13f3b943768e3984c09653285c \
    --after 8fa082489fc047f0b13a2a0da2c357d6 \
    --after 3daf19b9d8334bab91d828d096c68ed5 \
    --after 4c052e39f00d4ad0a3fa72c073532cc9
```
