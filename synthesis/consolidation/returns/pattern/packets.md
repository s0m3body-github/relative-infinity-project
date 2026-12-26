# Which physical information survives a three-packet collision?

**Update.** The [new handoff](receivers.md) supersedes the moving spectral scan and joint phase review below. Use the replacement IDs there. The other studies continue unchanged.

22 December 2026 · [Reply and readings](../../../../repo/publication/drafts/hidden-phase/Where-did-the-waves-go.md) · [Integrability objection](../../../../repo/publication/drafts/hidden-phase/Reply-to-colleague-on-integrability.md) · [Original experiment](runs.md#equal-energy-comparison)

**A density-only state loses a measurable distinction.** Rotating the outer packets changes no local phase-invariant quantity at preparation. After overlap, even the linear field distinguishes these preparations. The stronger question is which nonlinear structures remain recognizable. This is a one-dimensional classical field test. It makes no change to the measurement or relativity register.

## Two different preparations

* In the earlier Gaussian experiment, fixing intensity, momentum and energy left additional information free. At widths 1.4 and 2.8 the matched inputs have extra integral K of −0.046413 and −0.166791. The initial stationary spectrum predicts frequencies 0.862078 and 0.851693. [Initial results](scattering.json) include a separate smoothly truncated Gaussian test at separations 14 and 21. Only stationary zeros located by the bounded search enter this comparison. [Extra integral](integrals.py) follows [Pelinovsky and Shimabukuro, Eq. 7](https://arxiv.org/pdf/1304.1748#page=2). An early sign error in the spectral convention failed the pilot. The corrected [checks](spectral-checks.json) preceded the 89-job study.
* For the colleague’s compact packets use [the actual profile](outgoing.py) of radius 4, centres 0 and ±12 and integrated intensities 1.6 and 0.4 on each side. Both components initially agree. The disjoint supports also match K pointwise. Only the relative phase changes. The [12 benchmark runs](bump.json) reproduce all six central percentages to within 0.008 percentage points at spacing 1/48. Keep the 1/24 results. The supplied numbers were known in advance.

## Tests and limits

1. [Evolution](outgoing.py) and [trajectory checks](outgoing_score.py) use 32 samples of the phase circle in steps of π/16, separations 10, 12 and 16, four Hamiltonians at ε = 0, 0.125, 0.5 and 1, plus the linear control. At spacings 1/16, 1/32 and 1/64 record 200, 400, 600 and 800. The [joint review](outgoing_review.py) tests the final trajectory against the two earlier samples. Retain every failed track, phase slip and window sensitivity. A difference between adjacent phase samples brackets a possible transition only. A 3.5% screening tolerance on mass can hide a systematic error. Inspect signed residuals even when the screen passes.
2. [Moving zeros](moving_zeros.py) uses the initial field and [Saalmann’s spectral problem](https://arxiv.org/pdf/1807.00623#page=3) for the Thirring case only. Two grids search angles 0.015 to 0.66 and rapidities −0.41 to 0.41. Zeros can be missed. Compare the signed branches against the observed motion without tuning the root to the outcome. [Selected records](first-peaks.json) include the finer mesh. Discrete roots for one preparation do not establish quantized particle masses.
3. [Moving receivers](projection.py) take the [initial modes](mode_inputs.json) and calibrate one centroid offset per trace at 400. Include 800, 1200 and 1600, both windows, wrapped phase drift, both directions, the stationary candidate and a linear control. [First equal-phase results](first-projection.json). A bright peak can change identity. Projection tests the shape and speed together.
4. [Scalar charge](pairing.py) follows [Boussaïd and Comech](https://arxiv.org/abs/1711.05654). For the scalar equation define the conjugate partner C(u,v) = (u*,−v*) and D = ∫(u²−v²) dx. The spatial integral of the corresponding continuity equation is conserved on the whole line. Here reflection symmetry forces the total D to zero. Opposite windows may carry opposite complex D. In a finite window, flux matters.

For a pure localized scalar wave with one nonzero frequency the whole-line D vanishes. Under z → a z + b C z with a real positive and a²−|b|² = 1, the scalar interaction, energy and momentum stay fixed. For an original amount Q₀ the observed Q = (a²+|b|²)Q₀ and D = 2ab Q₀. Hence Q₀ = √(Q²−|D|²). The predicted rest energy is 4 asinh(Q₀/4). A coexisting conjugate wave could give a negative residual against the uncorrected 4 asinh(Q/4). [First scalar result](first-pairing.json).

The [test](test_pairing.py) checks this on exact waves and checks the symmetry of the discrete update. For each side and radius 12, 20 and 32 freeze r = D/(Q+Q₀) at 400. At later times use the amount in (z−r C z)/√(1−|r|²) to predict mass. [Compare](pairing_score.py) against the original estimate, the instantaneous correction, the other apertures, other meshes and the signed left and right charges. Treat a window crossing the origin or a switching peak as ambiguous. The correction using the current D can improve a fit to mixed radiation. Look for stability of the *frozen* complex ratio, the sign across the two sides and independent shape agreement. The other interactions are controls. The linear case has no bound-wave mass prediction.

## Shared scheduler

[Gaussian inputs and scores](spectral-jobs.json) · [Nodes](spectral-nodes.csv) · [Phase inputs and scores](outgoing-jobs.json) · [Nodes](outgoing-nodes.csv) · [Pilots and retries](outgoing-checks.json) · [Projection](projection-jobs.json) · [Scalar charge](pairing-jobs.json). These are assignment snapshots. Refresh them from the scheduler on collection.

| Study or review | ID | Pinned revision | Score run |
|---|---|---|---|
| Gaussian spectrum | 3ca01e59961e47cd8c2e15a3e339924b | 8ce418c675d791f80826eece5a03fcc5f31dc58c | 0195a680662c4b5aa56517b106e40b5b |
| Gaussian and spectrum review | 3f71c9fde085437f98d83f5113d2571f | ff1572f8704a5c0a109da3ae2f0f477ee2f6880c | same ID |
| Reproduction | 8bd634a6d6f04deabae4c506f5e07089 | 50251825b7a396233eca62f9d4195efc5598ecd4 | b5e724f414e940da93f1e3bc38cc7180 |
| Separation 12 | 066edac882de48c1833ead5516a1bbdb | 25e5f3f2b63a6ec01800f44b391f45b88fc25206 | 9f23419bfbf0460d936c41ed826b4314 |
| Separation 10 | 707907100e8047dcbca9918359665937 | 25e5f3f2b63a6ec01800f44b391f45b88fc25206 | 3e5ac46ca42a43648311b888e787d3c8 |
| Separation 16 | a07a4b9e29154c38a7386f4bb51bc4fb | 25e5f3f2b63a6ec01800f44b391f45b88fc25206 | 40980020faa1486b8e6686c14c532272 |
| Moving spectrum | 136b29980dc54354b76c2bf9df4dfcb4 | 2f6c779463bb57c5825a29217521d5d66620f487 | e43aeccee81d42268a1250b31652c0d6 |
| Joint phase review | fc0f77baac70425b8d5056be2f958cd6 | 695e9004269277ff5b0bbf85bb31342cc69e4354 | same ID |
| Moving receivers | 431298ef3bb34feb85bcaaa3587d3e35 | 13c342701a0299c5afd1f1fda210d735a23ef4ef | bbdf40fcb14a42e6a2b5538aa5e1897f |
| Scalar charge | e49ec46df29f460fb8498abc194b9c30 | 16a9f3ebb80809abe52689e2211e31d33a5e697d | b5335f7e716b453ab902834e7a73a934 |

D2 lacked g++ for two initial benchmark cases. Brain completed the cases as 3b512f34ff5d4f749cd6c5d30839fe87 and 6341460c030f4a098c24c6a401977f87. The blocked reducer 92a227aed8834c4ab339feecdbee3f3c was replaced using all twelve verified inputs. Keep the history and reuse that score. The longer grid uses the [portable kernel](stream.py). Moving receiver pilot 218bca4acba04c82976295b85d1da72c and scalar pilot 0eb40cec1cef4f2c838935bb33dab8ef passed.

```sh
python3 -S -m rip_queue.client studies
# Substitute any study ID above to record the final hosts and statuses.
python3 -S -m rip_queue.client studies e49ec46df29f460fb8498abc194b9c30 --json
for id in 24316f1019ff4d18976c574f6db0f42b 3f71c9fde085437f98d83f5113d2571f 4295837c3b074e49993c121480ca811a bbdf40fcb14a42e6a2b5538aa5e1897f b5335f7e716b453ab902834e7a73a934
do
    python3 -S -m rip_queue.client status "$id"
    # Once completed, run python3 -S -m rip_queue.client fetch "$id"
done
```

The client verifies receipts in build/brain-compute/results. Use the existing [equal-energy commands](runs.md#equal-energy-comparison) for the underlying 351 cases. Rebuild parent manifests only when repeating a study at a new revision.
