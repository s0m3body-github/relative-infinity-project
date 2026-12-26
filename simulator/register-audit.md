# What the measurement register can tell us

[14 December register](measurement-results.md) · [Frozen CSV](measurement-results.csv) · [Case lists and counts](register-profile.json) · [Audit code](lab/register_profile.py)

**A pass means that a specific prediction met the criterion on that row.** The 261 cases include different physical laws, successive revisions tested on reused observations and different notions of agreement. A tally can identify gaps worth investigating. Dividing the passes by 261 cannot estimate how often a single theory will succeed on new data.

## How much independent evidence is there?

The [archive audit](lab/register_profile.py) checks the pinned input hashes and counts each preparation separately. Both `ideal` and `stage-survival` give the following figures. They reuse the same measurements. Neither is an independent replication of the other.

| Feature | Cases or entries per preparation |
| --- | ---: |
| Candidate and reference both pass | 132 |
| Both miss | 83 |
| Reference alone passes | 33 |
| Candidate alone passes | 13 |
| Joint passes with zero recorded maximum absolute prediction difference | 39 of 132 |
| Distinct source strings | 170 |
| Distinct criterion strings | 182 |
| Cases with one record | 78 |
| Cases with at most four records | 131 |
| Cases with at most five records | 143 |
| Median records per case | 4 |
| Electron–hydrogen collision cases | 53 |
| Candidate-only passes in that family | 8 of 13 |
| Candidate-only passes with higher candidate RMS error | 2 of 13 |

One source field can list several papers. Several fields can describe the same data. The 170 strings count provenance labels, and the 182 criterion texts measure variation in wording. Neither gives the number of statistically independent tests. A record can itself summarize many trials. A zero in `maximum_absolute_model_difference` establishes equality at recorded precision on these readings. The underlying mechanisms could disagree on another intervention.

## What changed on rerun?

The [separate provider replay](lab/register-replay.json) on 26 December reproduced all verdicts, criteria and record counts across 9,284 observations per preparation. Against the frozen binding checkpoint, **261/261** stage-survival reports and **258/261** ideal reports matched byte for byte. The ideal discrepancies were Stanford narrow Bragg, three-cloud gravity phase and tungsten-source phase. The entire ideal report matches the previously recorded [native arithmetic variant](lab/arithmetic.md#whole-register-control). We retain the strict digest failure.

The 1,057 simulator and 68 domain tests passed. Of 17 versioned studies, three performed a fresh calculation and fourteen verified archived evidence. The review retained the earlier charge-filter, half-high splitting and interval failures. These checks cover software and evidence integrity. They add no new experimental observations.

## Why the better RMS can still miss

Both exceptions require **every** prediction to fall within two side-specific plotted bars at nominal scale. RMS error weights raw residuals quadratically, without accounting for those unequal tolerances. The archived ideal comparisons give the following results.

| Case and units | Candidate inside | Reference inside | Candidate RMS | Reference RMS |
| --- | ---: | ---: | ---: | ---: |
| [`hydrogen-mixture-excitation`](../quantum/electron_current/collision_light/response/README.md), Bohr²/sr | 12/12 | 10/12 | 0.009006 | 0.001648 |
| [`hydrogen-spectral-19-total`](../quantum/electron_current/collision_light/response/spectral_target/README.md), Bohr² | 3/3 | 1/3 | 0.020745 | 0.014447 |

The first row uses the twelve matched optical angles, a subset of 25 measured points. The reference miss at 90° depends on digitization, while the 100° miss survives the reported sensitivity check. The second row compares integrated channels at 19.6 eV. It says nothing about passing every angular measurement. The RMS orderings and original verdicts are both useful.

## What would test one law?

Keep this register as the history of the search. For a common predictive score, use a separate versioned study with the following commitments **before** access to the assessment outcomes.

1. Pin one law, its preparation, the reference, admissible inputs, solver, nuisance parameters and calibration rule. Publish the domain and list every excluded case with a reason. Keep failures and unavailable predictions in scope reports.
2. Assign an observation identifier to each underlying measurement. Group shared observations, related reductions and calibrations before splitting. Hold out entire independent groups. Previously inspected targets and results used to design successors count as development data. Another preparation of an old row does not create a holdout.
3. Declare the residual vector, units, uncertainty model, covariance including calibration and cross-experiment dependencies, and decision rule. For an appropriate nonsingular Gaussian model use $r^\top C^{-1}r$ on the same records for each predictor. State the treatment of fitted parameters and the reference distribution. For counts, bounds or missing covariance, justify the likelihood or report separate diagnostic scores. Do not silently substitute independent errors.
4. Save immutable predictions and input hashes before unsealing outcomes. Score once. Keep the signed residuals, numerical errors, misses and sensitivity controls. Any revision informed by those outcomes needs a new untouched assessment group.

The [ion comparison](../quantum/particle_love/methods.md#one-fixed-law-on-the-longer-chains) demonstrates the scoring step retrospectively. One cosine law and three short-chain calibrations predict 21 longer chains. Propagating the calibration error gives a quadratic cost of 34.13 for independent plotted errors and 266.82 under the strongest assumed correlation. The same reference gives the same costs. Neither the old CSV nor this example supplies a new blinded sample or a justified covariance across the register.

## What will stay outside model development?

[Acoustic transfer v1](../cosmology/expansion_rate/acoustic/reservation.md) reserves the first two eligible bins from one independent future release. The rules exclude the observations and sources used for development and require a documented independent opening. The [executable comparison](../cosmology/expansion_rate/acoustic/reservation.py) propagates calibration errors across both bins and reports one quadratic cost per predictor. Only synthetic controls have run. The two future cases contribute nothing to current totals.

## Reproduce the audit

From the repository root, an external reviewer can run

```sh
python3 -S -m unittest simulator.lab.test_register_profile
python3 -S -m simulator.lab.register_profile
```

The [JSON](register-profile.json) lists the cases in each exception set and identifies the original table by hash. The audit reads archived numbers only. The [laboratory guide](lab/README.md) describes the separate procedure for rerunning physical predictions.
