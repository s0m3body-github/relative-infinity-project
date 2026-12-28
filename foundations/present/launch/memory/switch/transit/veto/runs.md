# Evidence for the local decision

[Results](README.md) · [Gate](decision.md) · [Guide](guide.md) · [Calibration](origin.md) · [Dependency inventory](inventory.json) · [Previous review](../regression.json)

The designs were pushed on 28 December 2026 UTC. Each entry count includes the dependent reduction. All trials and all three reductions completed. The verdicts describe mathematical tests on classical data.

| Issued | Study | Working pin | Entries | Inputs, source and output |
|---|---|---|---:|---|
| [17:19:57](push.json) | present-veto | `9b4b7240` | 151 | [Protocol](protocol.md) · [Contacts](trial.py) · [Study](veto_study.py) · [Results](veto.json) |
| [17:23:43](guide-push.json) | present-guide | `e160691d` | 69 | [Protocol](guide-plan.md) · [Motion](guide.py) · [Study](guide_study.py) · [Results](guide.json) |
| [17:29:46](origin-push.json) | present-origin | `f4be7f8b` | 34 | [Protocol](origin-plan.md) · [Integer votes](origin.py) · [Study](origin_study.py) · [Results](origin.json) |

## What the entries mean

* A field key such as `64_1709_72` specifies inverse pitch, distance in thirty-seconds and signed radial velocity in thousandths. Each pair is fresh first, older second. The new two-contact cohort has 64 pairs at each of two pitches. The older cohort and its mesh challenges are controls. The guide and calibration studies reuse the earlier guided releases. Calibration followed the observation of a perfect score in one perturbed case.
* The [local gate](gate.py) has no access to the labels. For each profile the stored signs and their alternatives can be recomputed from the two individual exit impulses. The [scorer](risk.py) returns correct, blank, wrong and eight times the total loss. Each point on a threshold or lookup frontier is wrong, blank. The integer threshold family preserves the sign. A lookup can change it, but only identically for identical records. With zero mistakes allowed on each sample, single-mark lookups need at least six blanks on the coarse grid and five on the fine grid. Both timing pairs can separate the classes on each grid separately.
* In the guide archive a block has two pair keys at 1/64 and four on the other pitches. The momentum array retains all three components, the orientation, the unrounded collective reading and the combination after separate rounding. The largest measured changes under the specified affine disturbances were below $4.13\times10^{-13}$ for the collective reading, $1.18\times10^{-13}$ for spring state and zero for forward speed.
* Calibration comparison entries give the three counts at zero, the three at half a unit, the exact perfect and error-free fractions, and the smallest and largest correct counts. Each count triple is correct, blank, wrong. `isolated` records a single history changing at a tie relative to both adjoining intervals. The joint search counts every setting, including ties, when optimizing. It uses interval length only for reporting fractions and breaking final ties. Each constructive witness for the two older histories is a common shift and a slope, in that order.

## Controls and tolerances

Both mechanical studies integrate in time and in forward position and compare steps of 1/1024 and 1/2048 in position. No retained meter classification disagreed between the two fine solvers. Maximum solver or step differences were below 0.000313 and 0.000068 detector units respectively. Energy defects stayed below 0.000032 and 0.000026. The half-arm scaling disagreement stayed below $1.61\times10^{-12}$ and the three-part transverse momentum defect below $3.16\times10^{-13}$. No new field drift exceeded 0.005. These are numerical controls on the specified runs. The exact rounding analysis is conditional on the supplied decimals.

With the signal absent, all six trials gave blanks. Replacing both spring states with the same state removed the distinction, yielding six correct and six incorrect when the old labels were retained. Splitting 51/49 left the wider agreement score unchanged in the new coarse sample. A defect in just one incoming arm left 12 or 18 errors after opposed subtraction. Rotating the guide coupling toward the gradient by 0.1 radians yielded either 127 correct and one blank or 124 correct, one blank and three errors. The portable check retains the one sub-0.001 margin separately from the successful nominal grid forecasts.

## Verification and reproduction

The first shared check at `df7fdcf3` failed because the verifier compared a pitch string with an integer and omitted 16 coarse blocks. Its reduction was blocked. The correction at `2381890f` reads all 32 blocks and leaves the issued study files intact. The [portable output](portable.json) contains the three new archive checks from that revision. It includes the separate arm timing comparison and the independent integer replay of the centred offset sweep. The whole-register review is a separate calculation.

The [completed simulator review](regression.json) at `2381890f` covered 62 contracts and 266 assumption definitions. All 1,075 simulator and 140 study tests passed, including the two checks that had stopped at the missing blocks. Both full measurement report hashes matched the [preceding review](../regression.json). Each preparation retained 261 cases and 9,284 observations with 132 joint passes, 83 joint gaps, 33 reference-only passes and 13 candidate-only passes. Against the older frozen baseline, stage survival matched 261 case digests. Ideal matched 258, retaining the [known floating-point differences](../../../../../../../simulator/lab/arithmetic.md) for Stanford narrow Bragg phase, three-cloud gravity phase and tungsten source. The two measured replays, priority checks and overall reduction retain the scientific gaps. None of the seven tested assumption changes received replacement credit.

For a new integration start `present-veto`, `present-guide` or `present-origin` through the scheduler at the indicated working revision. Each manifest includes its tests and enforces the full parent set and input hashes. The calibration uses the issued guide decimals. Regenerating the guide with new numerical values defines a different input.

For portable checks in a scheduled job or an external checkout, use the repository root.

```sh
python3 -S -m simulator.lab verify present-veto.v1 present-guide.v1 present-origin.v1
python3 -S -m unittest simulator.lab.test_clock_memory
```

With the study environment, the individual tests are [gate](test_gate.py), [motion](test_guide.py) and [rounding](test_origin.py). To repeat a study from the public tree without the scheduler, replace the module name below as needed. This evaluates the frozen protocol from its inputs.

```sh
python3 - <<'PY'
from foundations.present.launch.memory.switch.transit.veto import veto_study as study
rows = {p: study.evaluate(p) for p in study.PARTS}
print({p: row["flags"] for p, row in rows.items() if row["flags"]})
print(study.review(rows))
PY
```
