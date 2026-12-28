# Evidence for exchanging phase and recognizing a completed turn

[Overview](README.md) · [Dependency inventory](inventory.json) · [Prior checks](../impact/runs.md)

First we retrieved the previous independent evolution, coupling, equal-work challenge and crossed-speed studies. All four final records agreed byte for byte with their earlier archives. The table gives the public design receipts of 28 December 2026 UTC, working pins and job counts including reviews. Later designs followed the evidence that motivated them.

| Receipt | Study | Working pin | Entries | Evidence |
|---|---|---|---:|---|
| [14:21:23](push.json) | present-link | `e2a74b02` | 108 | [Plan](protocol.md) · [Trials](link_study.py) · [Records](link.json) |
| [14:25:28](contact-push.json) | present-cone | `424188e8` | 30 | [Plan](contact-plan.md) · [Paired replay](cone_study.py) · [Records](cone.json) |
| [14:25:28](contact-push.json) | present-contact | `7cd81394` | 128 | [Plan](contact-plan.md) · [Local crossings](contact_study.py) · [Records](contact.json) |
| [14:29:44](age-push.json) | present-age | `4527d1bd` | 84 | [Plan](age-plan.md) · [First histories](age_study.py) · [Records](age.json) |
| [14:33:25](cadence-push.json) | present-cadence | `a78316c3` | 124 | [Plan](cadence-plan.md) · [Original scorer](https://github.com/s0m3body-github/relative-infinity-project/blob/44344aae8f5ed7d9305706061a154b1799c0068f/foundations/present/launch/link/cadence_study.py) · [Flights and failed test](cadence-original.json) |
| [14:36:12](correction-push.json) | present-rescore | `f4bd825d` | 6 | [Correction](correction.md) · [Independent replay](rescore_study.py) · [Decisions](rescore.json) |
| [14:38:40](margin-push.json) | present-margin | `36d7da69` | 11 | [Plan](margin-plan.md) · [Precision test](margin_study.py) · [Final scores](margin.json) |

All 491 entries completed, 46 on Brain, 232 on D1 and 213 on D2. The 488 diagnostics and three gaps count scheduler entries. The first review retained the two cross-build discrepancies. The initial cadence test and its review failed because of an interpolation error. All three are still visible. No shared dynamics, measurement routing or calibrated experimental scores changed. The previous [shared regression](../../regression.json) remains at its original pin.

## What to read

* **Link.** The local records hold the central intensity, real and imaginary parts of the local relative product and intensities one unit left and right. The account rows contain time, three kinetic-plus-gradient and self energies, three charges, three momenta, the interaction energy and the two intensity-centre displacements. The order is emitter, receiver, radiation. The single-channel test reuses the second matter field and the other fields remain zero.
* **Causality.** [The two executables](cone.cpp) compare the same worker's histories and the issued numerical readings. Both original cross-build discrepancies remain in the first review. The paired test checks the entire exterior at every update. The half-step scheme has a wider numerical cone.
* **Contact and age.** Use the local intensities alone for classification. In the age keys the third number is twice the separation. The inspection accounts use time, energy, charge, momentum and energy beyond the two radius-eight regions. The entries at −1 and −2 are codes for the isolated initial source and its state at attachment. The age study uses piecewise linear interpolation at eighths of a unit for its interpolated control.
* **Cadence.** Here the third number is four times the separation. In the frozen flight archive use `results` for the physical returns. The first classifications are invalid. [The repaired formula](cadence_study.py) and [an independent check](rescore_study.py) used those same returns. The [intermediate version](https://github.com/s0m3body-github/relative-infinity-project/blob/f47f53f0db87779086590de3265112154a406a10/foundations/present/launch/link/cadence_study.py) grouped half-amplitude and half-spacing records together. This changed their pooled summary alone. Use [margin.json](margin.json) for the final separated groups. Each score is correct count, total and minimum signed margin in units of $10^{-5}$. Decisions list the estimate, signed margin and both nearest pairs of distance in record space and physical separation in sixty-fourths. Only the known-distance control is given a separation.
* **Limits.** Matching within a chosen tolerance and agreeing across numerical schemes are finite checks. No continuum error estimate, experimental validation or independence from the source preparation follows. The tests use receiver material, plus an ideal local counter and stored reference. They have no model of the work required for passive sampling or classification.

## Independent reproduction

From the repository root use Python 3.12, NumPy and g++ with C++17 support. The [compiler options](../impact/assess.py) permit native instructions. Each runner has a `PARTS` list, `evaluate(part)` and `review(rows)`. Collect all keyed trials before calling a review. The [study definitions](../../../../rip_queue/studies/) specify the input grids. Temporary files are under `build/impact/`.

```sh
python3 - <<'PY'
from foundations.present.launch.link import link_study, cone_study, contact_study
from foundations.present.launch.link import age_study, cadence_study, rescore_study, margin_study
print(link_study.evaluate("32_1_56_90_1_live")["final"])
print(cone_study.evaluate("16_2_native_0"))
print(contact_study.evaluate("32_1_56_1_joined")["local"])
print(age_study.evaluate("32_1_126_full")["state"][1]["local"])
print(cadence_study.evaluate("32_1_227_full")["values"])
print(rescore_study.evaluate("score")["scores"]["reserved"])
print(margin_study.review({p: margin_study.evaluate(p) for p in margin_study.PARTS})["joint"])
PY
```

The current implementation uses one corrected scoring path. The historical revisions above reproduce the failed weight calculation and the intermediate grouping without a compatibility switch.
