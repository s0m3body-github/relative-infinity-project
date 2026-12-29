# Reproducing the light and decision studies

[Findings](README.md) · [Calibration](observations.md) · [Model](bound.md) · [Circuit](depth.md) · [Assumptions](inventory.json)

## Scope and order of work

These are secondary analyses of public measurements and mathematical tests in the simulator. The original paper, published analysis and archive structure were available during design. The retinal and behavioral archives contain separate preparations. There is no new empirical parity score and no measurement of experience. The [previous EEG failure](../pulses/observations.md) remains in force. We did not open a new protected consciousness sample.

| Public record | What was fixed |
|---|---|
| [7ffbf91b](https://github.com/s0m3body-github/relative-infinity-project/commit/7ffbf91b1b975cd925fc8a21ebe0655bb5c6cd51) | Optical contrast and choice tests before scoring individual reports |
| [b96a4aab](https://github.com/s0m3body-github/relative-infinity-project/commit/b96a4aab2460f58f993e4dd677567e39aea5d0cf) | [First numerical gap](first.json), proposed correction and separate retinal gate |
| [347009bb](https://github.com/s0m3body-github/relative-infinity-project/commit/347009bb99c0ca3e3b84dfbac30586d1c107a45e) | Four-pixel hypothesis and electronic comparison |
| [d245c0f3](https://github.com/s0m3body-github/relative-infinity-project/commit/d245c0f3f3a6ad3dae65beb22b31817b55aa4ecf) | Larger circuit extension and exploratory file averages |
| [a5989778](https://github.com/s0m3body-github/relative-infinity-project/commit/a59897780b18cb95b2079424bbc87ebd510fbec9) | Past-label control on the same reports |
| [5ee361df](https://github.com/s0m3body-github/relative-infinity-project/commit/5ee361dfae6de52e27b12422c3c2e2505b40fd95) | Alternative units and epoch controls |

The single-flash bound, portability investigation and calibration scan came after the primary results. Preserve these distinctions when interpreting the 5% calculations. There is no global confirmatory test across exploratory analyses.

## Raw material

* [Kilpeläinen et al.](https://doi.org/10.1038/s41467-024-48750-y), [Figshare inputs](https://doi.org/10.6084/m9.figshare.25737099.v1), [analysis release](https://doi.org/10.5281/zenodo.10459936). The source file identifier is 46047231. [Acquisition](acquire.py) verifies the complete zip by SHA-256, copies 241 unmodified MAT members under numeric names in the build tree and checks the [mapping](files.json) and [input manifest](../../../../rip_queue/datasets/agency-flashes.sha256). The original participant keys and individual epochs remain in the source archive. Public summaries omit the scheduler payloads.
* [Thiele and Lamberty](https://doi.org/10.5281/zenodo.15148487), *Cryogenic feed-forward of a Photonic Quantum State*, CC BY 4.0, [license](https://creativecommons.org/licenses/by/4.0/). The [rate file](Detector_bias_countrate.csv) is included with LF line endings. Its hash is checked after restoring CRLF. See the [response model and limits](detectors.md).

## Reductions

The common prefix for the scheduled study names is `agency-light`. Each summary records the source digests, including its experiment, scheduler description and scoring code. A diagnostic result records a completed comparison. It does not imply that every tested physical law survived.

| Suffix | Work |
|---|---|
| [limit](lightlimit.json) | Direct binary tables, threshold hulls, LP and independent difference CDF |
| [vision](lightvision.json) | All 28 participant and task folders |
| [gate](lightgate.json) | 65 separate retinal files in 33 parts |
| [pixels](lightpixels.json) | Every four-input rule by two invariant layer sizes, plus the serial detector |
| [depth](lightdepth.json) | Second truth-table implementation, larger constructions, column permutations |
| [pool](lightpool.json) | File-weighted contrasts and label leakage |
| [sequence](lightsequence.json) | Conditional assignment laws and remembered labels |
| [replay](lightreplay.json) | Recomputed these seven from the issued sources in 44 parts, 220 comparisons and 28 test executions |
| [units](lightunits.json) | Native spike clock, both unit conventions, with and without trimming |
| [single](lightsingle.json) | Recomputed the four selections and tested individual exposure limits |
| [port](lightport.json) | Sixteen complete worker comparisons on two machines |
| [endpoint](lightendpoint.json) | Repeated on all three machines and checked perfect responses |
| [support](lightsupport.json) | Definitive finite-support classification, two numerical methods and 41 intensity scales |

## Retained failures and authoritative comparisons

1. [The first finite search](first.json) preserved the failed equality check. [The new implementation](limit_study.py) still calculates the old result and requires its worst discrepancy. The test for the repair initially lacked an import. Both affected studies were rerun with the missing helper present.
2. The first repeat of the unit audit flagged a mismatch despite identical returned spike counts. A rerun with per-field diagnostics and the first portability batch matched. That batch had missed the worker which signaled the difference. The [expanded check](lightendpoint.json) found the shift on four of the 33 retinal reductions. The old nominal raw exceedance counts, 13 and 13, became 12 and 14. The adverse rate conversion also shifted. One rate-conversion entropy maximum differed by about $10^{-16}$. The sampling-adjusted exceedances were stable.
3. At any finite intensity the two count laws share the double-empty outcome. Thus $V<1$, even if both numerical solvers return one. An observed contrast of magnitude one is always beyond the population ceiling. The [corrected check](support.py) applies that exact test before comparing the two independent numerical estimates. Use [its counts](lightsupport.json) for raw exceedances. The earlier uncorrected fields remain available to reproduce the failure. A sample can look perfect by chance.

All 41 full repetitions in the final study agreed across the three workers. The direct convolution and the independent difference CDF agreed on every corrected classification. In the archived fixed summaries the human order is nominal, half, double and cornea. Retinal order is full disk then weighted. The separate scale scan uses $2^{j/20}$ for integer $-20\le j\le20$. The physical comparison uses the unrounded shared support for every finite mean.

## External replay

Run from the root with CPython 3.12 and the [pinned numerical dependencies](../../../../rip_queue/requirements.lock). Standalone commands are for independent readers. Project runs use the scheduled studies above.

~~~sh
python3 -m foundations.agency.through.photons.reproduce limit pixels depth
python3 -S -m foundations.agency.through.photons.acquire
python3 -m foundations.agency.through.photons.reproduce vision gate pool sequence
~~~

The second replay command for measurements checks the historical summaries, including the machine-sensitive raw fields. A discrepancy there needs a field comparison. To test the corrected measurements and individual-flash limits directly, run the following. The one full pass below exercises every fixed calibration and the individual-flash comparison. The scan repeats the fixed checks on each worker.

~~~sh
RIP_DATASETS='{"agency-flashes":"."}' python3 - <<'PY'
from pathlib import Path
import json
from hashlib import sha256
from foundations.agency.through.photons import support_study as check
from foundations.agency.through.photons import single_study as spike
from foundations.agency.through.photons.batch import ROOT
from foundations.agency.through.reproduce import equal

def load(study):
    ref = json.loads((ROOT / ("light"+study+".json")).read_text())
    for name,digest in ref["sources"].items():
        assert sha256(Path(name).read_bytes()).hexdigest()==digest, name
    return ref["audit"]

expected = load("support")
assert not check.evaluate("tests")["flags"]
fixed = check.evaluate("20")
assert not fixed["flags"] and equal(expected["variants"],[fixed["fixed"]])
rows = {k:spike.evaluate(k) for k in ("tests",*spike.PARTS)}
assert not any(r["flags"] for r in rows.values())
result = spike.review(rows)
assert equal(load("single")["variants"],result["variants"])
print("Historical comparison differences", result["residuals"])
print("Corrected counts and single-flash limits agree")
PY
~~~

The historical float comparison uses $10^{-14}$ absolute tolerance. Verify any residual against the retained portability differences. The retest of integer verdicts in the support comparison uses exact counts. Full studies retain the complete alternative assignments and discarded trials in the external source and build tree. No cross-project simulator law or routing changed.
