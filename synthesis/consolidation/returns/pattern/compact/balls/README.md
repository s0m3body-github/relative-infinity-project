# Can an initially invisible phase change a pulse's speed?

**26 December 2026** · [Study contract](protocol.md) · [Arb proof and error bounds](proof.md) · [Paper](https://github.com/s0m3body-github/relative-infinity-project/blob/main/foundations/hidden_phase/paper.md) · [Specialist questions](https://github.com/s0m3body-github/relative-infinity-project/blob/main/foundations/hidden_phase/review/next.md)

At time 600, two fields with identical initial intensity give fractions **0.32406 and 0.02333** at the same installed detector. At the next detector their readings almost coincide. A fitted speed helps diagnose the physics. Only the installed readings enter the paper's fixed-array comparison.

The endpoint predictions and a separate simulation were supplied before this [protocol was recorded](forecast-push.json). This is a reproduction with a different spectral method and an independent field solver. The supplied feedback reports checks of Sections 3, 8 and 9 and leaves the two-pole reduction, the aperture limit and norming conversion unchecked. The project claims no external peer review.

## Which roots determine the speeds?

[Ball data](certificate.json) · [Direct transfer](spectral.py) · [Tests](test_balls.py) · [Reduction](ball_study.py)

The normalization is $K=1.225881848534826\ldots$. The stronger linear receiver requires exactly **149 labels on the circle and 10 on the arc** at error 0.01. The count from the positive imaginary axis, its conjugate and the analytic closure is **two**. Parameter-dependent Krawczyk inclusion on 128 closed cosine panels encloses a simple branch with strictly positive speed derivative. Reflection supplies the other root. The table rounds the positive-height root. The negative-height partner moves right.

| Phase in units of $\pi/16$ | $a$ | $h$ | $\tanh h$ | $4a$ |
|---:|---:|---:|---:|---:|
| 13 | 0.240750976 | 0.065482531 | 0.065389095 | 0.963003903 |
| 14 | 0.245186669 | 0.076660990 | 0.076511165 | 0.980746678 |
| 15 | 0.247823080 | 0.082494667 | 0.082308039 | 0.991292321 |

All four tests passed, including rejection of overly broad input and failed contraction. The second count shares the analytic tail argument with the [integer certificate](../certificate.md). No field readings enter the root enclosures. The reduction reads them afterwards for comparison.

## What propagates without inverse scattering?

[Field data](field.json) · [Evolution](wave.py) · [Tests](test_wave.py) · [Reduction](field_study.py)

In units with characteristic speed one and $\Delta x=\Delta t$, the split applies a half linear mixing, a half cross-intensity phase, a one-cell shift along each characteristic, then the two half steps in reverse order. Use the same three disjoint bumps, with the normalization computed separately on each grid. The support at 600 lies inside $[-616,616]$, within the grid $[-620,620]$. The diagnostic fits a line with intercept to 21 parabolically interpolated right-hand peaks in $0.04t\le x\le0.11t$ from 400 to 600. Integrate the charge at 600 around the nearest peak grid point. These moving diagnostics have access to the field.

| Phase | Speed at step 1/20 | 1/40 | 1/80 | Charge within 12 at 1/80 | Within 18 |
|---:|---:|---:|---:|---:|---:|
| 13 | 0.0652081 | 0.0654545 | 0.0655160 | 0.950409 | 0.963729 |
| 14 | 0.0763350 | 0.0765603 | 0.0766165 | 0.971422 | 0.980889 |
| 15 | 0.0821253 | 0.0823429 | 0.0823972 | 0.983802 | 0.991028 |

The fine speeds exceed the spectral targets by 0.000127, 0.000105 and 0.000089. The largest absolute radius-18 charge discrepancy from $4a$ is 0.000726 after rounding up. A finite-time peak can be displaced by radiation. The difference from the spectral prediction need not decrease at every refinement.

For the exact Section 2 wave at $a=\pi/6$, $b=3/8$ and time 40, the relative two-component $L^2$ field error fell from 0.006005 to 0.001501 to 0.0003752. The supplied check reported $5.5\times10^{-4}$ at step 1/40. Its error convention and implementation were unavailable for a matched comparison. All three field tests passed. On the fine compact grid the largest initial pointwise intensity difference was below $10^{-16}$ and the largest sampled absolute charge drift below $1.19\times10^{-11}$.

## What can the observer actually see?

Compare phase 13 minus phase 15 on the same radius-12 aperture at time 600, normalized by 2.4. All four queries fit a common reporting deadline of 672. The required separation is **strictly greater than 0.02 in magnitude**.

| Step | Site 24 | Site 36 | Site 48 | Site 60 |
|---:|---:|---:|---:|---:|
| 1/20 | +0.010749 | +0.303752 | −0.002050 | −0.313937 |
| 1/40 | +0.010290 | +0.301361 | −0.000510 | −0.311545 |
| 1/80 | +0.010179 | +0.300731 | −0.000121 | −0.310915 |

Sites 36 and 60 separate both histories at each resolution. Neither 24 nor 48 does. These are numerical results. The enclosures in the ball audit bound spectral arithmetic and rounding of the archived differences only. They supply no discretization or long-time error bound for the field.

## Reproduction and provenance

Run from the root of the public checkout. The [spectral verifier](replay.py) needs Python 3.10 or later and python-flint 0.9.0. Use the same library version for exact comparisons of the printed ball radii. The first command checks source digests, normalization, labels, winding, inclusion, derivatives and comparisons with the archived field. The second regenerates every spectral transfer as well. Neither needs cluster access.

```sh
python3 -m synthesis.consolidation.returns.pattern.compact.balls.replay
python3 -m synthesis.consolidation.returns.pattern.compact.balls.replay --fresh
```

For fresh field evolution use the [pinned numerical dependencies](../../../../../../rip_queue/requirements.lock) for CPython 3.12 on Linux x86-64. The following calculation regenerates all field trials, checks their flags and compares the new speeds and charges to the archived spectral balls. It leaves both archives unchanged.

```sh
python3 - <<'PY'
from pathlib import Path
import json
from synthesis.consolidation.returns.pattern.compact.balls import field_study as field
rows = {p: field.evaluate(p) for p in field.PARTS}
report = field.review(rows)
assert not report["flags"] and all(not row["flags"] for row in rows.values())
print(report)
from flint import arb
roots = json.loads(Path(field.__file__).with_name("certificate.json").read_text())["audit"]["endpoints"]
for phase, root in roots.items():
    fine = rows[phase + "-80"]
    dv = arb(fine["speed"]) - arb(root["speed"])
    dq = arb(fine["history"][-1][-1]) - arb(root["charge"])
    print(phase, dv, dq)
    assert abs(dv) < arb(".002") and abs(dq) < arb(".04")
PY
```

| Study | Source revision | Study ID | Reduction | Outcome |
|---|---|---|---|---|
| hidden-characteristic | 357d221420ef | 3089855074bf46dfb1c14d63d1e05258 | b22975ea0e6c4365a22dd2baa7bf07e9 | 13 inputs and reduction complete |
| hidden-balls, first attempt | 12c972591098 | 08f2eab045324adca43b4f10bee53729 | 8633a2e71a074661ba5e290279b7a1a1 | Missing python-flint, no scientific result |
| hidden-balls, pinned environment | 0c5842aed0c0 | 2846688802b94f2a928b39e488f7c5fa | cfc0a055916342b99249d4b5faa558f7 | 74 inputs and reduction complete |
| architecture-review | 0c5842aed0c0 | 6cce1ae8348c4f66aee7468185024b30 | b8d2dd21a34a4556b9be4767d4eb3347 | Earlier measurement gaps retained |

At scheduler revision `add022ac73339173e6aa0bf3f4a2c619ab619ac2`, [both public Arb commands](replay.json) reproduced the full spectral reduction, including all 128 panels (run `8808b3656f564b58a0baea0f12cb5d35`). The fresh [original verifier](../verify.py) regenerated 1,659 nodes and windings 2, 1, 1, 1 (run `b86216f86b8149aeac456a34c844a445`). The [rational bounds](../precision.py) reproduced both linear counts (run `5a77e5b26dbe4cbfb1824c0cbb813d06`). Both original results matched the released records.

The revisions identify scheduler inputs. The public files are identified by their SHA-256 digests in each reduction. After installing the pinned wheel separately on all three nodes, preflight f826bd2a989649deb74f4b8aa0545242 passed before the second run. The [environment replay](environment-review.json) passed 1,054 simulator and 68 study tests. Both preparations reproduced all 261 verdicts and the full report digests of the [earlier radial replay](../../../../../../simulator/lab/radial-review.json). Against the historical baseline each matched 258 case digests. The same three floating-point differences remain in the Stanford ring, three-cloud and tungsten-source cases. The 33 cases passed only by the reference remain open. No new physical assumption or experimental score follows from these checks.
