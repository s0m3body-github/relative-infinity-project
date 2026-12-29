# Which results can a person defend?

**29 December 2026. Working review.** Start with [the matched-pair theorem](../../../../cosmology/emergent/clock_review.md). Its scope is fixed. The next decision is whether a specialist can reconstruct the argument and distinguish it from earlier work. No human sign-off or completed novelty audit is claimed.

| Candidate | What the review adds | Disposition |
|---|---|---|
| Extended Clocks | [From the equations to the second branch](../../../../cosmology/emergent/clock_bridge.md), including the explicit solution on the diagonal, static normalization and analytic quotient. [Elementary sign proof](../../../../cosmology/emergent/clock_signs.md). | First choice for independent mathematical review. No extension of scope. |
| [Calibration paper](../../../../synthesis/consolidation/world/relational/observer/calibration/README.md) | [Reconstruction](calibration.md) of all finite phases and 70 nominal minima, two density scales and 496 device conflicts. | Second candidate. Have a reader audit the uniform estimates and the physical access assumptions. |
| [Reversal](../../../../foundations/agency/echo.md) | [Short proof by completing two isometries](literature.md#device-specific-reversal). | Keep as a circuit example pending a closer comparison with dilation reversals. |
| [Delft](../../../../foundations/agency/uncertainty/delft.md) | [Exact agreement with known single-trial information cost](literature.md#measurement-dependence). | A finite-run remark. |
| Subjectivity and the present | [Duration and subjectivity](agency.md) and [the exact four-station signal bound](bancal.md) address different questions. | Research in progress. No consciousness manuscript proposed. |

Read the [prior-art comparisons](literature.md) and use the [unsigned review sheet](signoff.md). The computations were designed within the project. Separate implementations reduce some common errors, and do not supply independent human review.

## Reproduce the checks

Use the repository root with Python 3.12, NumPy, Numba and python-flint. The paper check invokes the issued standard-library scripts as separate processes and can take several minutes. Redirect regenerated output under `build/`. The original packets stay unchanged.

```sh
mkdir -p build
python3 -m unittest repo.publication.diligence.papers.test_review repo.publication.diligence.papers.test_devices
python3 -m repo.publication.diligence.papers.review > build/paper-review.json
python3 -m repo.publication.diligence.papers.devices > build/paper-devices.json
```

Compare [the review ledger](review.json) and [the device checks](devices.json) by field. Require empty flags, all integer counts, all adverse controls and the stated sides of the thresholds. Floating-point last digits may vary. The [polynomial checks](polynomial.py) are exact. [Time integration](mechanics.py) is a numerical cross-check of the original interval work.
