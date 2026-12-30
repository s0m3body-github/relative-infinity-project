# Reproduce the comparison

[Overview](README.md) · [Inventory](inventory.json) · [Initial plan](plan.md) · [Third rival](plane-plan.md) · [Continuous check](box-plan.md) · [Review plan](review-plan.md)

Use Python 3.12 and the standard library from the repository root. The [previous test list](../reproduce.md) remains part of the review. The second command below regenerates the comparisons and checks both issued figures. The source PDF is unnecessary for execution.

~~~sh
python3 -S -m unittest foundations.agency.through.revision.after.joint.test_circle foundations.agency.through.revision.after.joint.test_cells foundations.agency.through.revision.after.joint.test_plane foundations.agency.through.revision.after.joint.test_optics foundations.agency.through.revision.after.joint.test_source foundations.agency.through.revision.after.joint.test_box foundations.agency.through.revision.after.joint.test_review
python3 -S -m foundations.agency.through.revision.after.joint.review
~~~

| Check | Implementation | Evidence | Groups |
|---|---|---|---:|
| Supporting planes and adverse writer | [Circle](circle.py) | [Grid](circle.json) | 101 |
| 64 cells, three loss models, both replacements | [Devices](cells.py) | [Residuals](cells.json) | 102 |
| Extra writer and timing stress | [Plane](plane.py) | [Contacts](plane.json) | 102 |
| Published observations | [Filters](optics.py) | [Signed errors](optics.json) | 128 |
| Independent of the input state | [Constraints](source.py) | [Weights](source.json) | 129 |
| Calibration ranges | [Subdivision](box.py) | [Worst regions](box.json) | 128 |
| Original comparisons including power failure | [Earlier review](../review.py) | [Earlier results](../review.json) | 470 |

The [combined replay](review.py) passed 58 tests across both suites and 1,160 comparison groups. It uses the [existing numerical tolerances](../../replay.py), [prior three-arm rule](../odds.py), [chart source](chart.py) and [reviewed results](review.json). The independent amplitude reconstruction on nine product inputs disagrees with the pulled-back observables by at most $6.67\times10^{-16}$. The exact bound for the rounded score uses rational comparisons. The visibility grids and continuous optical checks use floating point. The optical coefficients can be tested independently of the optimizer by adding the rows using the stored nonnegative weights. The adaptive search regenerates each region and retains the worst certificate per initial tile.

[Foletto et al., arXiv:1906.07412v2](https://arxiv.org/pdf/1906.07412v2#page=7) supplies the [observations and settings](foletto.csv). SHA-256 of the inspected PDF is `ce6191db56f796480e54718b590b12ec0cf1ebce4ffae5b30e874c82fc314273`. The earlier optical figures and seven pairs are documented [separately](../photons.md). No unseen counts are inferred.
