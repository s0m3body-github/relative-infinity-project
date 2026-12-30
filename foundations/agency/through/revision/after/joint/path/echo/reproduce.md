# Reproducing the return study

[Summary](README.md) · [Earlier review](../reproduce.md) · [Dependencies](inventory.json) · [Combined results](review.json)

From the repository root, use Python 3.12 and the standard library. The earlier [tests](../reproduce.md) and their predecessors remain part of the full comparison. The following commands run the added tests and recompute the new and preceding studies. No optical PDF is required for replay. The transcribed data and source information are included.

~~~sh
python3 -S -m unittest foundations.agency.through.revision.after.joint.path.echo.test_carriers foundations.agency.through.revision.after.joint.path.echo.test_field foundations.agency.through.revision.after.joint.path.echo.test_labels foundations.agency.through.revision.after.joint.path.echo.test_survey foundations.agency.through.revision.after.joint.path.echo.test_phase foundations.agency.through.revision.after.joint.path.echo.test_certificate foundations.agency.through.revision.after.joint.path.echo.test_receiver foundations.agency.through.revision.after.joint.path.echo.test_energy foundations.agency.through.revision.after.joint.path.echo.test_review
python3 -S -m foundations.agency.through.revision.after.joint.path.echo.review
~~~

The [combined replay](review.py) checked 2,654 groups including the previous 1,855. The linked test suites passed 110 tests. They preserve the original failed inequality, the earlier measurement discrepancies and the distinction between an independent probe and a separable marginal. The numerical comparisons use the [existing tolerances](../../../../replay.py). Charts are compared as text. The [selected budgets](review.json) recompute the four contributions from signed outcome probabilities and shared calibration, then repeat the launch calculation using decimal logarithms.

| Question | Plan | Code | Evidence | Groups |
|---|---|---|---|---:|
| One bit or repeated gate | [Plan](plan.md) | [Probes](carriers.py) | [Tables](carriers.json) | 102 |
| Which binary reports work? | [Plan](labels-plan.md) | [Labels](labels.py) | [Partitions](labels.json) | 128 |
| Independent coherent pulses | [Plan](field-plan.md) | [Returns](field.py) | [Sectors](field.json) | 101 |
| Finite common reference | [Plan](phase-plan.md) | [Phase](phase.py) | [Total photons](phase.json) | 101 |
| Trade between loss and noise | [Plan](score-plan.md) | [Survey](survey.py) | [Grid](survey.json) | 102 |
| Enclose the chosen designs | [Plan](certificate-plan.md) | [Intervals](certificate.py) | [Bounds](certificate.json) | 128 |
| Uniform optical limit | [Plan](energy-plan.md) | [Channels](energy.py) | [Memory controls](energy.json) | 101 |
| Published phase summaries | [Plan](receiver-plan.md) | [Receiver](receiver.py) | [Comparisons](receiver.json) | 36 |

In the survey the index is $100d/c$ on the plain coefficients, with 101 reserved for the earlier matched coefficients. The keys specify type of return, mean occupation and transmission. Source and robust entries give launches then stages for distant noise and noisy reports respectively. The trade entries append the background and noisy-report costs to the distant count and stages. The aggregate appends the design index. In the enclosure file the key gives type, design, mean and stages, or the special exchange-only distance case. Cost triples use distant noise, background and two noisy reports in that order. A null count marks a missing sufficient gap.

## Attempts retained

The first optical calculation required the change across a 32, 64 and 128 node angular comparison to stay below $10^{-9}$, using eight times the node count for a midpoint posterior integral. The largest change between 32 and 128 was $4.824\times10^{-6}$. Increasing the finest count to 256 left $2.413\times10^{-7}$ between 128 and 256. The [review](review-plan.md) regenerates both failures and checks that every integer decision was stable. Gaussian panels in both integrals met the original tolerance. The [phase report](optics.md) preserves the less accurate large-sample width comparison separately.

The first complete review referenced a nonexistent survey plan filename and stopped before the tests. The corrected input list points to [the issued score plan](score-plan.md). The [plot](comparison.svg) is generated from the returned evidence by [chart.py](chart.py). The review checks this plot and all earlier charts against their archives.
