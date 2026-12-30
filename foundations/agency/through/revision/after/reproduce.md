# Reproduce the two actions and the replacement controls

[Overview](README.md) · [Initial plan](plan.md) · [Inputs and assumptions](inventory.json) · [Review results](review.json)

From the repository root use Python 3.12. The two commands use the standard library. The second runs the earlier deadlines and all shared-reader checks as well. It compares with the issued evidence and figure. No PDFs or human trial files are required to replay the transcribed data.

~~~sh
python3 -S -m unittest foundations.agency.through.revision.after.test_exchange foundations.agency.through.revision.after.test_photons foundations.agency.through.revision.after.test_imitate foundations.agency.through.revision.after.test_latch foundations.agency.through.revision.after.test_odds foundations.agency.through.revision.after.test_delivery foundations.agency.through.revision.after.test_review foundations.agency.through.revision.test_delay foundations.agency.through.revision.test_certificate foundations.agency.through.revision.test_sharing
python3 -S -m foundations.agency.through.revision.after.review
~~~

The distributed review passed 38 tests and replayed 470 comparison groups. It recalculated all rows, reviewed the reductions, used the [earlier comparison tolerances](../replay.py), and generated the [diagram](comparison.svg). The independent selection count works in fractions. The [budget and tangent check](review.py) uses 60 significant decimal digits.

| Design | Implementation | Evidence | Groups |
|---|---|---|---:|
| [Conditional quantum limits](plan.md) | [Exchange](exchange.py) | [Record and retained systems](exchange.json) | 101 |
| [Optical selection](photons-plan.md) | [Photons](photons.py) | [Printed observations and figures](photons.json) | 21 |
| [Post hoc alternatives](imitate-plan.md) | [Mixtures](imitate.py) | [Fitted flips and failures](imitate.json) | 21 |
| [Physical mark](latch-plan.md) | [Latch and return](latch.py) | [Strengths and interventions](latch.json) | 101 |
| [Statistical design](odds-plan.md) | [Test factors](odds.py) | [Power and failed expectation](odds.json) | 96 |
| [Addresses](delivery-plan.md) | [Delivery](delivery.py) | [Errors and costs](delivery.json) | 33 |
| [Earlier check](../reproduce.md) | [Matched triples](../certificate.py) and [deadlines](../delay.py) | [Prior results](../delay.json) | 63 and 34 |

The [review](review-plan.md) checks all study-level summaries. The failed expectation in the original power test is recorded in words in place of its machine traceback. The numerical archive is unchanged. Individual programs also run with the same module prefix. The exchange grid contains 101 match laws, each with weights on a hundredth grid plus 1/3. The second grid checks the asymmetric upper bound at 1,001 weights, retaining selected weight blocks and the best point in each block. The test design checks 251 allowances on each of 96 configurations. The figure uses the printed uncertainties for both axes, with no interpolation of the optical observations.

## Returning to the sources

For an independent transcription, download the source PDFs into a scratch directory with the filenames below. The [digests](pdfs.sha256) identify the exact copies. Check with `sha256sum -c` and the path to that file while in the download directory.

* [1611.02430.pdf](https://arxiv.org/pdf/1611.02430v1) — equations 6–7 and page 4, both sets of repeated trials.
* [hu.pdf](https://inspirehep.net/files/5e4ad93cb4a93d7fd216089614ad1971) — pages 3 and 4, especially the timing comment and Fig. 4.
* [1912.02979.pdf](https://arxiv.org/pdf/1912.02979v2) — equations 1–4, page 4 and Fig. 4 on page 5.
* [2212.03815.pdf](https://arxiv.org/pdf/2212.03815v1) — the three cases on page 2 and the case mixtures on page 4.

Compare the seven printed rows to [photons.csv](photons.csv). To check [figure.csv](figure.csv), extract both source views with Poppler.

~~~sh
pdftocairo -f 4 -l 4 -svg hu.pdf hu.svg
pdfimages -f 5 -l 5 -png 1912.02979.pdf feng
~~~

Read Hu's red and blue horizontal error-cap origins in the transformed page coordinates. The 1.5 and 2.5 tick ordinates are 441.290224 and 353.642826. Check horizontal positions against the 0 and 30 marks at 89.123606 and 260.596058. In Feng use the 2109 by 1361 main plot, blue followed by red, with pixel rows 1233 and 501 at scores zero and two. The horizontal endpoints are about 140 and 1924. The inset is a second view of the same observations. The [allowances](photons-plan.md) cover transcription sensitivity by moving both ticks and both caps. Use the printed errors when available. The [duplicate check](photons.py) compares central values under rounding, without requiring identical plotted error widths.
