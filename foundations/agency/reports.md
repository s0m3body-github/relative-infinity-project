# What can a single threshold explain about reports during sedation?

[Study](README.md) · [Retrospective protocol](report-protocol.md) · [Transcribed points](reports.json) · [Checker](reports.py) · [Bounds](thresholds.json)

## Two different comparisons

[Sarasso et al. (2015)](https://doi.org/10.1016/j.cub.2015.10.014) reported the original perturbational complexity index (PCI) in unresponsive participants. Mean and observed ranges were .24 [.20, .30] with propofol, .17 [.08, .24] with xenon and .44 [.35, .55] with ketamine. The last range lies .05 above the larger of the other maxima. Participants in the ketamine group reported experiences on recovery. These are across-drug observations with different possible effects on report and recall. The gap is descriptive.

[Bajwa et al. (2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC12460656/) instead obtained repeated awakenings during propofol sedation in 20 participants. Of 52 awakenings, 24 indicated experience, five indicated none and 23 provided no information. Retain that last category. Several recordings were unusable for the evoked measure. A participant can contribute multiple awakenings.

The authors report a drop in mean state-transition perturbational complexity (PCI$^{st}$) from 53.574 awake to 22.135 during sedation and in single-channel Lempel–Ziv complexity (LZc) from .309 eyes closed to .274. Within sedation they found no significant effect of experience classification in their models ($p=.590$ and $.489$ respectively). Small unequal groups, uninformative reports, recording quality and the delay to awakening limit interpretation. These scales do not share the original PCI calibration.

## A narrower test that can fail

Can **any** one common scalar threshold of either orientation classify the plotted, informative reports perfectly? We checked selected unambiguous dots in [Figure 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12460656.1/41598_2025_12695_Fig2_HTML.jpg). The coordinate transcription is adapted from Bajwa et al., [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The input file includes the source image hash, axes, top-left convention, panel and point coordinates. We selected separated points in both tails after seeing the figure. This is a counterexample search. No independent sampling or estimated classifier accuracy follows.

A higher score is a smaller image row. Suppose a positive report must have a higher score. A positive point at least twice the allowed row error below a negative one cannot satisfy the ordering, even after moving both favourably. Equality leaves a tie which a deterministic threshold must classify identically. Reverse the order for the other orientation. Disjoint inverted pairs require distinct errors. A separate enumeration places every point as favourably as allowed and scans the possible endpoints and gaps. Its best error counts equal the disjoint-pair bounds for each direction.

| Independent row uncertainty | PCI$^{st}$, 3 negative and 6 positive dots | LZc, 5 negative and 10 positive dots |
|---|---:|---:|
| ±3 pixels | 3 errors minimum | 5 errors minimum |
| ±5 pixels | 3 | 5 |
| ±32 pixels, deliberately loose | 2 | 3 |

The first run counted strict inversions alone. At 32 pixels the intervals around rows 204 and 268 just touch, so the two checks disagreed and the job halted. We kept [the failure](issued/pcist-32.txt), included forced ties and verified the strict and touching examples separately. Reading tolerances are sensitivity choices, independent of biological variability and uncertainty about the reports.

A contradiction on a subset rules out a perfect common threshold on the full plotted sample under these reading assumptions. It leaves continuous associations, multiple features, person-specific thresholds and imperfect prediction open. This uses published reductions. We did not reprocess EEG, infer a state for a participant, equate a missing report with absence of experience or calibrate quantum dynamics from these observations. A future empirical test should fix preprocessing and classification in advance, withhold participants rather than individual awakenings, and keep drug, recall and responsiveness controls.
