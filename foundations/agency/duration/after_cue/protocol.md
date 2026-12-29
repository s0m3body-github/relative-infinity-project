# Can the listener retrieve a duration when the question comes later?

29 December 2026. **Retrospective figure audit and model comparison.** We proposed a late request in the [earlier study](../two_reports/README.md#what-should-change-in-the-next-experiment). We have now read the methods, seen the figures and know the qualitative results of [Shen, Herbst & van Wassenhove, version 2](https://doi.org/10.31234/osf.io/aexku_v2). This plan fixes how to read their graph and score alternatives before running our numerical comparison. It is not a preregistration of a human experiment.

## Contrast

In Experiment 2 the sounds mark either short then long (SL) or long then short (LS). Both sequences contain 1.04 and 2.08 seconds. After a further 3.12 seconds, the late cue requests the first interval, second interval or whole sequence. The observable is elapsed time between key presses. These are imposed auditory intervals. Our earlier question concerned the duration of a person's own decisions.

Use the light single-item means in Figure 4a on page 23, taking the plotted points as estimates of group averages after the authors' exclusions. Convert relative reproductions to seconds by multiplying by the **target** in each cell. The first request should give $D_1=Y_{LS,1}-Y_{SL,1}>0$ and the second $D_2=Y_{SL,2}-Y_{LS,2}>0$. Keep each sign, even if the average passes. The late-cue contrast is primary. Repeat for the early cue and the dark full-sequence series. Do not equate reports made in different trials with two measurements on one trial.

An observer retaining only the total, number of tones or unordered durations has identical inputs at retrieval across SL and LS at a given cue. Its unselected mean differences vanish. An order bit plus two known duration templates suffices to select the correct target. Give the exact template errors. Separately allow the decoder to fit the four means to show what the data leave undetermined. This second decoder has no predictive credit.

## Read the graph twice

Use `pdfimages` on page 23 of the [deposited PDF](https://osf.io/download/6b042afe4407d3a19ac771a1/), SHA-256 `fccdc37d1ef5b0c6d3118aba3d49d30e7bc093099eee2c2397336121f9cb465b`. Keep the 1379 by 1493 native color and opacity planes. Calibrate each panel against its own labeled vertical ticks. The ordinate ranges and slopes differ. Check the dashed references separately. Locate each pink and dark line between markers, extrapolate to their x centers and repeat after varying the accepted colors and fit window. Compare against conservative rectangles around the visible endpoints, in zero-based row numbers increasing downwards.

| Panel | First item | Second item |
|---|---:|---:|
| Short, early | 392–461 | 402–476 |
| Short, late | 382–460 | 405–478 |
| Long, early | 260–339 | 237–333 |
| Long, late | 258–350 | 286–385 |

The rectangles deliberately include both traces. Vary calibration endpoints by three pixels either way, check intermediate labels, and double both rectangle half-widths and calibration uncertainty. Require both late-cue differences to stay positive over the original rectangles and all accepted color reads. Check the sign against the preprint's separate model tables S11 and S12, explicitly conditional on the stated coding and log link. **Pixel ranges do not quantify sampling uncertainty.** The [preprint metadata](https://api.osf.io/v2/preprints/aexku_v2/) provides no trial deposit. Do not infer individual accuracy, significance, or a new estimate of a population effect.

## How much information could suffice?

Use a bounded reproduction window $[0,U]$ as a hypothetical assumption. Vary $U$ over 2.08, 3.12, 4.16 and 6.24 seconds and consider removal of the bound. Calculate the smallest total variation distance between the two pre-cue state distributions compatible with the four means. Supply attaining examples, check by linear programming, and show how the answer changes if the analyst may selectively remove a fraction of responses per cell. Include zero, 3.19%, 10%, 20% and the critical fraction. The paper's 3.19% is an average. It supplies **no** common cell cap. A bound on selected group means requires assumptions about equal weighting, cue independence and what else can reach the subject. Make them explicit.

## A sharper experiment

Keep four intervals strictly increasing and the total at 3.12 s. Add or subtract 80 ms at the two independent positions 1 and 3 of (360, 640, 920, 1200) ms and compensate at the following position in each pair. Ask for one uniformly random position after retention. Score the side of its fixed midpoint, with ties and missing responses wrong. Enumerate the best classical success with one through four distinguishable retained states. Check predictable requests, additional records, missing trials, biased requests, timing errors and a finite rejection threshold. The [random access code](https://arxiv.org/abs/0810.2937) is a known memory test. Its application here is a prediction conditional on a specified memory limit. There are no human outcomes for this design.
