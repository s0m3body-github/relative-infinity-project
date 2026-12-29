# Which duration survives until the question?

**Follow-up with individual press times.** [Moving one tone](../sequence/README.md) tests how much timing information reaches a delayed whole-sequence report when the listener can also remember every previous trial. The single-interval request below remains open.

**The requested interval changes the answer even when total time stays fixed.** In a published graph, long–short sequences produced an estimated 0.80 s longer response than short–long sequences when the first interval was requested. When the second was requested, the difference reversed to about 0.75 s in the other direction.

There is a simple explanation. **One bit saying “long first” or “short first” is enough to identify either target.** The experiment does not require the listener to retain two independently varying durations. A [four-interval test](experiment.md) removes this shortcut and makes a quantitative prediction.

[Plan before numerical extraction](https://github.com/s0m3body-github/relative-infinity-project/commit/97d54a115d048c5382e70606c0a6da640f04e6ed) · [Graph readings](panel.json) · [Conditional memory bounds](bounds.md) · [Calculations](results.json) · [Dependencies](inventory.json)

## The late question

Our [previous analysis](../two_reports/README.md) proposed waiting until both responses were complete before asking a participant to estimate just one of the two response times. [Shen, Herbst & van Wassenhove, Experiment 2](https://doi.org/10.31234/osf.io/aexku_v2) used the same idea for **auditory intervals**. It leaves the experiment on the duration of a person's own decisions open.

In their November 2026 preprint, three tones delimited two intervals, 1.04 and 2.08 seconds in either order. The total was always 3.12 seconds. In the late condition another 3.12 seconds elapsed before the cue requested interval one, interval two or the whole sequence. The listener reproduced time by pressing a key. We read the single-item series of Figure 4a and converted the plotted ratio of reproduction to target back into seconds. The question and order define four distinct groups of trials.

| Late request | Short then long | Long then short | Long–short minus short–long |
|---|---:|---:|---:|
| First interval | 1.14 s | 1.94 s | +0.80 s |
| Second interval | 1.82 s | 1.07 s | −0.75 s |

**The evidence is limited to a graph.** We saw the published qualitative findings before specifying the numerical audit. The [preprint record](https://api.osf.io/v2/preprints/aexku_v2/) promises a later data link. We had no trial file to verify cue independence, reconstruct exclusions, pair participants, or estimate sampling uncertainty. We interpret the large connected points as group means. The paper describes 32 participants after one noncompletion and later reports a participant exclusion. We do not infer an exact analyzed count from those passages. The authors also removed about 3.19% of trials per person on average for possible misrecall, using a target-dependent rule.

## Three explanations

1. **Keep the total or count the tones.** At a given cue these are identical in the two orders. With identical other inputs and no differential selection the expected contrasts are both zero. Even fitting the best common mean by squared error, separately at each position, leaves errors of ±0.40 and ±0.37 seconds across orders.
2. **Keep one order bit and learn the two templates.** Return 1.04 or 2.08 seconds according to the bit and the cue. Prediction minus plotted mean in the table's column order is −0.10 and +0.14 s for the first request, +0.26 and −0.03 s for the second. This mechanism gets the reversal and misses the size.
3. **Allow a separate output for each bit and cue.** Four fitted values reproduce all four means exactly. The same order bit suffices. This fit cannot distinguish a learned response table from access to two time traces. A [calculation with selective omissions](bounds.md) shows which stronger assumptions could put a number on how different the retained states must be.

The observation challenges a total-only account of the selected means under matched conditions. Selection, other records and differences between participants matter. This comparison does not establish a neural clock, elementary subjectivity or quantum indeterminacy.

## Could the reversal come from reading the graph?

The short and long panels use different vertical scales. We recovered their tick rows independently from the native color and opacity planes. Interpolating through the outer labels predicts all intermediate tick values within 0.001 ratio units. The dashed lines read about 1.020 and 0.992. We used the tick labels for calibration. The [reader](panel.py) follows the colored lines between the large symbols and extrapolates to the center of each item position. All nine combinations of three color rules and three margins were accepted.

| Check | First request, long target minus short | Second request, long target minus short |
|---|---:|---:|
| Nine readings, late single item | 0.796–0.800 s | 0.747–0.751 s |
| Wide visual rectangles, including both traces | 0.537–1.048 s | 0.509–1.024 s |
| Double rectangle half-widths and tick uncertainty | 0.282–1.304 s | 0.251–1.284 s |
| Early single item | 0.842 s | 0.923 s |
| Whole sequence, early | 0.803 s | 0.888 s |
| Whole sequence, late | 0.780 s | 0.842 s |
| Late single item from fixed effects of Tables S11–S12 | 0.857 s | 0.775 s |

The second column of contrasts now puts the long target first, reversing the sequence subtraction in the second row of the previous table. The rectangles test sensitivity to reading the image. **They are not confidence intervals.** The model comparison assumes the stated log link, first-position, early and single-item references, and a zero participant random intercept. For position $j=0,1$ the corresponding late predictions are $1.04\exp(0.051-0.044j)$ and $2.08\exp(-0.057-0.007+(0.033-0.101)j)$. These fitted values need not equal group means. They use the same participants.

## What would make the next test harder?

The [proposed design](experiment.md) has four possible sequences. Every sequence lasts 3.12 seconds and every interval is longer than its predecessor. Two independent timing choices change the correct answer. A listener with only two distinguishable states carrying information about the current sequence can answer at most 75% correctly in expectation under the specified controls. A conventional four-state record suffices for perfect accuracy. This is a proposed test of a memory restriction. There are no human outcomes for it.

## Reproduce the checks

Use Poppler `pdfimages` (checked with 24.02.0), Python 3.12, NumPy and SciPy from the project root. [Source locations and digests](sources.json) identify the exact preprint and the two extracted image planes. The public files contain no copy of the preprint.

```sh
mkdir -p build/cue
curl -fLsS https://osf.io/download/6b042afe4407d3a19ac771a1/ -o build/cue/temporal.pdf
echo 'fccdc37d1ef5b0c6d3118aba3d49d30e7bc093099eee2c2397336121f9cb465b  build/cue/temporal.pdf' | sha256sum --check
pdfimages -f 23 -l 23 build/cue/temporal.pdf build/cue/fig4
python3 -m unittest foundations.agency.duration.after_cue.test_panel foundations.agency.duration.after_cue.test_memory foundations.agency.duration.after_cue.test_design
python3 -m foundations.agency.duration.after_cue.panel build/cue
python3 -m foundations.agency.duration.after_cue.score
```

Compare the last two outputs to [panel.json](panel.json) and [results.json](results.json), respectively, with an absolute tolerance of $10^{-8}$ on identical input planes. The last command reads the issued `panel.json`. The clean publication replay also substituted the reconstructed panel. If the decoded images differ between Poppler versions, compare the image hashes before interpreting a changed trace.
