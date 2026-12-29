# Did a longer-lasting visual change predict a longer report?

[Agency](../README.md) · [C5](../../../repo/publication/diligence/papers/agency.md) · [Original analysis plan](protocol.md) · [Inputs](sources.md) · [Fit](score.py) · [Replay](reproduce_movie.py)

**We tested the prediction on a public archive. It failed to earn support.** The movie comparison was missing from the public selection. It uses the data of [Sherman et al.](https://doi.org/10.1371/journal.pcbi.1010223). This project asks a different question from the original publication and from the later tests of rhythm and order.

## What was fixed?

The [archive audit](trace-plan.md) established the sign convention and the matching of trials. An initial join failed by treating a run label as an array position. The next attempt failed to serialize a counter. The working version matches the ordered design of each block, checks continuity across people and checks the answers against the master table. The signal audit already knew the available pairs and how often the counters disagreed. The original paper's findings were known.

The 28 December 2026 plan specified the following analysis before the recorded response fit. The dated plan and fit history establish the sequence of project artifacts. They cannot establish that nobody had seen the answers. This was a **retrospective** comparison. Neither repeating it nor making the files public creates a fresh sample.

* Take the later minus earlier slider reading in seconds within person, run, true duration and scene category. Keep **1,164 pairs across 40 people**, including 19 ties and the eligible pairs from an interrupted block.
* Train on the other 39 people and discard every training pair sharing a frame with any held clip from the same film. This leaves 401–685 training pairs. Refit the threshold, scaling and slopes for each split.
* In the signed rVO visual signal count upward crossings of the training 75th percentile of **absolute** scan increments. For persistence require at least half the signed displacement from the level just before the crossing to remain in its original direction on both following scans, 0.8 seconds apart. Both counters need the same two following scans.
* Compare the same baseline with and without that one extra count. The baseline uses design, activity proxies, reconstructed visual changes and ordinary crossings. The released increments lack raw pixels, head motion traces and absolute activation. Their proxies cannot rule out these confounds.

## What did the comparison show?

| Prediction | Mean absolute paired error in seconds |
|---|---:|
| Equal reports | 3.50567 |
| Combined baseline | 3.64400 |
| Baseline plus persistence | 3.65237 |

Average within each person first. The gain was **−0.00837 seconds**. The participant bootstrap interval was [−0.02525, +0.00583] seconds. Deleting a participant and refitting the other folds gave a jackknife interval of [−0.04048, +0.02374]. Both 95% intervals include zero. The mean slope was −0.231 seconds per event. Only four of 40 overlapping fits gave a positive slope. Those slopes are dependent. The gain remains **unresolved** under the original decision rule.

On the 54 pairs where the counts disagreed in direction, persistence won 25 and ordinary crossings won 29. The separate artificial target of three seconds per retained event gave positive slopes in every fit. That demonstrates recovery of a strong imposed effect. It supplies no minimum detectable effect for actual reports. Changing the region, direction, threshold or alignment after the fact cannot repair a missed prediction.

## How to reproduce it

From a clean project root with Python, NumPy and SciPy, place the [four OSF files](sources.md) in `foundations/agency/duration/data/` using the local names shown there. Keep both ZIPs intact. Run the following in a reproduction environment. Project runs use the shared scheduler.

~~~sh
python3 -m foundations.agency.duration.reproduce_movie
~~~

The driver verifies the archived input and code digests, runs the original tests and response join, fits all 40 folds and repeats the participant deletion checks. It compares all aggregate fields, including adverse controls, to the [first reduction](movie-aggregate.json). Counts, keys and decisions must match exactly. The absolute tolerance on finite floating-point values is $10^{-10}$. No per-person predictions or deletion replicates are released.

The [new reduction](movie-replay.json) reran the original analysis. Its largest aggregate discrepancy was $8.89\times10^{-16}$ or less, with 12 checks passed and no change of verdict. The [comparison and sensitivity review](../validation/README.md) distinguishes this replay from an independent test. No new sample has been reserved.
