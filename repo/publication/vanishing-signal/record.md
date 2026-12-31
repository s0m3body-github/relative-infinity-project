# The Vanishing Signal · Evidence and reproduction

[Illustrated article](README.md) · [PDF](The-Vanishing-Signal.pdf) · [Download the reader kit](https://github.com/s0m3body-github/relative-infinity-project/releases/download/v2026.12.31/The-Vanishing-Signal.zip) · [Offline experiment](https://github.com/s0m3body-github/relative-infinity-project/releases/download/v2026.12.31/Keep-the-Signal.html) · [Illustrations](https://github.com/s0m3body-github/relative-infinity-project/releases/download/v2026.12.31/The-Vanishing-Signal-Graphics.zip)

The article connects two results from 25 December 2026. A mathematical argument identifies a loss of predictive power in one observation channel. A numerical experiment changes which records a physical reader can reach. The display, figures and checks in this edition draw on the original evidence. The article adds no laboratory or astronomical comparison.

## Reproduce the article

From the repository root or the top of the extracted reader kit, run the following with Python 3.10 or later. These steps use the standard library and work offline.

```sh
python3 -I -S repo/publication/vanishing-signal/verify.py
python3 -I -S repo/publication/vanishing-signal/figures.py --out build/vanishing-signal
```

[The verifier](verify.py) reconstructs the catalogue, predictive state count, all 352 exit branches for the three samples and 21 pairs of rounded velocity readings per trial. It evaluates the strict launch condition and reads the terminal velocities in the saved integrations. It compares the result and seven source digests with the data embedded in [the HTML file](Keep-the-Signal.html). The expected output is

```text
353 gains, 352 common exits, two probes sampled at 21 times.
Required: 11 01 00
After pickup: 11 01 00
Before pickup: 11 11 11
Verified 24 interventions, 96 corners, 102 initial rejections and the reset failure.
```

[The figure script](figures.py) reads the verified HTML data and writes four SVGs. With Node.js installed, `node repo/publication/vanishing-signal/check-exhibit.cjs` exercises the handlers on a minimal document, including 18 blind choices. For the article PDF, run `typst compile repo/publication/vanishing-signal/paper.typ build/vanishing-signal.pdf` after creating `build/`. The edition uses Typst 0.14.2, Libertinus Serif and DejaVu Sans. PDF metadata may vary.

For the longer finite checks run the original programs. The [manuscript guide](../../../synthesis/consolidation/world/relational/observer/calibration/README.md) explains the output, including failed guarantees. Reintegrating the physical apparatus requires the [full project and original run instructions](../../../synthesis/consolidation/world/relational/observer/snapshot-runs.md).

```sh
python3 -I -S synthesis/consolidation/world/relational/observer/calibration/check_snapshot.py
python3 -I -S synthesis/consolidation/world/relational/observer/calibration/check.py
```

## What the camera may see

The observer receives one simultaneous vector of probe velocities at a known laboratory time. It has no access to the sampled gain, driver positions, event record, preparation label or probe positions. The bank has an independent clock and correlated driver placement. The setting is fixed throughout a trial. A decoder for a known bank may be designed for that instrument.

* **Catalogue.** Order the gains $w$ for which $w/18=p/q$ in lowest terms, $0.99\leq w\leq1.01$ and $q\leq1024$. Ranks start at 0. A common sample $s$ at all stations satisfies $|s-w|\leq\delta$, where $\delta=9/1999838$ is one quarter of the smallest gain gap.
* **Instrument.** Number the 352 midpoints from 1. Shift 173 down and 174 up by five millionths of unit gain each. Keep this instrument unchanged. All velocity errors may vary independently over the closed interval $[-0.1,0.1]$. A strict separation above 0.2 on one coordinate suffices.
* **Displayed trials.** Use ranks 172, 173 and 174, with samples $w+\delta$, $w$ and $w-\delta$ respectively. The display shows the calculated values before read error. The minimum guaranteed adjacent separations on assigned probes exceed 0.26227 at 10 and 0.20245 at 12. Identical exit branches give exact equality across the three trials at 14 and 20. Rounded values alone could never prove this.
* **Future question.** A real pair begins at −2°. Each write adds $10w$ degrees. At stop $n$ the launch bit is one exactly when the shorter circular distance between $20nw$ and 4, in degrees, is strictly below 10.41074°. The two selected stops avoid the boundary throughout the paper's stated interval. The paired questions were chosen to distinguish these histories.

[Mathematical paper](../../../synthesis/consolidation/world/relational/observer/calibration/waiting.pdf) · [Supplement](../../../synthesis/consolidation/world/relational/observer/calibration/snapshot.pdf) · [Proof and tables](../../../synthesis/consolidation/world/relational/observer/calibration/snapshot.md) · [Paper checker](../../../synthesis/consolidation/world/relational/observer/calibration/check.py) · [Supplement checker](../../../synthesis/consolidation/world/relational/observer/calibration/check_snapshot.py) · [Snapshot report](../../../synthesis/consolidation/world/relational/observer/observer-snapshot.json)

## Which memory are we counting?

| Task | Resource | Result under the stated assumptions |
|---|---|---|
| Save part of the time-10 reading for a known bank, then consult the time-14 or time-20 panel | Distinct retained alternatives | Three, attained by rank modulo three. Two fixed bits suffice. |
| Answer any stop from 0 to 3,072 after calibration, without a free counter or another look | States in a deterministic predictor | 241,169 states, requiring 18 fixed bits. These states include the progress of the writes. |
| Identify a device before any trial, for the time-12 survey in the supplement | Permanent labels | 32 labels, requiring five bits. The 496 pairs of devices each need distinct labels. |
| Deliver the two answers for A, B and C | Physical recorder | Two continuous mode pairs, preselected contacts, cuts and phases. No minimum hardware claim. |

A different resource is a one-use message from someone who knows the true gain. Entries below count the minimum number of possible symbols. One symbol means no additional information. Undisclosed devices have threshold offsets within five parts per million of unit gain.

| Data given to the decoder | 10 | 12 | 14 | 20 |
|---|---:|---:|---:|---:|
| One snapshot, example bank known | 1 | 1 | 3 | 3 |
| One snapshot, worst known bank | 1 | 1 | 3 | 3 |
| One snapshot, bank undisclosed | 2 | 2 | 3 | 3 |
| Retained history, worst known bank | 1 | 1 | 1 | 1 |
| Retained history, bank undisclosed | 2 | 2 | 2 | 2 |

The five-bit survey allows errors up to 2.5 ppm at stations 172, 173, 174, 177 and 178 and independent timing errors up to 0.002. At 4 ppm an adverse pair can give the same survey. The [separate project reconstruction](../diligence/papers/calibration.md) checks both the finite counts and the calibration assumptions. The continuous arguments remain open to [specialist review](../../../synthesis/consolidation/world/relational/observer/calibration/review.md).

## What the courier may touch

The [recorder model](../../../synthesis/consolidation/world/relational/observer/snapshot-physical.md) uses 711 translating bodies and two internal clock coordinates in the full run. Each selected probe averages velocity over a window with half-width 1/16 around 10. With real, aligned modes, the sign of $\sin(3(c-\bar v))$ records which side of the cut the velocity lies on in these trials. The cuts are 0.545 and 0.260. The courier can collect only these local marks. The two targets already correspond to the two chosen stops.

Read both terminal velocities at 56 and 64. A velocity near −1 means move and a velocity near 0 means stay. In the [separation report](../../../synthesis/consolidation/world/relational/observer/observer-separation.json), use `actual`. The field `word` is the proposed answer. The 24 integrations cover three histories, two apparatus sizes, two export timings and two resolutions. Holding the trial fixed, the largest fine-resolution change in the checked positions at 14 and 32 is below $1.02\times10^{-9}$. This bound compares two numerical runs.

| Intervention | A | B | C |
|---|:---:|:---:|:---:|
| Required answers | 11 | 01 | 00 |
| First writer placement, all stations | 00 | 00 | 00 |
| Corrected placement, export after pickup | 11 | 01 | 00 |
| Exchange records before pickup | 11 | 11 | 11 |
| Reverse the port convention | 00 | 10 | 11 |
| Disable recording | 11 | 11 | 11 |
| Centre the recording at 9 | 11 | 10 | 00 |
| Centre it at 11 | 11 | 01 | 00 |
| Centre it at 16 | 01 | 01 | 01 |

The [first writer](../../../synthesis/consolidation/world/relational/observer/observer-capture.json) started at −14 at time −10. It reached the probes at +4 and the study rejected 102 cases. The [corrected writer](../../../synthesis/consolidation/world/relational/observer/observer-transfer.json) started at −4. Half of the rotation had occurred by −6 and all of it by −5. The corrected apparatus passed 96 two-station corner cases. A phase shift of +0.001 radians in B preserved both answers while the probe reset error reached 0.003214. The corresponding aligned errors stayed below $1.8\times10^{-10}$.

The [separation protocol](../../../synthesis/consolidation/world/relational/observer/separation-protocol.md) specifies the comparison before the early exchange. The [chronology and reproduction record](../../../synthesis/consolidation/world/relational/observer/snapshot-runs.md) shows when the supplied answers, failed preparation and revised protocols were known. The original cases and their histories remain available. Neither the passive proof nor the numerical delivery experiment establishes that information has disappeared from the complete state.

[Observer design](../../../simulator/observation.md) · [Related literature](../diligence/papers/literature.md#calibration) · [Contributions](README.md#how-we-worked-with-ai) · [Return to the article](README.md)
