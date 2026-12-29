# Does the known display delay explain the force response?

[Registered comparison](protocol.md) · [Data sheet](data.xml) · [Signed residuals and audit](loopgain.json) · [Hidden path](path.md)

[Susilaradeya, Xu, Hall, Galán, Kai and Jackson, eLife 8:e40145 (2019)](https://elifesciences.org/articles/40145) imposed sinusoidal perturbations while people tracked a moving target by exerting force. Experiment 2 has eight people, five frequencies and two imposed delays. We use its [Figure 2 source data](https://doi.org/10.7554/eLife.40145.012) to test whether a change in timing separates feedback descriptions. The authors' results and illustrative traces were already public. The 200 ms data were withheld from our calibration equations only. We have no fresh human validation set.

## What survived the workbook audit?

The ten rows labelled cursor amplitude, columns D–K, duplicate the ten phase delay rows **in all 80 cells**. Every value is also outside the interval $[|1-F|,1+F]$ for cursor magnitude in the published approximate additive angular-velocity model with normalized perturbation and force amplitude $F$. Values in the hundreds are inconsistent with the scale of [Figure 2E](https://elifesciences.org/articles/40145/figures#fig2). The spreadsheet cannot support our proposed direct ratio comparison. We have withheld it. This finding concerns the source sheet in the archive. It does not establish an error in the original trials or analysis.

For all 30 rows, including the duplicated ones, the cached means agree within $6\times10^{-14}$. Cached errors agree with the population standard deviation divided by $\sqrt8$ within $8\times10^{-15}$. Using the sample standard deviation would increase each nonzero value by $\sqrt{8/7}$. These are checks on workbook arithmetic. The independent experimental uncertainties and raw trajectory covariance are unavailable here.

## How much depends on conventions?

Let $h$ denote a correcting force ratio, so the model cursor signal has ratio $1-h$. Use the zero-delay entry for each subject and frequency to calibrate. An uncorrected feedback gain $g$ gives $h=g/(1+g)$. Replacing $g$ by $zg$, where $z=\exp(-2\pi i f/5)$, gives $zh/[1+(z-1)h]$. A mechanism that compensates the effect of its own movement and preserves its direct filter instead gives $zh$. Add the controls $h$ and zero. These are restricted alternatives. No gain, delay or correction was fitted to the second condition.

We converted the sheet values to $h=\pm F\exp(-2\pi i f\tau)$ with seconds for $\tau$. The two phase interpretations take the displayed values as total delay, or add the imposed delay if they are intrinsic. Residual means predicted minus observed. Take the squared complex magnitude, average over 1–4 Hz per person, then weight people equally.

| Sign | Sheet delay treated as | Compensated | Fixed feedback | Unchanged | Cut | People favoring compensated over fixed |
|---|---|---:|---:|---:|---:|---:|
| + | Total | 0.04451 | 0.40858 | 0.29930 | 0.11061 | 8/8 |
| − | Total | 0.04451 | 1.22212 | 0.29930 | 0.11061 | 8/8 |
| + | Intrinsic | 0.29930 | 0.65593 | 0.26949 | 0.11061 | 7/8 |
| − | Intrinsic | 0.29930 | 1.26757 | 0.26949 | 0.11061 | 7/8 |

The delayed means at 2–5 Hz are 492, 505, 499 and 484 ms, while the illustrated intrinsic delays are near 300 ms. Subtracting 200 ms follows the distinction in Eq. 15. The positive correcting sign in Eq. 23 with total sheet delay gives a cursor dip at 2 Hz after delay and a peak there without delay, as in the plotted panel. Those values were reconstructed from force. They provide no independent cursor check. The 1 Hz delayed entry of 198.62 ms would imply a slightly negative intrinsic delay, and the zero-delay 2 Hz force mean of 0.474 looks smaller than the plotted mean in panel H. We leave both the sign and amplitude convention unresolved. The change of winner against the cut control makes a mechanism claim particularly unsafe.

## Can magnitudes alone settle it?

Let $A=|h|$ and $B=A|z-1|$. Arbitrary phase in the fixed-feedback formula permits magnitudes from $A/(1+B)$ to $A/|1-B|$, with an unbounded upper limit at $B=1$. At 1, 2, 3 and 4 Hz respectively, 1, 0, 0 and 2 out of 8 point estimates fall outside. Crucially, at 5 Hz the delay is one full cycle, so all three connected forecasts coincide and the allowed magnitude is a single point. **All eight** 5 Hz amplitudes differed between conditions, by up to 0.0555. The largest discrepancy from the phase-free interval at 1–4 Hz was only 0.0331 or less. These are descriptive discrepancies without a calibrated error test. The complete [audit](loopgain.json) keeps the person-level log changes, both signed residual components and the null frequency.

To test the feedback law independently we would need the correctly identified cursor amplitudes or the [original time series](https://doi.org/10.5061/dryad.53sq7kn) and their Fourier conventions. The Dryad download required authenticated access during this comparison. Even exact transfer coefficients at five frequencies leave an [unseen path](path.md) possible. The imposed perturbation provides timing information and no certificate of microscopic uncertainty.

## Source and transformation

The [archived workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC6453565.1/elife-40145-fig2-data1.xlsx) has SHA-256 `1bfceb47fe64312106fbc1246c8ada17064f934505e64267a1c5c6256e279e9e`. © 2019 Susilaradeya et al., [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The extract is the first worksheet XML, with carriage returns removed. Header indices 1, 4 and 5 are Cursor Amplitude Response, Force Amplitude Response and Phase Delay (ms) respectively. No demographic data were used. Our additional computations and limitations are our responsibility.
