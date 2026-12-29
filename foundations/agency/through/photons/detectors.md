# Two physical readouts and the limits of comparing them

[Study](README.md) · [Retinal scores](lightgate.json) · [Epoch and calibration controls](lightunits.json) · [Single-flash test](lightsingle.json) · [Electronic sweep](lightpixels.json)

## Does a retinal spike record require the light?

The [primate retina archive](https://doi.org/10.6084/m9.figshare.25737099.v1) permits a direct gate test. Use every archived ON and OFF parasol file. In each, compare the lowest eligible intensity to each higher one. The gate reports whether at least one spike occurred in $[50,350)$ ms relative to onset. The negative control uses $[-350,-50)$ ms. Keep levels with at least 20 epochs. For the newer format use the [authors' conversion](https://doi.org/10.5281/zenodo.10459936), and remove epochs with total spikes above that level's mean plus 40. Recheck the comparison without this response-dependent exclusion. This thresholded binary detector discards spike number, latency and shape. It differs from the original publication's decision rule.

For each pair let $a,b$ be the spike-presence probabilities at higher and lower intensities. Construct an ideal observer from two independent draws. For ON, select the active interval and use a stored fair coin for ties. For OFF, select the quiet one. The side-balanced accuracy is $(1+a-b)/2$ for ON and $(1+b-a)/2$ for OFF. Reversing the rule flips the sign and an equal-level comparison gives one-half. The archive supplies spikes. It contains no trials of this constructed observer.

The [primary comparison](follow.md) used 65 files and 23,455 eligible epochs after removal of 21 suspect epochs and five ineligible levels. The nonzero counts below require a simultaneous lower limit on the directional probability difference over 768 comparisons, with independent epochs within each compared level. Pairs share baselines. Union bounds allow dependence across comparisons. The assumption about epochs is particularly fragile after outcome-dependent trimming.

| Cell and period | Pairs | More spikes present | Fewer spikes present | Passed in predicted direction | Passed in reverse |
|---|---:|---:|---:|---:|---:|
| ON before | 311 | 95 | 159 | 0 | 0 |
| ON after | 311 | 302 | 4 | 175 | 0 |
| OFF before | 73 | 15 | 8 | 0 | 0 |
| OFF after | 73 | 3 | 43 | 0 | 0 |

The remaining pairs tied. A window that often contains at least one spike already can hide a strong decrease in number. This test cannot exclude OFF pathway contributions. The 175 crossings remained with all 23,476 eligible epochs retained. They count contrasts, with repeated use of cells.

## A discrepancy in the units

The legacy files supply a rate per rod. Multiply by stimulus duration and collecting area 1.4 in the published units. The newer format times are in 0.1 ms ticks from 500 ms before the stimulus. Direct integer-window comparisons reproduce the converted ones. All 17 newer files use the low scale of the authors' converter, with minimum intensity below 0.01. Here the archive's README gives a rate per rod per second. The released extraction code applies the collecting area directly, as for an amount per flash. The [alternative analysis](units.md) multiplies the input by 0.020, leaving the measured spike records unchanged.

With uniform illumination across the 560 μm disk and a nominal density of 110,000 rods per square millimeter, the full area covers about 27,093 rods. The alternative sensitivity scale of 6,881 effective rods uses the authors' radial Gaussian prescription. A ring sum and the integral through five standard deviations differed by $4.17\times10^{-6}$ in relative terms. The latter is a weighted response scale. Treating it as a count of independent events is an extra modeling assumption.

**One flash supplies a stronger test than two.** For Poisson means $a>b>0$, the maximum change in any single binary event probability with a fixed detector is

$$
V_1=\Pr_a(N\ge k)-\Pr_b(N\ge k),\qquad
k=\lceil (a-b)/\ln(a/b)\rceil .
$$

This follows by including exactly the counts whose first probability exceeds the second, with ties immaterial. At $b=0$ use $1-e^{-a}$. The allowed two-interval variation $V_2$ can only be larger since a device can discard one reading. Check the single-cell change against $V_1$ directly. Independently recompute $V_2$ from the count-difference CDF. Across all 768 comparisons the [corrected finite-support check](lightsupport.json) found 15 raw contrasts above the primary full-disk $V_2$ and 16 above the weighted ceiling. Neither count remained positive after carrying the sampling limits. See the [earlier numerical discrepancy](runs.md#retained-failures-and-authoritative-comparisons).

| Calibration | Full disk, $V_2$ | Full disk, $V_1$ | Weighted, $V_2$ | Weighted, $V_1$ |
|---|---:|---:|---:|---:|
| As implemented in the released code | 0 | 0 | 0 | 0 |
| As rates per second | 2 | 3 | 40 | 41 |

Entries are counts of lower limits exceeding a ceiling. Both rows are unchanged by keeping all epochs. In a revealing case the firing fractions were 8/100 and 130/150. The lower limit is 0.493229. Under the per-second reading the expected full-disk counts are 0.109239 and 0.873915. The two-flash ceiling 0.498810 permits this, while the single-flash ceiling 0.479201 excludes it. The largest single-flash excess was 0.028525 using 8/100 and 80/99.

This challenges the combination of the per-second convention, fixed illumination, full-disk conversion, Poisson inputs, comparable detector state and sampling assumptions. It cannot determine which premise failed. Neither calibration generates a direct measurement of an individual activation. Under the primary full-disk convention the strongest two-interval entropy floor for the constructed observer was 0.06083 bits. The extra assumption of 6,881 independent inputs would give 0.23729 bits. Neither is a measured human entropy.

## What does the electronic comparison actually show?

[Thiele and Lamberty's released file](https://doi.org/10.5281/zenodo.15148487) contains a sweep after the trigger electronics of a **serial** four-pixel superconducting detector. [Local copy](Detector_bias_countrate.csv), CC BY 4.0, line endings normalized to LF. The archive describes the columns. The file actually stores the three quantities in rows. We retain all 180 settings from 0 to 1,790 mV at 10 mV spacing. The illumination source repeats at 600 kHz.

| Bias in volts | Illuminated per second | Blocked per second | Difference |
|---:|---:|---:|---:|
| 0 | 7 | 18 | −11 |
| 1.5 | 322,361 | 60 | 322,301 |
| 1.6 | 330,774 | 86 | 330,688 |
| 1.7 | 353,951 | 313 | 353,638 |
| 1.79 | 3,173,287 | 3,202,196 | −28,909 |

The [paper's supplement, section 5](https://arxiv.org/abs/2410.08908) discusses high-bias oscillation and trigger noise. The endpoints and rates above the repetition frequency preclude treating the entire trace as a per-pulse Bernoulli table. Exposure and trial-level uncertainty sufficient for our comparison were unavailable. At the reported 1.6 V operating point the measured count rates alone do not pair input, selector and downstream response on individual trials.

As a separate model check, [two exact calculations](instrument.py) reproduce the estimated matrix in Table 3. At $i$ occupied elements the next photon increments occupancy with probability $0.7(4-i)/4$. Inclusion and exclusion on occupied sets gives the same distribution. Move 2.5% of each original mass at 1, 2 and 3 up by one, once only. The table dimensions and normalization give 11 incident counts by five measured outcomes, reversing the caption's axis description. The maximum absolute residual against 55 printed entries is 0.0005. The [saved residuals](lightpixels.json) are calculated minus printed. This is a check of a simulated reference matrix.

The [addressable circuit](depth.md) is a proposed extension. The measured serial device, a digital processor with filtered inputs and a human subject have different access to the source. These records cannot rank their susceptibility under a common intervention.
