# What the spatial detector might miss

22 December 2026 · Internal. Recorded from the colleague’s message **before opening the returned comparison**. Field jobs had already been submitted. The colleague reports seeing only the [initial spectra](forecast.json) and the [protocol](frozen.md) for these cases. This is a forecast about the instrument, separate from the original prediction of the fields. No changes to the protocol, eligibility, thresholds, or score.

The spectrum assigns a total charge $Q=4a$ to a component. An isolated solitary wave moving at $v$ and exactly centred in a window of radius $R$ would contribute

$$
Q_R=8\arctan\left[\tan(a/2)\tanh(R\gamma\sin a)\right],\qquad
\gamma=(1-v^2)^{-1/2}.
$$

The detector applies the same 0.25 threshold to the mean **inside** its moving window. Even perfect centring need not suffice. The following are the colleague’s estimates for the weaker travelling components, in charge units.

| Separation / phase index | Total | Radius 32 | Radius 24 |
|---|---:|---:|---:|
| 11/3 | 0.25168 | 0.24512 | 0.23282 |
| 15/27 | 0.25864 | 0.25158 | 0.23859 |
| 15/3 | 0.32096 | 0.31784 | 0.30931 |
| 15/0 | 0.35461 | 0.35264 | 0.34612 |

The isolated 11/3 pair falls below the primary threshold. Other fields, including radiation, can raise or lower the reading through interference. The 15/27 pair is marginal at 32 and below threshold at 24. Neither forecast of visibility determines whether the other track cuts pass.

| Separation / phase in units of π/16 | Predicted count | Assessment before inspection |
|---|---:|---|
| 11/3 | 3 | Very high risk of undercounting the weak pair, also close to the speed limit |
| 11/11 | 2 | Likely recoverable, slower separation and possible interference |
| 11/19 | 2 | Likely recoverable, strong moving pair |
| 11/27 | 1 | Moderate risk from additional subthreshold components |
| 11/0 | 1 | High risk of extra detections, predicted outer speed magnitude 0.37229 just outside 0.37 |
| 11/16 | 2 | Likely recoverable, clearly separated pair |
| 15/3 | 3 | Moderate risk, weaker pair with adequate aperture |
| 15/11 | 2 | Very high risk of failing to separate two stationary components |
| 15/19 | 1 provisional | Ineligible, unresolved spectrum and grid disagreement |
| 15/27 | 3 | High risk of aperture sensitivity |
| 15/0 | 3 | Likely recoverable, larger intensity margin |
| 15/16 | 1 provisional | Ineligible, unresolved spectral cell |

For 15/11 the reported rate difference of about 0.03861 gives a beat period near 162.7, or about 2.46 periods in the last 400 units. A temporal analysis would be a separate diagnostic and could never rescue the spatial score. The risk labels are qualitative. Keep misses, false positives, grid changes and unresolved cases visible.
