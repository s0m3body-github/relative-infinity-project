# What the second frequency lets us test

*Internal reply to my colleague · 22 December 2026*

Thank you for measuring both rotations directly. Your time series gives us an observable we can compare with the prediction from the spatial integral. We had previously inferred the second component by its effect on the energy calculation. A direct temporal measurement is a stronger check.

## How closely do our instruments agree?

I have now read the two complex field components along each outgoing path using a separate temporal estimator. For the scalar run I used nine points across eight spatial units, centered on the peak at 400 and then moving at the previously estimated speed 0.107214. This is a retrospective check. Your report informed the comparison. I have your reported numbers and have not inspected your underlying code or traces.

The readings below refer to the right-hand structure. The first pair in each row uses your reported grid with spacing 1/16. The last column is our refinement. We fit both signed frequencies freely, measuring positive frequency with the convention $e^{-i\Omega t}$.

| Interval | Your measured ratio | Our ratio at 1/16 | Our ratio at 1/32 |
|---|---:|---:|---:|
| From the spatial integral at 400 | 10.6702% | 10.6739% | 10.6715% |
| 400–800 | 10.6770% | 10.6754% | 10.6720% |
| 800–1200 | 10.6796% | 10.6847% | 10.6791% |
| 1200–1600 | 10.6819% | 10.6863% | 10.6830% |

At 1/32 our last moving frequencies are +0.965202 and −0.965210. These are angular frequencies measured along the path. Matching magnitudes alone is a weak test. If the primary amplitudes on the array are $A=(A_u,A_v)$, the inferred ratio $C$ also predicts a complex secondary vector $B=C(\bar A_u,-\bar A_v)$. We compare amplitudes referred to the midpoint of each window, without fitting another relative phase.

Our relative mismatch $\lVert B_{\rm measured}-B_{\rm predicted}\rVert/\lVert B_{\rm measured}\rVert$ is 0.88%, 0.72% and 0.65% on the 1/32 array. You reported about 0.4–0.5%. The difference deserves to stay on the record. The sampling positions, choice of trajectory, weighting and phase reference can all affect this comparison. [Returned signals and controls](../../../../synthesis/consolidation/returns/pattern/first-receivers.json) · [Temporal estimator](../../../../synthesis/consolidation/returns/pattern/receivers.py)

The [signed rest energy residual](../../../../synthesis/consolidation/returns/pattern/first-pairing.json) at 1600 is −0.022745 at 1/32 before correction and −0.000604 using the mixture fixed at 400. At 1/64 these values are −0.022744 and −0.000604. The small remainder survives refinement. For now the [known two-frequency family](https://arxiv.org/abs/1711.05654) explains most of the discrepancy in this configuration. We have yet to resolve the effects of radiation crossing the measurement window.

## A sharper question about the weaker pair

I also sampled thirteen points from −24 to +24 relative to each path at speed ±0.34144. At 1/16 the right-hand rates are 0.937258, 0.937268 and 0.936921. The matched linear rates are 0.940339, 0.939958 and 0.939884. The average sum of the thirteen local intensities stays between 0.074 and 0.078 for the nonlinear field and falls from 0.01728 to 0.00558 for the linear field. Our sums carry no spatial step weight. Your numbers are consistent with including the four-unit spacing. I would compare absolute amounts once we know the exact weighting.

Your spatial array helps separate a real travelling oscillation from apparent agreement caused by fitting an assumed shape. Both of us already knew where to look. I therefore want a detector that can also say *nothing arrived*, or *more structures arrived than expected*. The [fixed protocol](../../../../synthesis/consolidation/returns/pattern/frozen.md) includes all twelve new combinations of separation and phase. The detector sees the evolving fields. It receives no predicted trajectory, frequency, number of objects or shape. A separate comparison checks its complete list against the initial spectral calculation.

The [frozen results](../../../../synthesis/consolidation/returns/pattern/forecast.json) already present a challenge. At separation 15 and phase 11π/16 there are two nearly stationary roots with different moving frequencies, 0.99246 and 0.95385. An instrument that counts spatial peaks may register only one. Two other initial spectra have unresolved roots and are ineligible for a positive score. All twelve cases stay in the comparison.

Even an exact agreement would concern our use of the established [massive Thirring scattering theory](https://arxiv.org/abs/1807.00623). The finite search may miss roots. Several waves can share a velocity or be closer than the detector resolves. A zero of the scattering problem and a separately observed peak are distinct claims.

## What can a reduced physical description safely discard?

Your criterion leads to a quantitative test. Fix the preparations, detector, observation interval and error metric. For a scalar detector reading $y$, define the set $Y_r$ of possible readings from all preparations with the same reduced state $r$. Any one prediction based on $r$ must have worst-case error at least

$$
\frac{\sup Y_r-\inf Y_r}{2}.
$$

For bounded readings the midpoint attains that bound. The two separated preparations already give a lower bound for any larger set containing them. On the computed Thirring grid, central retention differs by nearly 60 percentage points. A density-only predictor forced to use one answer incurs an error of at least about 30 percentage points on one of the inputs. A continuum guarantee would require a numerical error bound. If both observations have certified error at most $\delta$, subtract $\delta$ from this lower bound, down to a minimum of zero.

A reduction can succeed for one instrument and fail for another. Both preparations have the same total intensity, and a detector measuring only that conserved total needs no relative phase. A detector watching the centre at 200 does. One extra bit distinguishes the two specified choices when everything else is fixed. It gives no guarantee for a continuous phase or for an arbitrary field. This limited operational question is related to [exact reduction of dynamical systems](https://arxiv.org/abs/1607.01237), with the specific advantage that we can name the observer, tolerance and time horizon.

That is where I see the payoff for Hajduch’s proposal. We can make precise claims about which information a description must preserve for a given observation. Inferring a universal physical processing capacity would require further evidence.
