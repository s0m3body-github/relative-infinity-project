# Freeze the light curve before testing the rotating return

After the [fixed-geometry comparison](transport.md), the next diagnostic checks whether its apparent recovery persists without selecting geometry using the decay rate. All twenty full-data Gemini solutions and the forty four-fold training jobs predate the change of storage law. They were fitted with the timing prediction unavailable. These are retrospective transfers. The timing data are already known. Fit results, retained clocks and hypotheses are not independent observations.

[Exposure protocol](../../../photometry/protocol.md) · [Original results](../../../photometry/README.md) · [Verified extraction](geometry.json) · [Timing and thermal inputs](transport.md)

The [extraction](archive.py) verifies the forty original packets byte for byte against the prior record. Keep the two aperture radii, both brightness laws, all five analysis settings, all four disjoint orbit folds and the full observations. Retain the 690 versus 691 distinction. In each fold use the free secondary velocity and the two earlier fixed speeds. Their held losses are computed from the actual withheld fluxes. No parameter is optimized here. Boundary solutions, including unconstrained second harmonics, are adverse controls. Preserve failures of the Brown and updated optical cuts independently of timing.

For each of 260 optical fits replay the earlier survey, the eight and eleven eclipse controls, and both preliminary 2019 clocks. Compare prompt GR, the original quarter and the carried quarter at equal constant spin ratios of 99%, 95% and 90% using both profile inertias. Hold masses, radii, inclination and velocity inputs fixed across the three laws. The central 95% comparison is primary. A separate temperature test uses each star's full luminosity under the older and updated central temperature calibrations. Inferences about the actual stars require additional measurements.

## Unit and geometry regression

Let V = (K₁+K₂)/(c sin i), aᵢ = Kᵢ/(K₁+K₂) and rᵢ the fractional radius. Kepler's law gives the zero-feedback GR magnitude in units of 10⁻¹² s/s,

$$
G=10^{12}\,\frac{192\pi}{5}V^5a_1 a_2.
$$

The feedback levers are fᵢ = 3kᵢrᵢ²/aᵢ. The driving arguments are 2√(r₁³/a₂) and 2√(r₂³/a₁). Check these direct expressions against the separate mass/radius reconstruction and direct summation against 96-bit outward rounding. Save each signed residual. Reversing the masses without exchanging the speeds is a deliberate error control.

## Failure before emission

A normalized passive delayed amplitude has power fraction ≤ 1, apart from the recorded tabulation allowance. With tracking no faster than orbital acceleration its fastest possible rate is at most G(1+ε)²/(1−f₁−f₂). If this misses the lower edge then no change to delay phase alone can repair the reading. Conversely, for a given minimum magnitude L the model needs power fraction ≥ L(1−f₁−f₂)/G even at full feedback. Keep rate-only passes separate from compatibility with both the optical bounds and the respective clocks.

Also test the inverse of the velocity-only ceiling. With fractional radii, inclination and K₁ fixed, what K₂ is required to reach L? Use the positive branch from 220 to 500 km/s. Check that the calculated derivative remains positive on this interval, using a conservative derivative bound. It suffices that 1−f₁−f₂ exceeds 3k₁r₁²K₂/K₁ + 3k₂r₂²K₁/K₂, since d log G/d log K₂ = 1+3a₂. Round the numerical crossing down for any lower-bound statement. This inverse is conditional on unchanged fractional geometry and is not an independent speed measurement.
