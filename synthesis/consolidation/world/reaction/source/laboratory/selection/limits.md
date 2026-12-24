# From an unknown velocity distribution to a phase interval

[Question and inputs](protocol.md) · [Calculation](bounds.py) · [Signed record](bounds_results.json)

For each arm of the two narrow interferometers evaluate the potential of the finite annular sector at the actual ballistic position shifted by v(t+τ). Integrate the radius analytically, then integrate the height and time separately. The sector stays clear of the axis at every velocity. The individual unscaled phase φ is the signed upper-minus-lower accumulation with strength −mGM/ℏ. In one cloud the detector compares the argument of E[W exp(iφ)] with the argument of E W for the same complex weight W. A common rotation of W has no effect. If a cloud has zero source-off amplitude its phase is undefined.

## Control of the continuous velocity interval

The fine calculation covers [−16,16] mm/s with 1,024 intervals. Each half of the 820 ms mirror sequence uses 768 four-point Gauss panels, with four vertical panels through the tungsten. The coarse calculation uses 512 velocity intervals, 256 time panels per half and two vertical panels. The common raw angular samples agree within 1.8 × 10⁻¹² rad. The coarser analytical time allowance is substantially larger. Use the fine enclosure for thresholds.

For one element at radius r ≥ a = 68 mm the complex inverse-distance kernel is analytic inside a disk of radius a/2 about the real vertical coordinate, bounded by 2/a using its two linear factors. Over a complex time excursion of 3 ms, even the largest speed including the end velocity and acceleration terms stays inside that disk. The four-point Gauss error coefficient after the Cauchy derivative bound is 4!⁴/(9·8!²). Multiply by the sum of eighth powers of panel size over analytic radius, total exposure 2T, two arms, 2/a and mGM/ℏ. Bound linear interpolation between velocity samples by B₂ Δv²/8, using the [single-cloud second derivative bound](../velocity.md) for four recoils. Add 10⁻¹⁰ raw radians as a floating-point allowance. This last number is a numerical provision checked by refinement. No machine interval arithmetic is claimed.

## Arbitrary positive selection

If all single-atom phases are in an arc shorter than π, every nonzero positive mixture stays inside its angular endpoints. Take the smallest possible near phase and largest possible far phase independently to obtain the lowest gradiometer reading. Reverse the endpoints for the highest. The actual ranges lie inside a common arc shorter than one radian. Hard-support results require no incoming distribution.

For the Gaussian test assign every velocity bin its exact normal probability by differencing error functions. Give all its weight the more favourable angular endpoint including the numerical allowance. To minimize the angle at fixed surviving mass, sort from the smallest phase and fill the last occupied bin fractionally. At the resulting angle the integral of the sine of the phase difference vanishes. The sine is increasing on the whole difference interval, so any other equal-mass choice makes the integral nonnegative. Adding more of the ordered mass can only increase the minimum. Conversely, fill from the largest phase for a maximum. The cutoff is an exclusion threshold of this outer enclosure. A weaker filter can still fail.

Outside eight input standard deviations allow any phase. Reserve that tail plus 10⁻¹³ of mass for rounding and subtract it from the required interior mass. Its vector can rotate the interior sum by at most arcsin(tail / projected interior mass). Use the cosine of half the full interior arc as the minimum projection. For incident fractions below 10⁻⁸ no numerical limit is reported.

## Complex response

For |W| ≤ 1 and |E W| ≥ c, divide the source-on sum by E W. Its distance from exp(iφ₀) at zero velocity is bounded by E|φ−φ₀| / c on the interior with a further 2 × tail / c. Bound each bin by the more distant endpoint. If this radius is below one, the angle change is at most its arcsine. Otherwise leave the phase unconstrained. This bound is conservative and allows velocity-dependent phase cancellation. The coherent amplitude c is defined relative to all incident atoms. A large contrast among the survivors alone places no such lower bound on c.

## Population control

The biased unfiltered preparation did not reach some specified initial populations. For these controls, scan 128 intervals over the initial pulse area [0,π]. The Gaussian area derivative of the propagator has norm at most 1/2 by integrating the generator in the interaction picture. Two insertions bound its second derivative by 1/4. The second derivative of an output probability is consequently at most one in magnitude. Subtract (π/128)²/8 and 10⁻¹⁰ from the least sampled fast-port probability. This encloses the whole area interval for each discretized pulse. Check both resolutions. Keep each missing population as a failed preparation. Later rotations, different input distributions and changed braking can change this conclusion.
