# Which optical phase changes can the sideband scan resolve?

[Experiment and prior controls](../protocol.md) · [Measured sidebands, figure 3.7 and pp. 92–96](https://purl.stanford.edu/sr449qv1699) · [Gaussian beam law, Eq. 36](https://arxiv.org/pdf/physics/9902072#page=15)

Use the six fractional contrasts at 30 recoils. The blue power that drives the transfers was kept fixed. Only for the negative effective setting did the investigators also halve the carrier. Use their effective asymmetry x for that shot and display its residual separately. Test the positive readings by themselves. There is no signed phase measurement in this scan.

## A lower bound from the actual contrast

Use C(x) = |E[A exp(i x Y)]| for the visibility of the accepted ensemble. Here A is an arbitrary baseline complex fringe coefficient with |A| ≤ 1 and Y is a phase slope in radians per unit asymmetry. This assumes a fixed detected population, unchanged relative weights and a shift linear in x. A spatially constant change rotates the fringe. Subtract the mean of Y and apply the triangle inequality and |exp(iu) − 1| ≤ |u|. Then

    |C(x) − C(0)| ≤ |x| sd(Y).

Allow correlations between A and Y, including an imperfect compensated fringe. Take the peak contrast at 30 recoils from figure 3.5b and allow it to fall by two reported errors and 0.001 for reading the figure. For each fractional contrast f ± e require sd(Y) ≥ Cₘᵢₙ max(0, 1 − (f + 2e)/N)/|x|. Use N = 1 for the published normalization. Repeat at the lowest common N admitted by the zero-asymmetry point at two errors. This second allowance deliberately favours a small effect. It does not treat the two shared normalizations as independent samples. Quote the maximum of the lower bounds, identify the setting responsible and keep the negative preparation separate.

## A conditional upper bound from the beam

A far-detuned two-level atom has a light shift proportional to the squared coupling divided by four times detuning. Cross terms of two fields give an effective two-photon Rabi frequency equal to the product of their couplings divided by twice their detuning. For equal blue drives, one varied red component, and detunings +33.4 and −26.6 GHz, take γ = 33.4/(2 × 26.6) as the magnitude of the red response per unit asymmetry per radian of blue area. This is a scalar estimate based on nominal detunings. The rubidium hyperfine structure, retroreflected powers and spatial carrier profile have not been independently measured here. Use multipliers 0.5, 1 and 2, and infer the required multiplier as a diagnostic only. The carrier control tests the additional assumption that the effective shift has the same spatial law.

Set I = exp(−2|r−θz|²/(w²q))/q with q = 1 + (z/zᴿ)², zᴿ = πw²/λ and measured waist w = 20 mm. Use the same rubidium wavelength as before. θ describes the transverse drift of the intensity centre per unit height. The intensity is in units of its on-axis waist value. A pulse of area B contributes γ B times the difference in I between paths to Y. Use the same 30-recoil trajectories for all x. Both arms are illuminated even when only one arm is resonant. The selector precedes splitting. The two half pulses have half area. The sum after selection is 58π.

Without tilt the maximum axial derivative is bounded by 1/zᴿ and the transverse gradient by 2 exp(−1/2)/w. The transverse Hessian has norm at most 4/w². The mixed derivative of the transverse gradient with height in a fixed beam frame is bounded by 8/(w zᴿ). To see this, put u = 2|r|²/(w²q). Differentiating the transverse gradient gives a factor (u−2) q′/q. Use |q′/q| ≤ 1/zᴿ and bound √u (u+2) exp(−u) by the sum of the separate maxima of u^(3/2) exp(−u) and 2√u exp(−u). Allowing drift gives bounds G = 1/zᴿ + 2 exp(−1/2)|θ|/w and H = 8/(w zᴿ) + 4|θ|/w².

At a pulse with arm separation d, |ΔI| ≤ Gd for every atom. Subtract the shift for a common central trajectory. If each arm of the same atom has the same displacement from its respective centre and this displacement has transverse radial RMS R and longitudinal RMS Z, the RMS change of ΔI is at most H d R + 2G Z. The transverse term follows by integrating the mixed derivative over d. The axial term allows both intensities to change independently. Apply the smaller of the two bounds **on the standard deviation** per pulse and add over pulses with positive areas. This allows arbitrary correlations over time, moving atoms, off-axis beam centres and different initial phases. Give the reported sub-millimetre cloud 1 mm RMS in each coordinate within the detected ensemble. This interpretation and the shared displacements are assumptions. The Gd bound alone has no size requirement.

The collinear case is the primary smooth model. Include 0.5 mrad from a [later optical configuration, p. 135](https://purl.stanford.edu/sr449qv1699) as a sensitivity scale and 2 and 5 mrad as adverse examples. The later dual-isotope measurement used a different spectrum. Its 0.96 mrad bound with extra optical zones cannot calibrate these 2015 phases.

## Explicit examples

Use the earlier three pulse spacings. In a freely falling frame track the two momentum classes through the pulse sequence. To evaluate the intensity put the midpoint at the waist at T with mean vertical speed zero, and add the common ballistic trajectory. Compare centring and a 5 mm lateral offset. Use zero velocity spread for the transverse offsets in this example and a fixed Gaussian position spread of 0.5 or 1 mm per axis. The distribution is the same at each pulse. Take an initially uniform phase with fractional visibility one, so the normalized prediction is the magnitude of the average of exp(i x Y). Integrate at two Gauss–Hermite orders. Compare the signed residuals to the same six data. Keep the 0.001 convergence threshold separate from the two-error measurement test. The broad bounds above allow more general initial phases and displacements than these examples.

Any violation restricts this smooth-beam model with fixed optical weights. Changes to beam structure, pulse efficiency, forces, relative populations and camera selection remain possible. No common gravitational phase is inferred from contrast alone.
