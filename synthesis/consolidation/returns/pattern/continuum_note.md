# A continuum bound for the three-packet linear experiment

22 December 2026 • Independent calculation for Astra

Run `python continuum_check.py` with NumPy and ordinary IEEE binary64 arithmetic. This is a mathematical error analysis with a floating-point implementation, open to audit. It has not been machine-verified. It concerns a separate Fourier calculation. It makes no claim about the order of convergence of any other solver.

## Result

For all outer phases the continuum percentage in the central interval differs by less than **0.002 percentage points** from the following rounded response c + a cos θ + b sin θ.

| Time | c | a | b |
|---:|---:|---:|---:|
|200|13.88081|12.90068|−4.82534|
|400|7.37553|7.25279|−1.31989|
|600|4.97592|4.93961|−0.59638|
|800|3.75268|3.73743|−0.33690|

The same estimate applies at time 200 to the detector centred at 116.25 with coefficients (4.55047, −1.62969, 1.83185). The central table differs from the supplied circle-margin.json coefficients by less than 0.0024 in each row's sum of absolute differences. Thus the continuum is within **0.0044 pp** of Astra's table uniformly in phase. Its rational 23-point packing and 28-class cover allow 0.05 pp and transfer directly. This proves five bits for the joint readings under the stated arithmetic assumptions. The individual radii fall in (13,14), (7,8), (4,5), (3,4), with margins larger than the error. A scalar interval of radius r requires ceil(r) labels at unit tolerance. The single-reading costs are therefore 4,3,3,2 bits.

## Setup

Use the unnormalised bump f = exp(−s) for |x| < 4, s = 1/(1−z²), z = x/4, and zero otherwise. The initial components both equal f + exp(iθ)[f(x−12)+f(x+12)]/2. Normalisation cancels in the ratio. Their squared norm integrated over space is M, independent of phase because the supports are disjoint. The initial components are equal, so one suffices for the denominator. Finite propagation follows from the continuity equation and |J| ≤ ρ. Support stays inside [−816,816] through time 800. Period 2048 therefore introduces no error.

For k = 2πn/2048, the matrix H(k) has diagonal (k,−k) and off-diagonal entries 1. H² = (1+k²)I. Each Fourier mode evolves unitarily by cos(tw)I − i sin(tw)H/w, w = sqrt(1+k²). The implementation uses both rows with equal initial components. The exact detector fraction is sinusoidal in θ by linearity and the phase-independent total. Three calculations at phases 0, π/2 and π suffice.

## Derivative bounds

Write U for the two-component field and ρ for its squared norm. Global spatial derivative norms are preserved by the unitary multiplier. Because the bumps start disjoint, the ratios of derivative norms to sqrt(M) equal those for one bump. The bump norm is at least 2 exp(−4/3), using [−2,2]. Direct differentiation gives

    f'' = (3z⁴−1)s⁴ exp(−s)/8
    |f'''| ≤ (0.375 s⁴ + 0.5 s⁵ + 0.125 s⁶) exp(−s).

Using max s^j exp(−s) = (j/e)^j and support length 8 gives second and third derivative norm ratios below 7 and 160. Integration by parts bounds the first by sqrt(7). Product differentiation and Cauchy–Schwarz give ||ρ'''||₁/M ≤ 320 + 42 sqrt(7) < 432.

## Simpson error on the exact samples

Write h = 1/256. On [−h,h], the integral minus Simpson applied to (x−s)₊²/2 for 0 ≤ s ≤ h equals −s(h−s)²/6. Reflection gives the same absolute bound on the other half. Taylor's integral remainder and exactness through degree two therefore bound the composite error by (2/81) h³ ||ρ'''||₁. Each exact-sample integral, including the initial denominator, has error below 0.00000064 M. The code cancels common factors of h/3 and uses reflection in the denominator.

## Aliasing of the sampled evolution

The discrete norm uses weight h. Put K = π/h > 804. For each represented wavenumber k in [−K,K), the sampled initial Fourier coefficient folds together modes k+2lK. Propagating the folded sum instead of folding the propagated sum changes each term by a difference of two unitary matrices, of norm at most 2. Only l ≠ 0 contributes. By weighted Cauchy–Schwarz, then summing the squared errors over represented modes and applying Parseval, the discrete field error divided by sqrt(M) is at most

    2 sqrt(2 sum_{j≥1}(2j−1)^−6) × 160 / K³ < 0.00000093.

Here |k+2lK| ≥ (2|l|−1)K and the square root is less than 1.5. This includes both Fourier tails and their aliases. The discrete norm of the initial samples is less than 1.0001 sqrt(M). This follows by comparing folded coefficients to the orthogonal low-mode projection using the previous Cauchy–Schwarz bound without the factor 2. The discrete mode evolution preserves this norm. Both components are propagated explicitly, including at the unpaired Nyquist bin.

## Arithmetic allowance

Assume IEEE nearest rounding for real addition, subtraction, multiplication, division and square root, standard complex addition and multiplication, nearest integer rounding, and the usual binary64 π constant. No library trigonometric or complex exponential evaluations are needed. The following loose bounds are included to make auditing straightforward. Write u = 2^−53. Gradual underflow contributions smaller than 10^−290 are immaterial to these bounds.

* Sample coordinates and 1−z² are exact dyadics here. For s above 40 the discarded value is at most exp(−40) up to division rounding. Otherwise the Taylor remainder for exp(−s/64) at order 18 is below 2×10^−21. The Horner rounding bound is less than 60u exp(0.625) plus argument error. Six squarings amplify this absolute error by at most 65, including rounding with slack. Absolute bump error below 2×10^−12 gives relative input norm error below 3×10^−11.
* The reduced angle has magnitude below 3.142. The degree-25 remainder is below 3.142^26/26! < 3×10^−14. Horner rounding is bounded per component by 80u exp(3.142)/(1−80u). For FFT roots, angle construction and reduction add less than 10^−14. Each complex root error is below 2×10^−12. For propagation, |tw| < 645000. Computing k,w,tw and subtracting the rounded integer multiple of 2π introduces less than 20u × 645000 in absolute phase including the π approximation. Whichever integer is chosen, the reduced-angle magnitude is checked. The factor (1+k)/w has absolute error below 10^−13. Each component multiplier error is below 10^−8.
* Each radix-two butterfly divided conceptually by sqrt(2) is unitary. Perturbing its twiddle contributes at most the absolute twiddle error in operator norm. The real operations of one complex multiplication and two complex additions contribute less than 50u in norm relative to the input pair, by the triangle inequality. Nineteen stages therefore introduce relative norm error below (1+3×10^−12)^19−1 per transform, with exact power-of-two final scaling. The central and outer initial norms sum to less than twice the combined norm, and each component multiplier is bounded by sqrt(2). Including both components, input error and both transforms, the arithmetic field error is below 10^−7 sqrt(M). This budget also covers the initial sampled denominator field.
* The nonnegative Simpson sums contain fewer than 8200 terms. Even sequential accumulation and evaluation of the squares and ratio cost less than 10^−10 in relative error.

Combining alias and arithmetic errors gives field error below 1.03×10^−6 sqrt(M). With maximum Simpson weight 4h/3 the numerator error relative to M is bounded by

    0.64×10^−6 + (4/3)(2.0002 + 1.03×10^−6) × 1.03×10^−6 < 3.40×10^−6.

For the initial denominator omit aliasing, giving less than 0.91×10^−6. Since the true percentage is in [0,100], the resulting reading error is below 0.0005 pp including summation and division. Reconstructing c and a by half-sum and half-difference costs at most 0.0005 pp each, and b by subtraction costs 0.001 pp. The uniform error is below 0.0005 + hypot(0.0005,0.001) + 0.00003 < 0.002 pp including table rounding.

## Scope

This argument certifies the specified linear readings under the numerical assumptions above. It does not bound nonlinear simulations, optimise the exact number of labels between 23 and 28, or establish that a detector is physically available at any specified position.
