# Can a slowly wandering mirror hide a large signal?

[Apparatus and source](protocol.md) · [Earlier range test](../range.md) · [Camera sensitivity](../refine.md)

## A common input with no fitted drift

Test a specific physical alternative to independent phases. At fixed pulse spacing an effective mirror acceleration history sets the incoming phase of a shot. The laser transfers this same phase to both paths for every velocity in the cloud. The detector first sums the two port intensities, then forms a fraction. Allow a phase sequence with arbitrary initial phase and constant drift per shot, both different for each displayed trace. The additional increments are independent centred Gaussians. Write s for their standard deviation in radians per step at two recoils. Write r s for the corresponding scale in a higher order. The acceleration response under the same vibration statistics motivates r = n/2. Compare 40 at 90 as well from the approximate sensitivities on [p. 87](https://purl.stanford.edu/sr449qv1699). The transfer of a common noise scale is an assumption. Changes in pulse response or vibration between runs can break it.

## A lower limit from observed changes

Use only the displayed two-recoil near-peak group for the signal test. Let P remove the mean, Xⱼ = (yⱼ₋₁ + yⱼ₊₁)/2 and Yⱼ = yⱼ on the interior trials. Calculate

    D = min over −1 ≤ c ≤ 1 of ‖P(X−cY)‖₂/(1+|c|).

This is the minimum distance to either of two line segments. For each sign set t = |c|/(1+|c|) in [0,1/2] and minimize ‖P[X−t(X ± Y)]‖₂ by projection. A sinusoid with any constant offset and frequency gives zero at c equal to the cosine of its drift. A sinusoid of amplitude at most one half with phase increments drift + δ differs from the exact recurrence at each interior position by at most (|δⱼ₋₁|+|δⱼ|)/4 before division by 1+|c|. The norm is bounded by ‖δ‖₂/2. For any additive error vector the normalized difference operator has norm at most one by the triangle inequality. Hence

    D ≤ ‖δ‖₂/2 + ‖noise‖₂ + √m (η + 0.00005).

The last number allows for the coordinate extraction. To bound η start from the exact sinusoidal intensity ratio of the earlier range test. If the denominator modulation is at most a, write the fraction as d plus a sinusoid divided by that same denominator. The sinusoid has amplitude at most 1/2 since the fraction stays in [0,1] and its range covers twice the amplitude. Dropping this denominator costs at most a/[2(1−a)]. A fixed gain ratio between 1/κ and κ changes a fraction unidirectionally by at most (√κ−1)/(√κ+1). Remove half that shift with the free constant. Use the worst archived two-recoil a and κ across the camera and multi-state calculations. Report direct sensitivities to additional optical error.

With independent Gaussian readout noise at two recoils the upper noise norm at tail α/2 is w times a chi quantile with m degrees. Alternatively use the actual grey sample deviation times √[m F(m,m−1)] at the same quantile for a common unknown w and independent groups. A deterministic residual grey fringe independent of the grey errors only increases its variance statistic stochastically. Take the other α/2 for the chi norm of the m−1 Gaussian increments. Solve for a one-sided lower bound on s. These two limits use a union bound. They require no independent choice of drift, starting angle or fitted visibility.

## An upper limit from 60 and 90 recoils

For a wrapped Gaussian of scale u = r s the transition density relative to uniform is at most

    M(u) ≤ 1 + 2 Σ exp(−j²u²/2) ≤ 1 + 2 exp(−u²/2)/(1−exp(−3u²/2)),

where the sum begins at j = 1. This follows by periodizing the Gaussian and bounding each Fourier cosine by one. It holds for every conditional phase origin. Conditional on the first phase and arbitrary additive errors independent of all phases, the remaining path density relative to independent uniform draws is bounded by M^(m−1). The earlier interval-union argument also works with a fixed first shot. If the first shot is the minimum all others are restricted to its upper interval. For any other proposed minimum it must lie in the lower interval of the first, then every remaining draw lies in its upper interval. Thus multiply the old untruncated union bound by M^(m−1), capped at one. Use the largest gain-adjusted bound among all four model families. The archived maxima are below one. This part needs no Gaussian readout or stationary high-order noise level.

Invert this tail for the largest allowed u at each α. If r times the two-recoil lower limit exceeds that upper limit, a common s fails the two one-sided checks with total error at most 2α under the stated assumptions. Report both comparisons and use α = 0.05/3 for the three limits together. Never multiply these probabilities. The checks are conditional on unselected trials, the optical envelopes, and their gain limits. Do not assign the limits unconditional coverage over those assumptions.

## Simulated controls

Use the full archived slow and total intensity terms at the actual delays with centre −3.5 µs. Test maximum transfer at 2 mm/s, shorter pulses at 8 mm/s and the first case attenuated separately to the observed peak of each order. The last case is conditional. Use the measured grey noise, equal gains and a uniform starting phase. Compare zero, quarter-turn and half-turn drifts at each order. Vary s over eight settings and include a control with equal innovations in radians across orders. At 60 and 90 keep the number of short ranges. At two keep the number of recurrence defects at least as large as the observation. Use paired random numbers across optical alternatives and retain two independent halves. The analytic comparison covers arbitrary constant drift and does not rely on the simulated choices.
