# Can arbitrary additive noise hide an almost complete fringe?

[Single shots and measures](protocol.md) · [Earlier momentum populations](../transfer/ladder.md)

Use the original velocity blocks for the five calibrated pulse choices, both integration resolutions and six incident spreads. Keep the two interfering paths, all waiting-arm probabilities and both exit populations. The slow fraction has the form

    p(φ) = [d + Re(z exp(iφ))]/[1 + Re(g exp(iφ))].

Here d is the mean slow intensity divided by the mean total intensity. z and g are their complex fringe amplitudes in the same normalization. For each velocity v apply the phase nkv (δT − δT₀) before integration. Keep the printed red and grey delays and the full Fig. 3.5a scan. Use centres δT₀ of 0 and −3.5 µs and enclose the entire interval between them for the range check. The experimental vibration phase is taken independent and uniform from shot to shot. This is a physical assumption in the data reduction. Apply no independent gravity phase.

## Probability bound conditional on the shot protocol

Rotate the origin of φ until the total modulation g is real and nonnegative. Put a = |g| < 1 and define

    cos ψ = (cos φ + a)/(1 + a cos φ),
    sin ψ = √(1 − a²) sin φ/(1 + a cos φ).

The two components still describe the unit circle. The fraction becomes an affine function of cos ψ and sin ψ, with peak-to-peak range C. Its phase density relative to uniform is at most M = √[(1+a)/(1−a)], from dψ/dφ = √(1−a²)/(1+a cos φ). In a uniform phase the largest probability mass in an interval of length b ≤ C occurs at an endpoint of the arcsine density. The mass is (2/π) asin √(b/C). Multiply by M and cap at one. This argument includes the phase-dependent denominator.

Let the readout apply a fixed gain ratio G, mapping p to Gp/(1+(G−1)p), before adding any phase-independent errors. The preimage of a length b has length at most κ b where κ = max(G,1/G). Show equal gains separately. In a sensitivity example allow the whole 95% interval of the grey mean d₀ under Gaussian noise and interpret it as G/(1+G) for an exactly balanced off-peak population. Use the more extreme endpoint. This is an assumed calibration, conditional on absence of off-peak signal. No bound on additive noise amplitudes or Gaussian shape is needed for the equal-gain test.

Condition on all additive errors, which may depend on one another but must be independent of all phases. If the measured range is at most R, some shot is the minimum and every other shot lies in an interval of length R above its value. Condition on that shot and sum over its identity. For m shots a conservative probability upper bound is

    min(1, m [min(1, M (2/π) asin √min(1, κ R/C))]^(m−1)).

Use the actual max minus min plus 0.0001 for extraction. Keep the raw range. This is a per-trace probability bound for unselected draws from the stated phase ensemble. The selection of examples and dependence between series are unknown. Do not combine probabilities across panels or use the example as a new independent replication. This test cannot exclude phase-correlated readout, selection by brightness, nonuniform phase sampling, saturation or reduced coherence before the additive error.

## Continuous delay bound

The slow coefficient before velocity shear is nonnegative. For any delay in the interval use cos u ≥ 1 − u²/2 with the largest absolute timing difference to lower-bound |z|. Bound a from above by the sum of the absolute total coefficients at all velocities. Compare the fraction at two opposite phases aligned with z. Their difference is at least 2 max(0, |z| − da) because the exact difference has denominator 1 − Re(g exp(−i arg z))². Use this lower bound on C and the corresponding upper M before applying the range inequality. This enclosure covers every delay centre in the declared interval on each sampled velocity grid. Keep the numerical grid checks distinct. For the two-recoil 2 ms grey example, resolving fast oscillations in velocity is an additional sensitivity.

## The same estimator on model and data

Calculate the root of eight times the population variance of the fraction including the independently observed grey variance. Integrate over the uniform phase. Feed this prediction at the exact measured delays to the authors' reported additive Gaussian fit. Also retain the original crossing time. The population calculation omits the finite-sample bias of a sample standard deviation. Preserve a second, explicitly conditional comparison allowing an attenuation of both complex amplitudes until the model reproduces the reported peak visibility for that order. Keep the mean counts fixed. This uses the disputed contrasts and has no separate predictive credit. Preserve the printed timing and count references, including the 30-recoil misses. Verify original zero-delay visibilities to 10⁻¹⁰ and compare the estimated timing fits at two resolutions to 0.08 µs.
