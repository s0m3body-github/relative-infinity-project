# Test a varying tidal direction on two eccentric pulsars

22 December 2026 · [Earlier measurements and calibrations](../../../../gravity/compact_binary/strong_fall/moving_shell/stress/delay/observations.md) · [Local contact law](protocol.md)

For a circular source the signal is constant in the frame of the tide. This identity fails on an eccentric orbit. Keep the two [original equal contacts](../../../../gravity/compact_binary/strong_fall/moving_shell/stress/delay/method.md) at the round-trip crossing delay and, separately, at the long delay selected using J0348 and the Double Pulsar. Compare at precisely the old coupling β=1/2. Test β=1/4 as an extra control. No delay or strength is fitted here. The long delay was calibrated for inertial orientation. It becomes a stress test of the directional hypothesis. This comparison adds no targets to the individual register.

Use the earlier observer and time convention in each record. B1913+16 uses intrinsic decay and the covariance-based range with the alternate VLBI band retained. J1757−1854 uses the apparent derivative and all earlier distance and motion allowances. Keep the separate central NE2025 prediction. A central miss remains visible even if the range passes. Treat the principal tidal direction as resolved at each contact. A one-way crossing lag in the measured orientation and rounding the delay to whole samples are separate numerical sensitivities.

## Independent calculation

Write θ for true anomaly, M for mean anomaly, u=1+e cos θ, k=√(1−e²). In the [leading Kepler shear current](../../../../gravity/compact_binary/strong_fall/moving_shell/stress/derivation.md) omit a common scale. In the radial frame the current is (−A,−B,−A/3), with A=e sin θ u² and B=4u³. Its mean squared norm for uniform M is

$$W=\langle 4 A^2/3+B^2\rangle = 16 k^3 (1+73e^2/24+37e^4/96).$$

Use dM/dθ=k³/u² to integrate. The inertial control rotates the first two components through 2θ. For time shift δ=2π τ/P and either current q, the fraction of prompt power lost equals β(1−β) times the mean squared norm of q(M)−q(M−δ) divided by W. The two outward streams have identical mean powers by periodicity. Compare the inertial half-share result with the archived Bessel series. Test the central and two-error endpoints of eccentricity and of the ratio τ/P on three angular grids. Keep finite sampling distinct from the following continuous bounds.

For short delays, the mean square difference is at most δ² times the mean squared derivative with respect to M by Cauchy–Schwarz. Bound the latter by integrating the squared θ derivative with weight u²/k³. With U=1+e, the absolute derivative of A is at most eU²+2e²U. For B use 12eU²|sin θ|, whose square averages with a factor 1/2 in θ.

For long delays use just the first cosine harmonic of B. Its projection C=⟨B cos M⟩ is the integral of sin M against −dB/π on the decreasing half orbit. On an eccentric anomaly interval [aπ,bπ] the sine is at least 2 min((1−e)a,1−b), using M=E−e sin E. Bound C below on the three intervals from π/6 to 2π/3 using B=4[k²/(1−e cos E)]³. The difference power is at least 8 C² sin²(δ/2). Bound the absolute sine below by twice the distance of τ/P to an integer. Retain all other harmonics as nonnegative. Report a pass only when every multiplier inside the resulting enclosure leaves the original allowed prediction range intersecting the measurement. Report a miss when even the outer range is disjoint. Otherwise leave the test unresolved.
