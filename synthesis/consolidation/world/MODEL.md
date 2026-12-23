# One energy account for each physical history

**Use the energy of the same exchange to compute the clock phase, motion and work delivered to the next region.** An instrument may select events or compare two phases. It cannot change the source law. This is a proposed organization of Martin Hajduch’s model. It does not derive all the physics from a limit on local computational capacity.

## Which quantities remain?

Each stationary region supplies a clock and a ruler. A packet carries a rest tag and a momentum. A link can retain a signed signal, release it after a delay and record the outgoing energy. An observer counts phase between emission and reception, or compares arrivals with an independently prepared clock. Work leaving the orbit is charged to that orbit. The leading calculation neglects changes to the orbit within one period.

| Former choice | Common calculation | Physical input still needed |
|---|---|---|
| Separate clock, ruler, light speed and fast-clock response | One dispersion relation with one exterior variable | Source mass, position, momentum and instrument calibration |
| Independent weak gravity coefficients and spin strength | Expand and boost the same spherical exterior | Universal coupling to the full supported stress and the same boost law |
| Strength of gravitational emission | Two transverse shears at local light speed with the static normalization | The assumed tensor field and its coupling to matter |
| Surface spin, inertial or instantaneous tidal direction for the outgoing shear | Constant phase advance per unit time, measured by an earlier orbit | Resolved period and stationarity |
| Storage fraction, stellar return times, profile and number of modes for a circular rate | Remove the delay line at its steady harmonic | Measured masses and period. Where synchronization is allowed the effective moment still affects orbital work |
| Particular delay spectrum for an eccentric timing decision | Bound the full range of causal, positive, normalized contacts within one crossing | Support and continuity assumptions. Individual signed predictions use identical contacts at the two ends |

The model has no case identifier, data lookup, fitted loss coefficient or adjustable clock floor. The two-contact example, universal rest tag, spherical solution, common boost, tensor content, winding, absence of dispersion in vacuum and restriction on memory are **assumptions**. A fixed number can encode an assumption even when no parameter is fitted. The calculation retains the original atmospheric, optical, noise and trajectory calibrations. In particular it has no common stellar equation of state.

## Phase and motion

Use geometric units with G = c = 1. In a stationary spherical vacuum choose the earlier responsive-mean solution outside the source. Use isotropic radius r, asymptotic time t and u = M/r with 0 ≤ u < 2. Supply and demand are 1 − u/2 and 1 + u/2. With the product tension assumption, the length factor h, lapse f and ray speed s are

    h = (1 + u/2)²
    f = (1 − u/2)/(1 + u/2)
    s = f/h
    E(m,p) = s √((hm)² + |p|²).

Differentiating at fixed canonical momentum gives the proper rate ∂E/∂m = f √(1 − b²), where b = |dx/dt|/s is the speed relative to a supported observer. A massless packet has speed s. Frequency ratios compare these same tags. The weak expansion has β = γ = 1. A boost of the time and space terms gives the current coefficient 2(1 + γ) = 4. A closed body's gravitational response agrees with its inertia if all binding and supporting energy enters that same tag. The monopole tests assume that identification. They cannot establish it from the exterior alone.

A grazing ray has impact parameter r/s. Its minimum is at u = 4 − 2√3. With areal radius R = rh this is R = 3M, and the critical impact parameter is 3√3 M. The score also covers sampling the areal radius at 32 cells per 2M with arbitrary grid offset. Transferring a shadow to an emission ring still needs an emission model. This spherical solution and the local kinematics have familiar GR and SR forms.

## What a memory can change

For a fixed periodic source, write the planar shear as a complex pair and the remaining axial component as a real value. The readout is linear. Restarting a clock must not change how a stored difference is delivered. In particular the third derivative of a periodic quadrupole must have zero mean. This restriction applies to the leading periodic term. Nonlinear gravitational memory and transients are outside this model.

Let the rotation applied after delay d be A(t,d). For the mean of every zero-mean input to stay zero, two equal opposite test pulses require A(t,d) to be independent of t. Continuous composition over consecutive delays then gives a constant angular velocity. A planar quadrupole turns twice per orbit. Requiring that winding, or equality at the circular harmonic for every delay, gives A(d) = exp(4π i d/P). These hypotheses eliminate a direction selector. They do not prove that the material must corotate. For a circular source the incoming signal has exactly this phase advance. Every normalized weighted sum gives the same outgoing harmonic, even with the historical one-quarter storage share and two stellar return times.

For a general time series the two-end rule sends (J(t) + A(d)J(t−d))/2 to the readout, with A = 1 on the axial component. Each path is causal. The omitted power relative to the mean of the input powers equals one quarter of the squared difference. The equal sum and difference channels together preserve the pair norm with the corresponding normalization. For the coherent source the calculation charges the radiated work, with interference, to the orbit. An unobserved complementary wave cannot also be counted as radiation from that same work. This is a leading energy prescription. An interior torque law and a dynamical account of heat are still needed.

For eccentricity e, mean anomaly M, true anomaly θ, k = √(1−e²), uₒ = 1 + e cos θ and a = −e sin θ uₒ², the normalized shear is

    J = (exp(2iθ) (a − 4i uₒ³), a/√3)
    W = mean |J|² = 16 k³ (1 + 73 e²/24 + 37 e⁴/96).

The angular quadrature of the two transverse components gives 2/5 times the squared norm in this convention. For separation scale L, reduced mass μ and Ω = 2π/P, the dimensional scale of J is μ L² Ω³/k⁵. Set L³Ω² = m₁ + m₂. Dividing the mean outgoing flux by the derivative of orbital energy with respect to log L gives −(2/3) times the fractional period change per unit time. For circular motion a specified co-rotating moment I reduces this derivative by 3 I Ω²/2. Stellar spin as a mechanical load remains distinct from the propagation of the shear.

For one signed prediction the endpoints have equal strength and d = 2L. These are fixed symmetric contacts. For a timing decision one can do more. Remove exp(2iM) from the planar component and call the resulting vector X. For any distribution of delays in phase units [0,D], the fractional loss equals

    E ||X(M−δ) − X(M−δ′)||² / (2W)
      ≤ Var(δ) mean |X′|² / W
      ≤ D² mean |X′|² / (4W).

The norm includes the average over the period, and δ and δ′ are independent draws from the same distribution. The bound uses the integral of the derivative and Cauchy–Schwarz. In the first two pulsars the entire resulting range preserves the timing comparison. For J0737 the two geometric endpoints bracket the timing band for every allowed response, assuming continuous dependence between them. For J2222 the central Shapiro calibration itself suffices. No such conclusion follows for negative weights, nonlinear mixing or long storage.

The earlier instantaneous tidal rule can match the average power and still fail closure. Write j = a − 4i uₒ³. The derivative at zero delay of mean exp(2iθ(M)) j(M−δ) is mean 2iθ′ exp(2iθ) j. Using dM/dθ = k³/uₒ² gives 7e². The derivative is nonzero for an eccentric orbit. The constant-rate transport commutes with differencing and preserves the zero mean exactly.
