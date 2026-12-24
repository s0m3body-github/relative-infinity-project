# What happens to a stored quadrupole while the star rotates?

## Failing test and competing assumptions

Keep the [2019 eclipse measurement and all cuts](../hermes.md), the [earlier survey](../README.md), the profile inertias, quarter of the amplitude, 294 and 97 tabulated modes, and the same angular momentum feedback. The original source emits a quadrupole with complex orientation Q(t) = exp(2i Ωt) in an inertial basis. After a delay τ, the return retains Q(t−τ). Under this hypothesis the stellar rotation does not alter the direction in which a stored signal is released. The 2012 velocity cap blocks the spectroscopic two-error fit. Preserve it as a regression case.

The proposed variant stores two components of a traceless tensor in an element of rotating matter. Read it in the element's axes at release. For aligned, rigid rotation with spin Ωᵢ, those axes rotate by Ωᵢτ during storage. The observable outgoing tensor term relative to Q(t) is

$$
e^{2i\Omega_i\tau} Q(t-\tau)/Q(t)
=\exp[-2i(\Omega-\Omega_i)\tau].
$$

A mere rotation of the coordinate axes must leave either law unchanged. For example, in axes rotating at ν, the rates of orbital phase and material rotation both lose ν. A signal retaining its inertial orientation must also be carried between the two bases at rate −ν. Test those identities, an independently rotated real two-by-two tensor, the wrong sign, doubled rotation, a missing factor of two, zero rotation, short and long delays, exact synchronism and a deliberately late full-cycle return. Under synchronism equality with the prompt result follows from normalization. Its observational interest is limited. The primary tests use **nonzero** lag.

The forcing frequency in the moving material is familiar from [Fuller and Lai](https://authors.library.caltech.edu/records/ypxzs-c8b41) and [Burkart et al., §§9.1–9.2](https://arxiv.org/pdf/1211.1393#page=13). The physical extension here is to carry a stored *orbital radiation amplitude* with the material. The tidal calculation alone does not establish that law. Assume a passive normalized port, fixed spherical mode periods, aligned axes, circular motion and a locally steady spin during each delay. The new rule specifies a rotation of the stored components. It leaves the source strength, orbital work and spin feedback formula as before. Rotational splitting, energy and angular momentum exchange with a real storage mechanism, and an independent torque model remain open.

## Matrix of tests

Keep the eight existing velocity targets with their GR zero-spin and GR fitted-spin geometries, the six mass/width examples at the prompt eclipse objective, and the twenty Gemini survey fits at the archived optical start with the all-spin objective. Each was already chosen using timing. Hold all 42 geometries fixed, including adverse controls. No fit or normalization is allowed during this experiment.

Let lag ℓᵢ = 1−Ωᵢ/Ω. First hold each spin-up sᵢ = Ω̇ᵢ/Ω̇ at the archived GR value and change only how the return rotates at 5% lag. For the all-spin examples use full tracking in this test. Then impose a separate constant spin ratio, so that sᵢ = 1−ℓᵢ. Try both stars at 1%, 5%, 10% and 20% lag. At 5%, turn off first one star's transport then the other's with spin and heat inputs unchanged. Carry prompt GR and the orientation-preserving quarter at the same spin-up in every case. No spin has been measured by this procedure.

## Bounds and independent checks

Use direct complex addition with separate inertial phase and material rotation. Check the coefficient using the independent outward-rounded trigonometric calculation on the difference of frequencies. Compare signed rates to the graph, annual, modulation and survey intervals. Preserve eight later and eleven adverse arrivals. Check a thermal requirement under prompt, complete radiation of dissipated heat, with the old and new central temperatures separately. In the [earlier budget](../../heating/protocol.md) substitute the actual profile coefficient kᵢ for 0.2. Test the torque on each star against its entire observed luminosity at the predicted rate. Passing this necessary condition leaves the torque and the non-tidal part of the luminosity undetermined.

For a constant ratio with independent lags in [0,L], obtain a continuous guarantee. Let uᵢ be 2Ω times the stellar dynamical time, wᵢⱼ ≥ 0 the archived weights, and Tᵢⱼ the dimensionless delays. The real part of each transported response is at least

$$
\sum_j w_{ij} - (L u_i)^2 \sum_j w_{ij}T_{ij}^2/2.
$$

This follows from cos z ≥ 1−z²/2. Bound its modulus above by the actual weight sum. Combine the two real lower bounds with the three-quarter prompt term before squaring. For a common maximum lag use feedback between (1−L)f and f. Bound heat with sᵢℓᵢ ≤ L(1−L) for L ≤ 1/2 and the largest rate. Carry all roundoff outwards. Test L at 1%, 2.5%, 5%, 10% and 20%. A failed guarantee leaves open the individual point cases. The guarantee covers the stated archived spectra and each fixed geometry. It does not cover arbitrary spectra or geometries.
