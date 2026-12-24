# What if ordinary elastic strain pays for the repair?

24 December 2026 · [Energy model](balance.md) · [Measured and modelled inputs](earth.json) · [Response histories](memory.md)

The strongest trial sets B equal to the entire rest energy of the object. Estimate a mechanically motivated alternative for Earth. Suppose the residual logarithmic mismatch x is carried as a small **elastic** radial strain. Prescribe the mismatch at the surface and let the interior come to mechanical equilibrium. This costs energy only if some process actually imposes a relative strain. If every local equilibrium length and every radius follow the same factor freely, the elastic strain is zero. A homogeneous rescaling of the coordinates is a second zero-work control.

Use the [ObsPy 1.4.2 isotropic PREM table](https://github.com/obspy/obspy/blob/1.4.2/obspy/taup/data/prem.nd) as a material calibration, checked against the [current table](https://raw.githubusercontent.com/obspy/obspy/master/obspy/taup/data/prem.nd) at collection. Archive the tabulation unchanged as [prem.nd](prem.nd). The [seismic model](https://doi.org/10.1016/0031-9201(81)90046-7) is a spherical approximation. The table uses an isotropic crustal surface and gives depth in km, wave speeds in km/s and density in g/cm³. Convert to SI. Retain each density jump and the liquid outer core. The last two columns do not set a relaxation time here.

For a layer with density ρ and wave speeds vₚ and vₛ, set G = ρvₛ² and K = ρvₚ² − 4G/3. Here G denotes shear modulus. Use the independent laboratory Newton constant only in the conversion from nominal GM to present mass. With shell volume V and uniform radial strain x the energy is K V (3x)²/2. Hence b = 9 V K_eff/(M c²) for the sphere with its effective bulk modulus. Do not adjust b to heat or clock data.

## Two radial solutions

Let s = (r/R)³ and y = u(r)/r for a small radial displacement. Inside each homogeneous layer u = A r + B₁/r². Require regularity at zero, continuity of displacement and radial traction, and y = 1 at the surface for the normalized calculation. Given the effective core modulus k and an enclosing shell of bulk modulus K, shear modulus G, and core volume fraction p, matching the traction 3KA − 4G B₁/r³ gives

    k_new = K + p (k−K)(K+4G/3)/(K+4G/3+(1−p)(k−K)).

Independently minimize the total energy over the interior y values. For endpoints a and d in volume coordinate, the exact layer energy divided by 6πR³ is

    [K(d y_d−a y_a)² + (4G/3)a d (y_a−y_d)²]/(d−a).

Eliminating the internal nodes yields the same effective modulus. Compare with uniform strain as a trial upper bound and zero shear as a lower control. Verify that subtracting a free unit dilation at all radii costs zero for the uniformly dilated profile. The restoring force for a radial displacement is radial and adds no torque.

Use successive radial subdivisions of each interval. Compare interpolation of the speeds and density before forming moduli against interpolating the moduli directly. Preserve both limits and the original masses. Require agreement of the two elastic solutions within 10⁻⁸ relative and check the last two refinements to 10⁻⁵. These resolution checks only concern the input table and the linear elastic model. The two interpolations can differ even after refinement.

## A conditional prediction

At the same one-year response and complete prompt thermal release that exceeded 51 TW for b = 1, predict less than 10 MW at each expansion input for all three elastic geometries. Keep the much slower relaxation trials, delayed and retained heat. Restrict a small-strain interpretation to |x| ≤ 0.001 as a declared diagnostic, without discarding the other results. The weighted thermal source uses one common τ at all radii. Its thermal residence is a separate assumption.

Seismic-frequency moduli are a scale for ordinary compression. Viscoelastic flow, the hydrostatic background and changes in self-gravity could change the geological response. Neither an invisible energy supply nor the response of the optical clock follows from elasticity. Earth cannot supply a measured modulus for the Sun or a pulsar. Keep those tests separate.

## All response times

The [first comparison](elastic_results.json) retained a failed two-layer control. One free interface leaves a single equation and the library solver rejected the empty off-diagonal. The corrected calculation handles zero or one unknown directly. All four tests passed on D1. The [independent audit](ceiling_results.json) keeps the first flag and extends both profiles to 40,960 layers. The largest change in the three coefficients was below 2.14 × 10⁻⁹ relative to the 20,480-layer solution.

For 0 ≤ m ≤ 1 and lookback at most T = 4 billion years the matter-only solution bounds H from above at given H₀. This follows by comparing H′ = −1.5(H²−(1−m)H₀²) backwards in time. Use the higher expansion input increased by twice its uncertainty and take Hmax = H₀/(1−1.5H₀T). Assume 0 ≤ xᵢ ≤ τHmax, zero initial heat and a history with 0 ≤ x ≤ 0.001 throughout. The solution of x′ = H − x/τ stays below τHmax by positivity of the exponential response. Thus x²/τ ≤ 0.001 Hmax independently of τ. Multiplying by the uniform-strain upper bound on B gives a power ceiling. A nonnegative thermal delay kernel of integral at most one cannot increase a uniform upper bound.

In the continuum profile the uniform-strain coefficient is 36π∫K(r)r² dr. Each interpolated density and speed is linear between tabulated radii, so the integrand is a polynomial of degree at most five, also true with linear modulus interpolation. [The audit](ceiling.py) uses the five-point closed Newton–Cotes rule with rational data, retaining jumps and using π < 22/7 in the upper bounds. The ceilings are 19.83114 and 19.83256 TW rounded upwards. These statements concern the imposed linear mismatch model under all the listed hypotheses. The archived grid instead marks small strain at the current epoch alone.
