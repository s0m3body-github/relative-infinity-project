# Can the primary take all the angular momentum?

[Protocol, measurements and thermal assumptions](protocol.md) · [Earlier uniform bound](../separation.md)

Use the Brown mass and radius rectangle, the overlapping original optical cuts, the full survey band and a common physical geometry for the two laws. Retain the K₁ intervals and inclination 84.4° ± 4.6°. Use the full 577 and secondary **tabulated** responses, the original single return as a pointwise control and both inertia coefficients 0.2. The cooler and common response exclusions remain in the [earlier certificate](../modes.json). A grid of 8, 16, 32 and 64 intervals per mass or radius is specified before running. The cells cover continua. A surviving cell is a candidate only.

## Necessary conditions

Let G be the prompt magnitude at zero spin-up, p the delayed power fraction, and [L,H] the measured range of magnitudes. Write f₁ and f₂ for the two positive terms in the [previous feedback formula](../separation.md). With independent spin-up fractions sᵢ ∈ [0,1] the feedback is F = f₁s₁ + f₂s₂. It follows directly by adding the two angular momentum derivatives at constant moments of inertia. The older assumption sets both fractions equal.

For an exact common rate Y, the prompt and delayed fits may use different spin-ups. Since Y = G/(1−Fᵍ) = pG/(1−Fᵈ) and Y ≥ L,

$$
F^d = 1-p + p F^g \ge \max(1-p,1-pG/L).
$$

Reject only cells with disjoint primary velocity windows, G > H throughout, or a required feedback larger than the maximum available. In a retained cell let D bound this maximum of two expressions **below**, and uᵢ bound fᵢ above. Necessarily

$$
s^d_{\rm common}\ge D/(u_1+u_2),\qquad
s^d_2\ge\max(0,(D-u_1)/u_2).
$$

Swap indices for the primary. Keep both conditions even if one becomes vacuous. For each positive lower bound S on a tracking fraction, a necessary condition on lag is ℓ ≤ C/(ηS), capped at one. Use the hottest allowed temperature in each sensitivity, smallest cell mass and smallest possible magnitude max(L,Gₗₒ). Take the union across retained cells. A zero lower bound permits the full lag range. This is a conservative outer envelope using luminosity at the **hypothetical common rate**. No second use of the survey as a new score is permitted.

## Enclosing every stellar phase

For one star tabulate Z(t) = Σ aⱼ exp(−i t Tⱼ) at the 65 × 65 mass and radius corners. Use the dimensionless frequency t = 2Ω√((R/c)³/(τm)), where τ is the fixed solar time, m is in solar units and R is the radius in metres. Compute interval phasors of every stored mode. No weight cutoff or normalization change is used. Retain the second moment M₂ = Σ aⱼTⱼ². The maximum and minimum frequency on each rectangle are at opposite corners. The linear interpolant of Z between them has complex error at most M₂ times the squared frequency width divided by eight. This follows by integrating the second derivative against the scalar interpolation kernel of one sign, since |Z″| ≤ M₂. Pad both Cartesian components by this error.

The amplitude is (3 + αZ₁ + (1−α)Z₂)/4 with α = m₂/(m₁+m₂). Replace α by its enclosing interval. Use both endpoints of α and both frequency endpoints of each interpolant. Every trilinear interpolant value is a convex combination of those eight corners. Bounding the norm at the corners with the component padding encloses the true power everywhere. Multiplication and divisions round outwards on a 96-bit dyadic grid. The material tables, masses in the specified intervals, period, solar time and original inertias are conditional inputs.

Check the interpolation against direct sums, require complete grid coverage, compare the archived common state under both spin decompositions and keep the original timing failures. For lag calibration the companion temperature is a model-dependent inference from the same light curve. A lower bound on lag or on present-day radiation efficiency would require independent evidence.
