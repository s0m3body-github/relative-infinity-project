# J0651 — one stellar profile for two physical effects

**The stellar model that delays the radiation also limits how much orbital angular momentum can go into stellar spin.** Using its own inertia rules out exact agreement with prompt GR at a common geometry, even if the two explanations can assign different spin-ups. The observed survey accepts a band of decay rates, so exact agreement is a stronger question than experimental parity.

[Assumptions and proof](protocol.md) · [Continuous bounds](limit.json) · [Optical questions](survey.md) · [Run record](../../../../../repo/continuity/individual-parity.md)

The [next experiment](diagnostics/README.md) checks whether the stored signal keeps its direction in the star's rotating material. It preserves the original inertial orientation as a control, then removes the use of timing in choosing the stellar geometry.

## Which assumption made equality possible?

Keep one quarter of the outgoing amplitude in the delayed material response. Hold the orbit, survey, law of spin feedback and primary's 294 tabulated modes fixed. The previous [thermal diagnostic](../heating/README.md) retained both historical inertia coefficients of 0.2. The new comparison takes the coefficients from the same spherical interiors that provided the oscillations. Use each assignment for **both** the prompt and the delayed calculation. Each star can spin up anywhere from zero to the full orbital angular acceleration.

An independent integration using only the masses between spherical faces, including printed rounding, brackets the axial moment I = kMR². The other column uses the archived density integral.

| Model | Shells | Mass-shell bounds on k | Density value |
|---|---:|---:|---:|
| 577, hot primary | 2,707 | 0.0668769–0.0670148 | 0.0669461 |
| 581, cooler control | 2,829 | 0.0844841–0.0846515 | 0.0845679 |
| 582, cooler control | 3,205 | 0.0893855–0.0895597 | 0.0894728 |

The nominal companion has k = 0.2045999. The large change is in the primary. The [evolutionary model](https://zenodo.org/records/2634020) supplies an independent structural input, conditional on rescaling a 0.1967-solar-mass star to the Brown range of 0.217–0.277 solar masses. The star's true inertia is unmeasured.

[Replaying the same 120 physical states](replay.json) with all 391 tabulated modes and no refit changes the following decisions. Each row represents a separate set of forty inverse solutions using the same optical exposures.

| Question | Historical inertias | Profile inertias |
|---|---:|---:|
| Both inside the band at one common spin-up | 40 | 22 |
| One identical rate in the band, allowing separate spin-up | 40 | 0 |
| Both at the survey centre, allowing separate spin-up | 21 | 0 |

For instance, the five-pixel extra-modulation example that gave −8.787084 for both laws now leaves a gap of at least 0.23945 in units of 10⁻¹² s/s between the closest rates. Its maximum orbital feedback falls from 0.05109 to 0.02449. The thermal limit of 5.78% applies to the historical branch only. With the profile inertias the equal-rate hypothesis fails before any temperature or heat-transport assumption is needed.

## Why changing the companion's phase cannot rescue equality

At each common geometry take the fastest possible delayed decay and the slowest possible GR decay in magnitude. Their ratio is bounded by the power transmission divided by one minus the largest fractional spin feedback. The [calculation](limit.py) lets the secondary contribute **any** complex return of modulus at most one, with a small allowance for tabulation. It uses no restrictions on its phase, number of modes or delay times. The bound assumes the specified hot-primary spectrum, constant moments of inertia and normalized linear response. Other couplings, secular changes in moment of inertia and faster spin-up are outside its scope.

The upper bounds below are rounded up. The velocity column also requires compatibility with the primary velocity windows. A number below one excludes equality throughout that family. A number above one leaves the question open unless a separate example exists.

| Inertia inputs, primary and secondary | Full Brown box | With velocity cuts |
|---|---:|---:|
| Density values, 577 and index 1.5 | 0.982713 | 0.980396 |
| ≤0.07 and ≤0.205 | 0.983435 | 0.981064 |
| ≤0.07 and ≤0.18 | 0.981437 | 0.979031 |
| ≤0.14 and ≤0.18 | 0.997464 | 0.993783 |
| ≤0.07 and ≤0.4, any outward-decreasing spherical companion density | 0.999301 | 0.997216 |
| ≤0.07 and ≤2/3, even a surface shell | 1.021845 | 1.020185 |
| Historical 0.2 and 0.2 | 1.013321 | 1.008506 |

For the velocity-constrained case, if the secondary coefficient is at most 0.205, equality requires a primary coefficient above **0.1591**. Conversely, if the primary coefficient is at most 0.07, equality requires a secondary coefficient above **0.4329**. The first is far outside the shell range for profile 577. The second exceeds the uniform-sphere value 0.4. The most permissive surface-shell test shows the limit of this argument.

The smooth-density conclusion needs resolution. At 16 cells per coordinate the full-box ratio bound with secondary k ≤ 0.4 was 1.000439. It fell below one at 32 and stayed below at 64, 128 and 256. The final calculation covers 16,777,216 three-dimensional cells and includes the entire secondary radius range analytically. Of these, 8,856,576 could meet the velocity cuts. These are outer counts.

## What a more precise clock could decide

At fixed shared geometry with the density inertias and velocity cuts, the delayed magnitude must be **at least 1.96% smaller** than the GR magnitude. A symmetric timing band with fractional half-width below **0.989%** could therefore never contain both. With the more conservative pair of caps 0.07 and 0.205 the corresponding sufficient precision is 0.955%. The [present survey](../../README.md#j0651--preserve-the-harder-calibration) accepts −9.52250 to −8.45574 in units of 10⁻¹² s/s.

An independent geometry matters. If each explanation can select different masses and radii within the optical errors, this bound alone does not distinguish them. The [Gemini comparison](survey.md) addresses that uncertainty. The original shared eleven-eclipse failure, 0.2 examples and alternate mass-dependent delay law retain their own scores.

## If each law chooses its own optical fit

**The delayed law still falls short of the survey centre under the Brown inputs.** The [absolute bound](ceiling.md) combines the maximum zero-spin GR magnitude, 9.064911 rounded up, with the ratio bound. With the velocity cuts and profile inertias the delayed magnitude cannot exceed **8.887194**, even allowing any normalized secondary phase. The centre is 8.986714. The signed model-minus-observation residual is therefore at least **+0.09952**, in units of 10⁻¹² s/s. Without either velocity cut the bound is 8.908198. These bounds refer to the unchanged period, primary response, inertia and orbital calibration.

If a future timing interval kept the original centre, a fractional half-width below 1.107% would exclude this version even if each law selected its own geometry. This question differs from the earlier 0.989% condition for an arbitrary centre but one common geometry. The present band is wider. With the looser inertia caps 0.07 and 0.205 the delayed ceiling is 8.893256. The 0.2 control leaves the centre open.

The [200 fits](fits.json) span twenty instrument and brightness choices, five questions and two starts each. All twenty settings admit a joint survey fit and an example valid for all spin-ups with the tabulated spectra. All twenty admit GR at the centre. The table gives achieved excess optical χ² above the free solution within each nominal reduction. A smaller value is better. These are upper bounds on minimum costs. No likelihood statement follows.

| Gemini aperture and brightness | Both fit at one spin-up | Both fit for every spin-up | Prompt GR at the centre |
|---|---:|---:|---:|
| 5, Roche | 0.209 | 1.994 | 0.204 |
| 7, Roche | 0.001 | 1.848 | 0.001 |
| 5, extra modulation | 0.175 | 1.319 | 0.175 |
| 7, extra modulation | 0.105 | 1.485 | 0.105 |

The unconstrained seven-pixel Roche fit previously passed at full tracking using k = 0.2. With the matched inertias its delayed prediction is −8.37437 and its GR prediction is −8.91309. Only GR passes here. The five-pixel free Roche fit still misses with both. Allowing the optical fit to move after imposing the survey recovers feasibility. Keep the two original readings separate from these adjustments.

For example, the five-pixel Roche all-spin fit gives K₁ = 623.710 and K₂ = 329.021 km/s. The masses are 0.27700 and 0.52510 solar masses. The predicted rates run from −8.455748 to −8.694025 for the delayed law and from −8.999289 to −9.252882 for GR. The slowest delayed rate is very close to the slow survey edge. The eight later eclipse scores at the outer endpoints are 10.96 and 12.68, both below 15.51. The eleven adverse scores are 28.47 and 28.52, both above 19.68. A separate five-pixel fit gives −8.986714 for GR and −8.442808 for the delayed model at the same spin-up.

Both starts for the two remaining questions failed to converge across all twenty settings. The [independent calculation](ceiling.json) explains each failure.

* Matching the survey centre with the delayed model violates the absolute ceiling above.
* Requiring every admissible completion of the seven carbon/oxygen modes and all spin-ups is stronger than testing the specified 97-mode companion. At least one allowed completion at zero spin-up gives a magnitude no greater than 8.24404 at each geometry with the velocity cuts. The accepted band begins at 8.45574. No guarantee for the whole family is possible. The adverse completion need not describe the actual star.

These are results for one calibration of one binary. The earlier conditional successes, material exclusions and published simulator decisions all stand. The [external timing study](hermes.md) uses additional readings and keeps alternative optical inputs separate.

## Can the 2019 eclipse measurement separate the laws?

**The answer depends on the optical calibration.** The [2019 eclipse graph](https://files.speakerdeck.com/presentations/8517485f847e40029f872d11760c1acd/slide_15.jpg) gives −9.090 ± 0.023 in 10⁻¹² s/s. With two quoted errors allowed on each optical input, prompt GR with spin feedback can reach the centre under all three calibrations. The fixed-quarter model with profile inertias reaches the two-error timing band only under the spectroscopic calibration. This conclusion allows each law to select its own geometry. The calculations assume zero external timing correction.

The [source record and comparison protocol](hermes.md) distinguish the [spectroscopic primary mass](https://files.speakerdeck.com/presentations/8517485f847e40029f872d11760c1acd/slide_12.jpg) of 0.261 ± 0.010 from the [light-curve primary mass](https://files.speakerdeck.com/presentations/8517485f847e40029f872d11760c1acd/slide_14.jpg) of 0.252 ± 0.010 solar masses. The other updated inputs are identical between these tests. The new secondary temperature of 10,370 ± 360 K is distinct from the older thermal calibration. No temperature enters this feedback bound. At the central spectroscopic masses the zero-spin GR magnitude is 8.33221. The authors report 8.34 ± 0.65. Achieving the observed centre below requires adjusting parameters.

### Results with two optical errors allowed

The two-error eclipse band is [9.044, 9.136] in magnitude. A positive signed residual means the predicted decay is too slow. The table gives attained signed rates and separate upper bounds on all possible delayed magnitudes. Only the last column relaxes the companion spectrum to an arbitrary normalized return.

| Calibration | GR example | Delayed example | Delayed magnitude at most | Any companion phase, at most |
|---|---:|---:|---:|---:|
| Earlier Brown | −9.09000 | −8.84157 | 8.853991 | 8.885088 |
| Updated light curve | −9.09000 | −8.70038 | 8.729398 | 8.743820 |
| Updated spectroscopy | −9.09000 | −9.06061 | 9.061066 | 9.076566 |

Sources for the numerical comparisons are the [paired examples and signed residuals](hermes-examples.json), [six continuous bounds](hermes-limits.json), [adaptive spectroscopic bound](hermes-edge.json) and [refined optical limits](hermes-conditions.json). All upper bounds displayed above round outwards. For the Brown and updated light-curve boxes even the unrestricted companion would require a negative apparent-minus-intrinsic correction of magnitude at least 0.15891 and 0.30018 respectively to reach the lower eclipse edge. These are required corrections, with no assertion that they occur. With both historical inertia coefficients of 0.2 the Brown example gives −9.08158, within one error. With the updated light curve even the 0.2 upper bound is 8.958464.

Allow only **one** optical error on each input and both laws miss the two-error eclipse interval under all three calibrations. GR upper bounds for Brown, updated light curve and spectroscopy are 8.651348, 8.658566 and 9.015797. The corresponding bounds for the delayed model are 8.107763, 8.160509 and 8.515232.

### A close look at the spectroscopic exception

The delayed example has primary and secondary masses 0.2809999 and 0.53825945 solar masses, radii 0.03414001 and 0.01385000 solar radii, inclination 84.30001°, projected speeds 629.49994 and 328.63226 km/s, and full spin tracking. Its signed eclipse residual is +0.029388. The same geometry and spin give −9.52686 in GR. Conversely, a GR example at −9.09000 gives −8.56087 in the delayed law. Its primary mass is 0.27287494 and its tracking fraction is 0.50035. The fits answer an existence question. They share neither a geometry nor a statistical weight.

The eight later arrivals give χ² = 12.20 for the delayed example, below 15.51. The eleven adverse eclipses still fail at 28.49 against 19.68. Every paired example retained the eleven-eclipse failure.

The initial 64-division calculation left a delayed upper bound of 9.092140. The [adaptive calculation](edge.py) uses the fact that the projected primary speed rises with secondary mass and falls with primary mass. Bisection at maximum primary mass and minimum inclination gives secondary mass ≤ 0.538264 solar masses. Both masses increase the zero-spin rate. Bound it at their high corner, keep the full frequency panels for the two radii and bisect all four coordinates where necessary. All 4,256 cell visits were accounted for and the independent direct example was enclosed. With the specified spectra the bound falls below the one-error edge of 9.067. The gap was small enough to warrant a [last-digit and optical sensitivity check](conditions.md).

### Which inputs are compulsory?

The [refinement](conditions.py) encloses only the part of each frequency panel that the optical cell can reach. It brackets the largest delayed magnitude with both specified spectra between **9.060612 and 9.061066**. The first number comes from a direct example rounded down. The second covers the full two-error spectroscopic box with independent spin-ups. At the printed one-error edge, the remaining deficit is at least 0.005934. Allowing half a last digit on both printed timing numbers lowers the edge to 9.066 and still leaves a deficit of at least 0.004934. Even a free companion phase misses the central value. Its one-error status is unresolved.

The table gives necessary ranges for the **two-error eclipse** fit. Each row encloses a projection of every feasible state. The outer bounds can include infeasible values, and combinations of entries need not work together. The second column uses the specified 294 and 97 modes. The third allows any normalized companion return. Both use the same inertias.

| Input | Tabulated companion | Unrestricted companion phase |
|---|---:|---:|
| Primary mass, solar masses | 0.28037–0.281 | 0.28006–0.281 |
| Secondary mass, solar masses | 0.53621–0.53827 | 0.53553–0.53827 |
| Primary radius, solar radii | 0.03414–0.03474 | 0.03414–0.03520 |
| Secondary radius, solar radii | 0.01253–0.01385 | 0.01253–0.01385 |
| Primary projected speed, km/s | 628.15–629.50 | 627.70–629.50 |
| Secondary projected speed, km/s | 328.06–330.67 | 327.78–330.86 |
| Feedback-weighted spin-up, fraction of orbital acceleration | ≥0.9250 | ≥0.8573 |
| Primary spin-up alone | ≥0.8536 | ≥0.7199 |
| Secondary spin-up alone | ≥0.8464 | ≥0.7084 |

The bound on the weighted mean uses each star's contribution to orbital feedback. It constrains angular acceleration. A rotation speed or a temperature does not measure it directly. The secondary radius remains unconstrained beyond its input interval. At 32, 64 and 128 divisions the weighted lower limits round down to 0.9093, 0.9181 and 0.9250. The calculation visited 34,960 cells. Eight reached maximum depth before the requested numerical target for the unrestricted companion. Their entire upper bounds remain in the result. The quoted limits include them.

### One earlier velocity measurement changes the verdict

Hold the updated spectroscopic masses, radii and inclination ranges fixed. Change only the primary velocity cut. [Hermes et al. 2012, §3 and Table 1](https://arxiv.org/pdf/1208.5051#page=2) give a corrected semi-amplitude of 616.9 km/s. The paper applies a 2.3% exposure correction and distinguishes the formal error 3.5 from the adopted Monte Carlo error 5.0 km/s. The adopted two-error cap is **626.9 km/s**. The [2019 presentation](https://files.speakerdeck.com/presentations/8517485f847e40029f872d11760c1acd/slide_12.jpg) gives 617.9 ± 5.8 km/s, raising that cap to **629.5 km/s**. Use these as alternative reductions. Their independence is unknown.

The 2012 cap excludes the entire delayed two-error fit. Even allowing both last digits of the eclipse measurement to vary and the companion to return any normalized phase, every fitting state requires **K₁ > 627.70 km/s**. The corresponding 2019 cap leaves a small overlap and the direct example demonstrates feasibility there. The [independent Keck errors](../../../../../gravity/compact_binary/j0651/secondary/README.md) are wider.

The [paired comparisons](hermes-velocity.json) test both velocity centres, the adopted one- and two-error upper edges for each, and the two formal 2012 edges. Speeds are evaluated 0.00001 km/s below each target to stay within the bounds. All other inputs use the same two-error spectroscopic calibration. The [search](velocity.py) varies masses, inclination and spin-up, and rechecks the signed rate and velocities by outward rounding. These examples were selected using the eclipse measurement.

| Primary speed in km/s | GR spin-up fraction | GR rate | Delayed rate at identical inputs |
|---|---:|---:|---:|
| 616.89999 | 0.966037 | −9.090000 | −8.578226 |
| 621.89999 | 0 | −9.088624 | −8.581548 |

The second example has masses 0.2806874 and 0.5238777 solar masses, both central radii and inclination 86.3°. Its GR residual is +0.001376, within one timing error even without spin feedback. The delayed entry in each row is a point comparison. The exclusion of every other delayed fit below the 2012 cap follows separately from the continuous bounds. With the new cap the direct search reaches −9.06061291 for the delayed law.

### Other timing readings

The [ellipsoidal modulation](https://files.speakerdeck.com/presentations/8517485f847e40029f872d11760c1acd/slide_16.jpg) gives −9.122 ± 0.070. The same spectroscopic delayed example is within one error of this reading. Both other two-error optical boxes remain below its two-error lower edge of 8.982 even for an arbitrary companion. In the narrower one-error spectroscopic box GR can give −9.00365, within two errors of the modulation alone.

On a Julian year, the annual magnitudes convert to 9.090679 ± 0.022815 and 9.123000 ± 0.069714. The first central value differs from the graph by slightly more than rounding both prints explains, although by less than 3% of the graph's quoted error. Both versions are retained. The classification of the examples and exclusions above is unchanged.

These are retrospective tests of preliminary [conference results](https://speakerdeck.com/jjhermes/a-0-dot-3-percent-measurement-of-orbital-decay-in-the-12-dot-75-min-wd-plus-wd-j0651-plus-2844). The clocks overlap, the joint optical covariance is missing and a timing correction could matter near the boundary. The widths define marginal rectangles. There is no joint significance estimate and the parity register is unchanged.
