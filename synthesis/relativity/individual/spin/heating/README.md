# J0651 — can the companion absorb the required torque?

**Scope of the 5.78% result.** It uses the two historical inertia coefficients of 0.2. The [matched-profile comparison](../inertia/README.md) instead takes the primary's coefficient from the stellar interior that provides its delay. In that case the two laws cannot attain the same rate at fixed geometry, even with no heat constraint. Both questions use the same measured survey interval.

**The two orbital clocks can agree exactly inside the measured survey interval only with very different spin-up assumptions.** The secondary must participate even if the primary spins up at the maximum allowed rate. A heat balance then gives a possible test of the secondary's rotation. The limit depends on how quickly the star radiates tidal heat.

[Assumptions and sources](protocol.md) · [Continuous bounds](cover.md) · [Radius perturbation](radius.md) · [Keck test](rotation.md) · [Run record](../../../../../repo/continuity/individual-parity.md)

## Two different timing questions

Use the original J0651 survey band [−9.52250, −8.45574] in units of 10⁻¹² s/s. Keep one physical geometry under both GR and the fixed-quarter delayed law, the Brown mass and radius constraints, the original projected-velocity cuts and both inertia coefficients 0.2. The delayed calculation transfers stellar model 577 away from its native mass. That material assumption remains open.

The [replay](replay.json) uses every one of the 294 primary and 97 secondary mode weights directly on the same [120 optical fits](../profile.md). The rows concern different groups of forty timing-selected fits. They share data and carry no independent success count.

| Question at the archived geometry | Single return per star | All tabulated modes |
|---|---:|---:|
| Can both predictions enter the survey band using one shared spin-up fraction? | 40/40 | 40/40 |
| Can both attain one identical rate somewhere in the band with separately chosen spin-ups? | 40/40 | 40/40 |
| Can both attain exactly the measured central rate with separate spin-ups? | 40/40 | 21/40 |

For example, the five-pixel fit with extra modulation allows −8.787084 at spin-up fractions 0.0000982 for GR and 0.9999068 for the delayed law. The common rate passes the eight later arrivals (χ² 11.59 against 15.51) and fails the eleven adverse eclipses (28.47 against 19.68). The earlier [five-pixel Roche miss and alternative seven-pixel result](../../README.md) remain on record.

All 19 lost central examples came from the optical start. A [one-coordinate check](radius.json) recovered all 19 by **increasing** the secondary radius by 0.000003202–0.000003282 solar radii, less than 0.33% of one quoted radius error. Both velocities, both masses and the other light-curve parameters stayed fixed. Reversing the step recovered zero. The change added 0.29–0.85 in optical χ². The resulting excesses over unconstrained light fits were still 67.77–256.74. These are achieved costs for inverse solutions. They provide no lower bound on the best possible cost. The previously passing optical case and all twenty interval starts remain controls.

## The spin-up required for exact agreement

Let sᵢ = Ω̇ᵢ/Ω̇ be each star's secular spin acceleration relative to the orbital acceleration, constrained to [0,1]. Assume constant moment of inertia. In the exact equality question allow different spin-ups under each radiation law, keeping the geometry and delayed response fixed. The following conservative bounds use an [outward-rounded enclosure](cover.json) of the entire allowed range. The table rounds lower bounds down and lag ceilings up.

| Subdivisions per mass and radius | Minimum delayed s if shared by both stars | Minimum delayed s₂ if independently assigned | Maximum secondary lag at 9,700 K, independent sᵢ |
|---:|---:|---:|---:|
| 8 | 0.8677 | 0.5153 | 8.61% |
| 16 | 0.9012 | 0.6443 | 6.75% |
| 32 | 0.9181 | 0.7077 | 6.03% |
| 64 | 0.9252 | 0.7337 | 5.78% |

At the finest resolution 125,937 of 16,777,216 cells remain possible. Feasibility still needs an example. The delayed primary needs s₁ ≥ 0.8961 even if the secondary tracks fully. Weighting each star by its positive contribution to orbital feedback, the delayed mean exceeds the GR mean by more than **0.921**. The earlier [0.704 bound](../modes.md) allowed equality outside the survey and used a wider enclosure of the spectral response. Neither bound applies when both predictions merely have to enter the error band.

To see the last step, let f = f₁+f₂ be the maximum feedback, F the assigned feedback and p the delayed power fraction as in the [cell calculation](cover.md). The weighted spin-up mean is F/f. Since equal rates require 1−Fᵈ = p(1−Fᵍ) with Fᵈ ≤ f, subtraction gives

$$
\frac{F^d-F^g}{f} = \frac{(1-p)(1-F^d)}{pf}
\ge \frac{(1-p)(1-f)}{pf}.
$$

The right side decreases in both p and f on (0,1). The calculation substitutes cell upper bounds for both, rounds down and takes the minimum over surviving cells.

## What temperature adds

The lag ℓᵢ = 1−Ωᵢ/Ω describes rotation speed. Under the [torque and heat assumptions](protocol.md), temperature constrains the product η sᵢ ℓᵢ, where η is the fraction of tidal heat that must emerge now. At the central Brown inputs and central observed rate the secondary budget is 0.026449–0.026463, versus 0.68379–0.68414 for the primary. The emitting radius cancels the inertia radius in this budget. The radius still enters the orbital feedback and the delayed response.

Allow all luminosity to come from tides, solid rotation, aligned axes and prograde subsynchronous spins. For an exact common rate anywhere in the band the following are upper bounds on the **secondary** lag.

| Secondary temperature | Heat emerging now | Equal s within a law | Independent sᵢ |
|---|---:|---:|---:|
| 8,700 K | All | 3.01% | 3.74% |
| 9,700 K | All | 4.64% | 5.78% |
| 9,700 K | Half | 9.28% | 11.55% |
| Either | No lower limit | Unconstrained | Unconstrained |

[Hermes et al.](https://arxiv.org/pdf/1208.5051#page=4) inferred 8,700 ± 500 K with a cooling model and eclipse light ratios. Applying it throughout the mass range adds an assumption and reuses some optical evidence. A measured lag above 5.78% could challenge this specific route to equal decay rates if all the heat must emerge promptly. No lag has been measured here. At zero lag the thermal condition alone leaves spin-up free. No existing GR/SR score changes.

## Can the spectra distinguish a lag this small?

**The archived Keck magnesium pixels lack the sensitivity under the stated line model.** The [rotation comparison](rotation.json) uses the same weighted pixels as the [velocity test](../../../../../gravity/compact_binary/j0651/secondary/quadrature/README.md) and reproduces its signed orbital contrasts. It assigns a strong fixed absorption line to the secondary at 3.7% of the light. The five- and seven-pixel Gemini geometries give projected synchronous speeds 75.33 and 75.03 km/s. The proposed 5.78% lag changes the projected speed by 4.35 and 4.34 km/s respectively.

The entries below combine the two disjoint magnesium groups and available nights within a reduction. A distance of one means one unit in the archived diagonal noise metric. It is a sensitivity benchmark. Each row is an alternative treatment of the same observations. The first two columns are direct simulations on the five-pixel geometry. The last two use a [derivative bound](rotation.md) valid for any common orbital speed and every allowed radius and inclination under these assumptions. Bounds are rounded up and use floating-point detector inputs.

| ESI reduction | 5.78% lag | No rotation vs synchronous | Upper bound at 5.78% | Upper bound for no rotation |
|---|---:|---:|---:|---:|
| Original | 0.000513 | 0.00461 | 0.00627 | 0.109 |
| Wider extraction | 0.000402 | 0.00362 | 0.00502 | 0.087 |
| Quadratic continuum | 0.000524 | 0.00471 | 0.00656 | 0.114 |
| Broader intrinsic lines | 0.001632 | 0.01466 | 0.02271 | 0.393 |
| Closer to quadrature | 0.000419 | 0.00377 | 0.00502 | 0.087 |
| Lower extraction, one night | 0.000141 | 0.00127 | 0.00195 | 0.034 |

For the original five-pixel geometry the real-data contrast χ²(lag)−χ²(synchronous) is +0.000631. On the first night the Mg II pixels still favour faster rotation after either synthetic signal is added. On the second night they favour slower rotation after either addition. This is poor discrimination. The two integration orders differ by less than 8.2 × 10⁻¹⁴ in the recorded per-night rotation statistics.

This test assumes fixed Gaussian blends, a uniformly bright spherical disk, fixed extraction weights, aligned rotation and a particular line area. It cannot exclude a different spectral tracer or measure either star's spin acceleration. Further work needs independent evidence on the torque, the secondary's light or the thermal delay. Repeating these same reductions cannot supply that evidence.
