# GR/SR parity, one experiment at a time

**[23 December review of the same inputs](../../consolidation/world/status.md)** Both preparations retain the decisions below. The new review separates central predictions from range overlaps, checks four free-fall references outside the selection and identifies matched binary settings where temporary storage changes the verdict.

22 December 2026 · [Fixed comparisons](protocol.md) · [Scheduled runs and handoff](../../../repo/continuity/individual-parity.md) · [Original register](../../consolidation/ledger.json)

This study asks whether each calibrated measurement that GR or SR explains has a working Hajduch implementation. Within an experiment we hold the readings, external inputs, errors and acceptance rule fixed. We preserve every failed version and identify which change recovers the observation. The [subsequent refactor](../../consolidation/world/README.md) checks a shared energy and transport rule against these comparisons.

## Result in both preparations

The [experiment-level audit](tide/coverage.json) verifies an implementation for **all 62 whole cases and 19 separately scored components** in the project's GR/SR selection. The additional Brown calibration is **conditionally covered**. No separate implementation has been credited as a success of one common theory.

The [finite tidal measurement](tide/README.md) recovers the original J0651 example without changing the masses, zero spin, stellar profiles, return times or stored quarter. Projecting shear onto the local tidal direction changes the derivative from −6.630 to an interval of [−8.931, −8.918] in units of 10⁻¹² s/s. GR gives −8.931. The inherited masses were selected using the survey. At central Brown masses both miss.

The [completed optical study](spin/inertia/diagnostics/recovery.md) gives a separate check on the agreement. The finite rule covers every GR timing pass in 320 full optical fits and 1,280 fits with whole orbits withheld. The nominal five-pixel and seven-pixel fits still give different survey decisions. The brightness measurements do not identify a unique companion speed.

## Earlier tests on the J0651 eclipse clock

The [surface rotation test](spin/inertia/diagnostics/rotation-results.md) changes the nominal seven-pixel Brown verdict. Holding the timing spin at 95% while changing the optical spin from 100% to 95% lowers the fitted companion speed from 331.56 to 330.24 km/s. GR and rotating storage both lose their preliminary clock match. The [paired speed experiment](spin/inertia/diagnostics/inject.md) tests what these exposures could resolve under specified noise and surface assumptions.

The [held brightness experiment](spin/inertia/diagnostics/brightness.md) separates the velocity ratio from the common velocity scale. At fixed geometry the five-pixel Roche fits penalize the clock-selected speed. Allowing one additional brightness coefficient shared across filters removes this difference. [Refitting the geometry](spin/inertia/diagnostics/next.md) also removes it in the nominal comparison without a stellar box.

[Fault isolation across velocity, clock, stellar rotation and eclipse shape](spin/inertia/diagnostics/README.md) found a strong dependence on how the star carries the stored signal. Changing this one assumption recovers the tighter eclipse rate at selected geometries. None of the 260 frozen optical fits combines the updated spectroscopic constraints with that rate at the tested 95% spin ratio. Keep the existing decisions below.

## What the evidence covers

The [replay](original.json) matches every selected decision in both preparations of the published 261-case edition. The project's wider relativity selection contains the following targets.

| Unit of comparison | Published decisions | Additional evidence from this review |
|---|---|---|
| 62 whole cases | 49 direct, 12 covered by a successor, 1 open | The alternating exterior also covers the remaining shadow target under its original two intervals. |
| 19 separately scored components | All 19 pass | Preserved in both preparations. |
| 1 tighter calibration | Brown masses on J0651 open | The directional rule passes at the inherited GR state. The original inertial return remains excluded. |

**All 62 whole-case targets have an implementation under the experiment-level criterion.** The thirteen replacements already occur among the 49 direct passes. These are counts of targets with repeated data and mechanisms. The published simulator keeps its original decisions. Its wider selection includes one directly labelled SR case. The [laboratory rate checks](../parity/results.md#the-laboratory-clock-rule) have their own scope. Neither coverage nor agreement at selected settings establishes a general law.

## Sagittarius A* — which prediction passes?

The earlier comparison could miss a match because one entry cites EHT I and the other EHT VI. We checked the two settings, central values, four endpoints, units, zero-spin standard and both archived protocol fingerprints. [EHT VI, Table 2](https://arxiv.org/pdf/2311.09484#page=12) gives the eht-imaging and GRMHD calibration. VLTI and Keck supply different mass-to-distance priors for the same image.

| Fractional shadow displacement | Prediction | VLTI interval [−0.17, +0.01] | Keck interval [−0.14, +0.05] |
|---|---:|---|---|
| Frozen universal exponential clock | +0.046267 | Miss | Pass |
| Grouped contacts | +0.035753 | Miss | Pass |
| Prepared alternating contacts | 0 to within 1.5 × 10⁻²⁴ | Pass | Pass |
| Schwarzschild reference | 0 | Pass | Pass |

The central estimates are −0.08 and −0.04. Zero has positive residuals of +0.08 and +0.04. The [existing alternating exterior](../../../gravity/spherical_collapse/exchange/README.md) changes the radial light paths. The original prediction remains outside VLTI. Across the 24 calibration variants both the replacement and Schwarzschild lie in 15 intervals. Only the two preselected ones decide this comparison. [Returned numbers and individual decisions](shadow.json) · [Reproduction](shadow.py)

### Does the radial grid need to hit the exact minimum?

For the alternating exterior let $x=R/R_s>1$. The squared impact parameter relative to its Schwarzschild minimum is

$$
q(x)=\frac{4x^3}{27(x-1)}.
$$

It decreases up to $x=3/2$ and increases thereafter. For shell spacing $h=1/n$, the two samples around the minimum give the best ray. Over all grid offsets their smaller value is largest at the crossing $q(x)=q(x+h)$. If the inner sample lies at or within the horizon, the outer sample is at most $1+h$ and its value is bounded by the same crossing. The crossing value increases with spacing because each sublevel interval of $q$ must be at least one spacing wide to contain a sample for every offset.

Rational bisection and an independent 1,024-offset sweep per density agree on the threshold. For VLTI, four spacings per Schwarzschild radius can give +1.0301%, beyond the allowed +1%. Five bound the worst displacement by +0.662%. Keck requires only two. This tests radial sampling of the geometric ray rule at 18 densities. The assumed contact ordering, absorbing interior and oblique-ray propagation still need physical justification. Finite-wavelength propagation is a separate question.

## J0651 — preserve the harder calibration

The [survey](../../../gravity/compact_binary/strong_fall/moving_shell/stress/delay/README.md) gives a period derivative of −8.9867 in units of 10⁻¹² s/s. Its accepted range is [−9.5225, −8.4557] after night resampling and the sensitivity extension. The earlier broad optical inputs allow a quarter-share solution. With the [Brown masses](https://arxiv.org/pdf/1604.04269#page=13), the index-1.5 response on both stars is confined to [−7.5149, −4.0524]. The inherited GR example gives −8.9309. Changing the stored fraction would answer a different question.

The [new comparison](brown.py) retains one quarter of the amplitude, one return per star and the original 0.2 spin inertia coefficients. Only the primary's dimensionless response changes from 4.29311 to 1.93156. Model 577 was selected previously for its temperature. Its native mass is 0.1967 solar masses. Transferring its dimensionless shape to the measured masses and radii is an extra material assumption. The [earlier 1,198 shared trials](../parity/binary.py) used profile-dependent inertia. They motivate this test and receive no separate credit here.

For fixed optical inputs let $g<0$ be the prompt rate without spin, $p$ the power fraction after the delayed return, and $f$ the maximum spin feedback. The two rates are $g/(1-sf)$ and $pg/(1-sf)$ for the same $0\le s\le1$. With $L<U<0$ and $0<p\le1$ the allowed spin interval is exactly

$$
\max\left(0,\frac{1-pg/U}{f}\right)\le s\le
\min\left(1,\frac{1-g/L}{f}\right).
$$

This checks every spin at each sampled geometry. The stronger check requires both optical boxes, the two primary velocity cuts, the inclination constraint, the survey and the eight later arrivals.

### Results after recovering the comparison

The [returned evidence](brown.json) contains 393,216 sampled geometries. Of these, 140,483 passed the optical cuts. The hot primary permits **22,743** common solutions, including 381 at zero spin. The cooler models 581 and 582 admit 11,404 and 8,206 respectively. The original and uniform controls admit none in this search. Only the original common profile has the separate exclusion over the entire Brown box quoted above. These counts describe the search design. They carry no probability interpretation.

| Same optical state and spin for both calculations | Stored quarter, model 577 | Prompt GR | Survey at this spin |
|---|---:|---:|---|
| Inherited masses 0.277 and 0.520, zero spin | −8.3741 | −8.9309 | GR alone |
| Central Brown inputs, zero spin | −7.1604 | −7.7026 | Both miss |
| Nominal five pixels, synchronous | −7.6979 | −8.1929 | Both miss |
| Alternative seven pixels, synchronous | −8.6332 | −9.1895 | Both pass |
| Searched geometry, zero spin | −8.4938 | −8.9735 | Both pass |
| Searched geometry, spin 0.7521 | −8.5797 | −9.1262 | Both pass |

The first searched example has masses 0.275178 and 0.527096 solar masses. With zero spin fixed, 96-bit outward interval arithmetic gives rate enclosures [−8.515, −8.473] and [−8.993, −8.954] on a common neighbourhood. For the other example the corresponding bounds are [−8.651, −8.509] and [−9.194, −9.059]. The evidence includes the exact dyadic endpoints. These bounds condition on the archived dimensionless responses, period and solar time constant. At the second example the eight-arrival squares are 11.18 and 12.36 versus 15.51. The eleven journal eclipses give 28.47 and 28.50 versus 19.68, preserving the shared failure.

Only the seven-pixel reduction with the recorded centroid exclusion among ten named fits permits all optical and timing checks together. Both reductions reuse the same exposures. The nominal five-pixel result remains a miss. **This establishes conditional feasibility in the allowed box.** The timing search cannot select the physical stellar interior or optical aperture independently.

### Can independent optical checks select the solution?

The [Gemini comparison](photometry/README.md) predicts each whole orbit once without using the survey decay. The five-pixel aperture improved field-star precision on all three nights. The geometry trained at five pixels also transferred better on average. When both geometries were refitted at fixed secondary speeds, the higher speed had a small advantage. Neither comparison met the preselected stability rule.

The [spin-work test](spin/README.md) keeps both orbital speeds fixed. The published mass and radius intervals allow both a separation and an exact overlap of the two predicted decay ranges. The light curves strongly disfavor the particular examples found by the timing search. No parity count changes.

A direct fit to the five-pixel Roche data finds both predictions within the survey interval at a common spin-work fraction for an optical cost of only Δχ² = 0.117. This is a timing-selected fit. For **identical decay rates** with the same geometry, the [whole-range bound](spin/separation.md) requires the two spin-work assumptions to differ by more than 0.856 on a zero-to-one scale with model 577. The conservative bound remains above 0.704 with the [tabulated stellar modes](spin/modes.md). An independent constraint on secular spin work would make a more precise timing measurement substantially more informative.

The [thermal test](spin/heating/README.md) retains all 391 tabulated modes and imposes the observed survey interval as well. If the two laws must give one identical rate there, the secondary must spin up at least 73.37% as fast as the orbit in the delayed calculation. With prompt cooling, aligned rotation and the stated temperature calibration, the secondary must then rotate within 5.78% of synchronism. This condition is stronger than the original acceptance criterion.

The [Keck magnesium test](spin/heating/README.md#can-the-spectra-distinguish-a-lag-this-small) finds that this contrast stays below 0.023 units of the archived noise metric in every tested reduction, even with strong fixed absorption in the adopted model. The same observations cannot select a spin-up law through that signal.

### Can the same stellar profile set the delay and spin inertia?

The [independent shell calculation](spin/inertia/README.md) brackets the hot primary's inertia coefficient between 0.06687 and 0.06702. Taking the two profile inertias removes every exact-rate overlap in the earlier search. Across the velocity-constrained Brown range the delayed magnitude must be at least 1.96% smaller at any shared geometry. This bound allows different spin-ups and even an unknown secondary response of modulus at most one. It still assumes the rescaled hot-primary model. The present band can contain distinct rates.

### What changes with the preliminary 2019 clock?

With the same fixed quarter and matched inertias, only the updated spectroscopic calibration admits a delayed fit within two printed timing errors. GR can reach the centre under all three two-error optical calibrations. [Changing the primary velocity constraint alone](spin/inertia/README.md#one-earlier-velocity-measurement-changes-the-verdict) removes the delayed fit. The earlier adopted upper limit of 626.9 km/s is below the necessary 628.15 km/s. A GR example at 621.9 km/s fits within one timing error with zero spin-up. These comparisons assume zero external timing correction and rectangular input ranges. The [2019 measurements](spin/inertia/hermes.md) come from preliminary conference slides. Keep the original survey and the shared eleven-eclipse failure in the register.
