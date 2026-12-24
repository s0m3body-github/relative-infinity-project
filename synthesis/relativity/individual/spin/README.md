# J0651 — what can a more accurate orbital clock distinguish?

The [matched stellar inertia calculation](inertia/README.md) tests a different assumption from the historical 0.2 values below. The profile supplying the delay has a much smaller spin inertia. With the two profile coefficients, measured velocity cuts and one shared geometry, the closest delayed rate is more than 1.96% below the GR magnitude. This comparison still permits different spin-up choices for the two laws.

**Both models can fit the survey at one common stellar state and spin-up fraction. Achieving exactly the same rate is much harder.** The delayed calculation retains a quarter of the amplitude, the archived 577 and secondary responses and the original inertia coefficients 0.2. The initial calculation uses one return per star. The checks below also sum the tabulated modes. The transfer of model 577 to different masses and radii remains a material assumption.

[Measured optical controls](../photometry/README.md) · [Two-radius test](protocol.md) · [Direct optimization](profile.md) · [Uniform bound](separation.md) · [Run records](../../../../repo/continuity/individual-parity.md)

## What survives across all the allowed masses and radii?

For a fixed geometry the two rates can be equal only if the delayed model assigns **more than 0.856 extra spin work** on a scale from 0 to 1. This covers the full two-error Brown mass and radius ranges, including points outside the tighter velocity cuts. It assumes the same inertia and material law as above. Under constant inertia the spin-work parameter is the ratio of spin acceleration to orbital acceleration. It scales the orbital power drawn by the torque. Rotation speed determines how much of that power goes into rotational kinetic energy and how much is available for heat.

The [calculation](separation.py) enclosed every cell with 96-bit outward arithmetic. These are lower bounds on the required difference, rounded down, from the [returned integers](separation.json). A bound above one rules out exact equality on this family even when spin work is fitted independently.

| Intervals along each of four coordinates | Model 577 | Cooler 581 | Cooler 582 | Original common response |
|---|---:|---:|---:|---:|
| 8 | 0.8169 | 1.0821 | 1.1672 | 3.9730 |
| 16 | 0.8427 | 1.1136 | 1.2005 | 4.0679 |
| 32 | 0.8561 | 1.1299 | 1.2178 | 4.1166 |

With model 577 and **the same spin work** the two formulas cannot both fit a symmetric timing interval narrower than ±2.515% of a positive decay magnitude, at the same geometry. If the spin-work estimates can differ by up to 0.5, the corresponding bound is ±1.093%. [Derivation and scope](separation.md). Sharpening the clock alone leaves open the possibility of fitting different stellar geometries. The published asymmetric survey interval and its score remain unchanged.

### When each star has several return times

The [finite mode calculation](modes.md) replaces each single return by the archived distribution of oscillation periods. For 577 it covers all 294 primary and 97 secondary weights. It evaluates 189 and 33 phasors respectively and charges the entire remaining weight as error. The [uniform power-error bound](modes.json) is below 0.00749 in absolute fraction. This conservatively reduces the required difference in spin work to **more than 0.704**. For 581, 582 and the original common response the corresponding lower bounds are 1.0348, 1.1275 and 4.0259, still outside the allowed range.

With model 577 and identical geometry and spin work, a symmetric half-width below **2.123%** would still prevent both predictions from fitting the same timing measurement. The smaller number reflects a more conservative error bound. This checks the tabulated spectra only. The optical examples below used one return and have not been refitted with the tabulated modes.

The [full-mode replay and heat balance](heating/README.md) check the same 120 physical states. Both sets of 40 survey-band examples survive. Nineteen exact central-rate examples require a small change in secondary radius. For equal rates **inside the survey band** the minimum difference in feedback-weighted spin-up exceeds 0.921. The secondary cannot avoid taking part, even with separate torques on each star.

## A small optical change suffices for both to pass

The nominal five-pixel Roche fit misses the observed decay with both models. Allowing the eclipse parameters to move within the original constraints gives a common solution at K₁ = 617.161 and K₂ = 324.785 km/s for an increase of **0.1174 in the weighted squared optical residual**. At full spin work the signed predictions are −9.00091 for GR and −8.45575 for the delayed model, in units of 10⁻¹² s/s. The latter is barely inside the survey band [−9.52250, −8.45574]. The common spin interval starts at 0.999990. These values come from using the survey as a constraint. The [original miss](../README.md#j0651--preserve-the-harder-calibration) stands.

The sign of the [gap between the ranges](protocol.md) depends on the mass ratio and fractional radii. The two nominal apertures give small positive gaps of 0.0482 and 0.0354. The present survey can accept disjoint predictions. Among the 800 archived orbit-resampled light fits no example passed the optical cuts while also giving an exact overlap. The draws are finite and conditional.

## Why the rectangular input cuts are insufficient

The [search](bound.json) found 12 of 196,608 sampled locations where changing only the secondary radius switches the gap sign and the overlap covers the measured central value. At the selected location K₁ = 620.648, K₂ = 325.476 km/s and inclination = 81.723°. The two masses and primary radius stay fixed. Raising the secondary radius from 0.0123 to 0.0161 solar radii changes the signed gap from +0.02505 to −0.01500. Both states pass both survey tests at spin work 0.5. The 96-bit interval check preserves these conclusions on finite neighbourhoods. It conditions on the input boxes and the stated model.

The [light curves](light.json) give an important adverse result. Even after refitting the other optical terms, the two states cost +2194 and +407 in χ² on the five-pixel Roche reduction and +1404 and +259 at seven pixels. Even the seven-pixel reduction with extra modulation costs +745 and +113. These particular geometries are poor descriptions of the measured eclipses.

## Refit the actual eclipse shapes

The [120 constrained fits](profile.json) use both the unconstrained optical start and the previously found large-radius example. Entries are the smaller achieved excess optical χ², rounded, over the corresponding original free fit. Each row represents a different measurement reduction or light model. Compare columns within a row.

| Aperture and brightness | Both in band at common spin | Identical rate in band, separate spin | Identical central rate, separate spin |
|---|---:|---:|---:|
| 5, Roche | 0.117 | 31.55 | 138.68 |
| 7, Roche | ≈0 | 22.95 | 98.69 |
| 5, extra second harmonic | 0.175 | 1.02 | 93.87 |
| 7, extra second harmonic | 0.105 | 1.32 | 67.75 |

For the five-pixel extra-harmonic example both laws attain −8.787042 with the same K₁ = 614.359 and K₂ = 334.120 km/s. GR uses spin-work fraction 0.00000557 and the delayed model 0.99999472. The primary mass and radius are near opposite edges of their allowed intervals. The example gives 11.59 against 15.51 for the eight later arrivals and 28.47 against 19.68 for the eleven adverse journal eclipses. It preserves the shared failure. Denser numerical integration costs 1.11 for an overlap in this configuration and 1.42 at seven pixels.

These are feasible upper bounds on minimum optical costs. The two starts sometimes reach very different solutions. One five-pixel extra-harmonic run using the alternate time header hit its iteration limit on the shared-band question. Its feasible cost was 0.172925 and the other start converged at 0.172926. The initially free fit can also stop slightly above a constrained one (about 2 × 10⁻⁸ at seven pixels). No likelihood-ratio significance, global minimum, independent measurement of spin work or new parity success follows.
