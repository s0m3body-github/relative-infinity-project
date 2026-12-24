# J0651 and the brightness change twice per orbit

22 December 2026 · [Earlier tests](README.md) · [Velocity experiment](ratio.md) · [Brightness experiment](harmonic.md) · [Run record](../../../../../../repo/continuity/individual-parity.md#j0651-velocity-ratio-and-brightness)

**Update after refitting the geometry.** The [completed comparison and next experiment](next.md) show that allowing the geometry to move also removes the nominal five-pixel penalty in the fit without additional stellar constraints. The result below applies at fixed geometry.

**The five-pixel light curve penalizes the velocity required by the eclipse clock only under a restrictive assumption about brightness.** A single additional cosine at twice the orbital frequency, fitted on the training exposures and shared between both filters, removes almost all that penalty on held orbits. This identifies a dependence in the velocity inference. It leaves the physical origin of the brightness variation unresolved.

## 1. Change the velocity ratio

Keep both stars spinning at 95% of the orbital rate, the same fractional radii, inclination, primary velocity and delay prescription, and all stored amplitudes. The [preliminary eclipse derivative](https://files.speakerdeck.com/presentations/8517485f847e40029f872d11760c1acd/slide_15.jpg) is −9.090 ± 0.023 in units of 10⁻¹² s/s. Invert its central value for the secondary velocity. The [returned speeds, signed readings and optical failures](ratio.json) describe a retrospective comparison. The clock fixes each trial speed, so reproducing it carries no independent credit.

| Nominal full Roche fit | Five pixels, km/s | Seven pixels, km/s |
|---|---:|---:|
| Original brightness fit | 310.954 | 328.138 |
| Required by GR | 332.271 | 331.540 |
| Required by rotating storage | 332.296 | 331.566 |
| Required by fixed storage | 341.676 | 341.405 |

Use exactly the same geometry for the laws to check the size of the discrepancy. At the five-pixel rotating solution, GR gives −9.09135, the rotating return gives −9.09000 and the original fixed return gives −8.57231. The solution passes the updated spectroscopic box but exceeds the Brown primary mass cut. Its predicted companion radius is 0.0138363 solar radii with a two-error maximum of 0.01385. The updated central temperatures permit the assumed heat release. The older companion temperature excludes it. The eight later arrivals give χ² 12.27 against 15.51. The eleven adverse eclipses still fail at 28.50 against 19.68.

The corresponding seven-pixel rotating solution meets Brown and exceeds the updated radius cut. The fixed-storage solutions on **both** apertures fail Brown's primary mass and the updated spectroscopic primary mass and companion radius. These are specific points at fixed geometry. A separate [refit](refit.md) allows the geometry to move.

## 2. Test the speed on different observations

For each of four training splits calculate the required speed again from that split's fitted geometry. Predict the reserved cycles from the training coefficients. Use both aperture reductions separately with identical exposures and weights within each comparison. The nominal split with ten reserved orbits has 157 held fluxes. The pooled nominal comparison uses each of 690 exposures once. The inclusive variant uses 691.

The quantity below is the sum of squared, noise-normalized held errors at the rotating solution minus that at the original optical speed. A positive change means the speed chosen from the timing fits the held fluxes worse. The primary table uses circular light travel and the original Roche brightness. Each range covers the middle 95% of 10,000 paired whole-orbit resamples within night, holding the fitted predictions fixed. The training sets overlap. These are descriptive ranges.

| Nominal aperture | Change in held error | Resampled range | Change using the fitted time offset instead |
|---|---:|---:|---:|
| Five pixels | +24.74 | +6.31 to +45.90 | +24.80 |
| Seven pixels | +8.29 | −1.03 to +18.20 | +8.09 |

All five five-pixel settings show the penalty under the Roche prescription, including an alternate comparison ensemble, a finer integration, the flagged exposure and a different time header. No seven-pixel setting gives a stable sign for this same comparison. The two apertures use the same stellar images. The all-settings direction criterion remains unresolved.

## 3. Isolate one brightness term

Keep the geometry, trial speeds, nightly origins, masks and weights fixed. Change only the columns allowed in the linear brightness fit. Each new column uses the measured shutter width and the primary eclipse as phase zero. The [second experiment](harmonic.json) compares the original and clock-selected velocities under **the same brightness prescription** in each row.

| Added function of orbital phase φ in cycles | Five-pixel change | Seven-pixel change |
|---|---:|---:|
| None | +24.738 | +8.288 |
| cos(4πφ), one coefficient shared across filters | −0.171 | −0.234 |
| cos(4πφ), one coefficient per filter | −0.020 | −0.172 |
| sin(4πφ), one per filter | +24.744 | +8.221 |
| cos(6πφ), one per filter | +24.844 | +8.382 |
| cos(8πφ), one per filter | +24.914 | +8.273 |

Check that the smaller difference was not produced by ruining the reference fit. In the nominal five-pixel test the common cosine changes the original velocity's held error by **+0.033** and the clock-selected velocity's by **−24.876**. Comparing the adjusted clock solution directly to the unadjusted optical prediction gives **−0.138**, with a resampled range of −1.353 to +1.030. The data do not establish which predicts better. The first night individually worsens for the clock solution by +4.33, while the other two improve by −18.51 and −10.69.

Across the five five-pixel Roche settings the common cosine leaves velocity penalties between −0.174 and +0.109. In every setting the paired resampling interval for the change in that penalty is below zero. This is a retrospective localization result. A change to the tidal brightness prescription, a phase-dependent instrumental residual or the degeneracy of velocity with surface shape can affect the same coefficient. Adding an empirical coefficient can discard genuine information about the mass ratio. It is not a new physical prediction.

## 4. Check the secondary eclipse clock separately

The light time has a definite sign for a specified circular binary. The reproduced [CSS 41177 measurement](https://arxiv.org/pdf/1401.1503#page=6) has the opposite sign from the circular forecast, a residual of −1.15 s or −4.55 combined standard errors. It remains an adverse control. The [coefficient check](ratio.md#sign-and-timing-convention) agrees with the exact edge-on Kepler calculation and [Winn's equation 33](https://arxiv.org/pdf/1001.2010#page=7).

For the nominal five-pixel solution the predicted secondary time shifts are −0.23123 s with rotating storage and −0.22361 s with fixed storage. An eccentricity projection of about 0.00001565 would imitate their separation in this first-order convention. Neither the fitted versus predicted delay nor the deliberately reversed sign gives a stable direction across the held data. A circular conversion of the observed relative eclipse displacement into a precise independent velocity would overstate what these tests establish.
