# J0651 · Test the same stellar rotation in the light curve and the clock

22 December 2026 · [Completed refit](refit.json) · [Study design](refit.md) · [Prior brightness tests](brightness.md) · [Run record](../../../../../../repo/continuity/individual-parity.md#j0651-velocity-ratio-and-brightness)

The [surface test and first optical fits](rotation-results.md) now follow this plan. The proposal below records what motivated the tests.

## Recommendation

**Give each star one spin rate and use it in both calculations.** The current [light-curve template](../../../../../../gravity/compact_binary/j0651/secondary/quadrature/geometry.py#L26-L50) leaves both stellar rotation factors at the [ellc default of 1](../../../../motion/vendor/ellc/fluxes.py#L43-L47). The [timing calculation](ratio.py#L49-L54) gives both stars 95% of the orbital rate and assumes that ratio stays constant. The synchronous surface is a documented approximation. We have yet to measure how much it changes the eclipse prediction. Neither spin has been measured here.

## What the completed refits changed

All 400 trial jobs and their comparison finished. Three new tests and 39 previous tests passed. Some local fits failed to converge. The table uses the full nominal Gemini data, Roche surfaces and a circular relative eclipse delay. The geometry was fitted **without supplying the orbital period derivative**. Each row then uses the same stellar parameters for all three laws. Rates are in 10⁻¹² s/s. The preliminary target is −9.090 ± 0.023, with two reported errors allowed.

| Aperture and optical constraints | Companion speed, km/s | GR | Rotating storage | Fixed storage | GR and rotating matches across five reductions |
|---|---:|---:|---:|---:|---:|
| Five pixels, Brown | 312.56 | −8.033 | −8.032 | −7.549 | 0/5 |
| Five pixels, updated spectroscopy | 312.56 | −8.033 | −8.032 | −7.549 | 0/5 |
| Seven pixels, Brown | 331.55 | −9.098 | −9.096 | −8.548 | 5/5 |
| Seven pixels, updated spectroscopy | 323.45 | −8.628 | −8.627 | −8.108 | 0/5 |

The five reductions overlap. When the relative eclipse delay was fitted freely, the seven-pixel Brown result fell to one shared pass in five. The seven-pixel Brown solution misses the updated companion radius. Both nominal seven-pixel optical fits change the weighted training loss by less than one unit from the earlier optical fit, yet their timing decisions differ.

**The earlier brightness penalty has another explanation.** At five pixels, forcing the speed required by rotating storage cost +24.74 in weighted held error when the shape was fixed. With geometry refitted and no additional stellar box, the corresponding change was −2.77 with a paired orbit resampling range of −6.53 to +0.61. Both comparisons use the same circular delay convention. The extra brightness cosine is therefore not uniquely implicated. The tighter five-pixel comparisons remain incomplete. In the optical-only circular Roche fits, six of twenty Brown training fits and five of twenty updated training fits failed to converge.

Conditioning the fit on the central clock value produced common GR and rotating-storage matches under both stellar calibrations and both apertures for the full Roche fits. That is a compatibility check. It cannot count as a timing prediction. The frozen-storage search found no eligible full Roche solution at that central value under either stellar box. A local search cannot prove exclusion.

## Proposed experiment

1. **Repair the numerical comparison.** Replay only failed or ambiguous fits from several optical starting points. Check a second constrained optimizer against successful controls. Preserve each failed attempt. Select among feasible solutions using training photometry and the independently measured primary velocity alone. Report the range of predicted rates across optical solutions with nearly identical losses.
2. **Isolate the spin assumption.** Reproduce the original 100% surface and 95% timing combination. With timing fixed, change the primary surface only, the companion only, then both to 95%. Pass the two rotation factors explicitly through the template cache key. Check that the answers are independent of run order. Use spherical surfaces as a control. Compare the signed twice-orbital brightness term before allowing any fitted correction.
3. **Test a physical prediction.** Repeat with matched spin ratios of 90%, 95%, 99% and 100% in the surface and timing models. Keep the 95% case primary. Exact synchronism recovers prompt emission by construction. Fit the geometry on training orbits, predict held fluxes, then reveal the period derivative. Keep both apertures, both time conventions, both optical calibrations, the earlier survey, both temperatures and the eleven adverse eclipses. Retain the original GR and fixed-storage controls at every shared geometry.
4. **Decide which evidence to seek next.** If the verdict still changes with aperture or calibration, inject known velocity pairs into paired real residuals and test recovery before choosing any new physical term. If the light curves cannot separate them, prioritize an independent companion velocity or radius. Recovering a speed near 332 versus 342 km/s would test the fixed-storage discrepancy at the earlier nominal geometry. It would provide little separation between GR and rotating storage there.

Keep the published decisions unchanged. A successful test would establish whether matching the spins improves the predictions for this binary. The dynamical origin of the assumed spin and the exchange of angular momentum during storage would still need separate tests.
