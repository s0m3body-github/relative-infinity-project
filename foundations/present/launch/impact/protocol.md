# Can we trust the direction of a clock's motion?

**28 December 2026 · Register before running the new duration.** The contributor's four-page note and C++ source follow [the previous release](https://github.com/s0m3body-github/relative-infinity-project/tree/b7e7e62916114d79308b6625e5e2cbd9c71292c8/foundations/present/launch). The 241.625 and 241.750 flights, their late window, the displaced aperture and the 21 flashes are known development results. The contributor reports leaving **241.8125** untested. Preserve the predictions here before computing this case. This tests local interpolation in a classical model. The intervals have no assigned statistical coverage.

## Frozen comparison

Use the [two-field launch](../interaction.md) at rest, $u=1$, $a=0.4$, $g=3$, total incident energy 0.2 equally split between the beams. Positive quarter turn on the beam from the right. Keep the cosine-to-the-fourth envelope, carrier $\pi/4$ and edge distance 20. Use $D=241.8125$, the corrected four radar tracks at each absolute intensity, and $[D+176,D+208]$ including endpoints. Take the mean of the slopes. Compute the matter momentum on the fixed interval $[-2.75-12,-2.75+12]$ with trapezoidal endpoints in space and time. Only the first two predictions are accessible to the passive receiver.

| Quantity in model units times a million | Prediction | Inclusive interval |
|---|---:|---:|
| Speed at 0.100 | +161 | +145 to +177 |
| Speed at 0.050 | +126 | +108 to +144 |
| Mean local matter momentum | −47 | −60 to −34 |

Require all three on the contributor's fourth-order split calculation at **both** $h=1/16$ and $1/32$. Report a finer $1/48$ separately. Test the identical intervals independently using a different time integrator and spatial differences. Also retain the original two-layer rule through $1/128$. Report each raw miss, without correcting any score by extrapolation. Reflect the phase and the aperture, negate the predictions and reverse the intervals. Include 0.075 and cuts of radii 8 and 16 as controls. Check the detector calibrations and previous 241.625 and 241.750 sign differences on the same grids. Use 241.875 as the known upper neighbour.

## Replay the supplied checks

Rebuild the contributed code. Preserve the original velocities, the ray interpolation controls and the flux accounting. Test the 18 earlier signed charge readings and compare both the fixed origin and the aperture fixed after the first radar endpoint. Keep the finite-step correction. For a charge closure require absolute errors under $10^{-10}$ in charge and drift. Reproduce the 21 correlated flash samples per trajectory on one coherent clock at energies 0.2, $g=10$, $D=56,448$. Compare linear and cubic interpolation, analytic moving fields, both numerical schemes and an independent calculation. The instantaneous midpoint requires inspection. Neither this access nor local field integrals may enter an embedded decision.

## Give the observer a refusal option

Fit each returned edge and its unwrapped phase over the same window. Require an unambiguous offset between sides and check the phase residual $\Delta\theta+\Omega Wv/(1-v^2)$ at all three contours. For the slow profiles with pitch at most 1/32, flag a failure if any absolute residual exceeds $2\times10^{-5}$ rad or if the slopes straddle zero. Accept a direction only if all three slopes exceed $10^{-5}$ in magnitude with a common sign. Otherwise abstain. These are engineering screens chosen after the reported examples. Check on imposed rest and $\pm 0.0002$ profiles. Challenge with unknown offsets and deformations. Preserve every false acceptance and rejection. The decoder sees only returned data and calibration, with no impulse, preparation, solver label, aperture reading or simulator velocity.
