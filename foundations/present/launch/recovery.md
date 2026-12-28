# Does slower preparation help the moving clock?

[Original prediction](protocol.md) · [First measurements](launch.json) · [Follow-up design](gentle-plan.md) · [All pulse lengths](duration.json)

## The initial test failed

Prepare the clock at rest. Let a radiation field deliver the impulse. Determine the velocity from echoes and compare two ratios against $f=\sqrt{1-v^2/u^2}$, where $u$ is the characteristic speed of the matter. For either rate or width $Y$ the signed discrepancy is

$$
\epsilon_Y=\frac{Y_{\rm driven}}{Y_{\rm rest}\,f}-1 .
$$

Use the undriven run at the same pitch with the same instrument. The original prediction requires $v>0.05$, $|\epsilon_{\rm rate}|<0.005$ and $|\epsilon_{\rm width}|<0.02$. For a pulse of length 56 the first meter gave $v=0.33147$, +0.658% in rate and −4.460% in width. With $u=0.9$ the results were $v=0.30219$, +0.649% and −5.594%. The momentum, energy and charge screens passed for both. The lost charge inside the core, the shorter pulse failure and the balanced zero-momentum control motivate the [diagnosis](interaction.md).

The original detector's two windows show why the time of the reading matters. Each entry gives the signed rate and width discrepancies against the prepared material branch.

| Material speed | Pitch | Time 88–120 | Time 136–168 |
|---|---|---|---|
| 1 | 1/16 | +0.835%, −7.345% | +0.650%, −5.057% |
| 1 | 1/32 | +0.835%, −6.703% | +0.658%, −4.460% |
| 0.9 | 1/16 | +0.857%, −7.167% | +0.642%, −4.888% |
| 0.9 | 1/32 | +0.858%, −7.801% | +0.649%, −5.594% |

For the last row, using light speed instead gives late discrepancies −0.544% and −6.713%. At the same pitch the slower material's energy, momentum and charge drifts in the [original normalization](interaction.md) are −0.00000704, −0.00019538 and +0.00005402.

Deleting recoil on the body while keeping scattering in the radiation field produced zero motion, reflected the pulse and left a signed total momentum error of −0.3408 in units of initial energy. With both couplings off the same pulse passed freely. This is a distinction between the energy ledger and the full momentum test.

## Change the pulse without supplying a new clock

Stretch the envelope by factors 2, 4 and 8. Keep its energy, carrier, initial shape of the clock and coupling fixed. Prepare the pulse farther away so that its front starts the same distance from the clock. Each detector operates on the same pair of threshold samples. Read the late interval $[D+80,D+112]$. The [revised meter](radar.md) changes the initial result slightly. The original meter remains in the same trials.

| Length | Radar speed | Rate error | Width error | Initial charge missing from radius 12 |
|---:|---:|---:|---:|---:|
| 56 | 0.33149 | +0.6581% | −5.0145% | 4.9260% |
| 112 | 0.33096 | +0.0348% | −0.2460% | 0.2872% |
| 224 | 0.33099 | −0.0072% | +0.0069% | 0.0115% |
| 448 | 0.33105 | −0.0022% | +0.0051% | 0.0035% |

These rows use $a=0.4$, $g=10$, $u=1$, energy 0.2 and pitch 1/32. The length-448 prediction passed at both material speeds. At $u=0.9$ the final speed was 0.30141, rate error −0.0023% and width error +0.0051% against **the material factor**. That is a useful adverse control. The original optical claim requires the material speed to match light. Both bodies can approach their own travelling branches while giving different optical laws. The [ion screen](../access.md#a-check-against-a-real-clock) still excludes assigning 0.9 to a universal clock under its assumptions.

The weaker-bound shape $a=0.3$ is particularly sensitive. At pitch 1/32 increasing length from 56 to 448 changed its width error from −51.69% to −0.092% and the rate error from +1.69% to +0.0057%. Another body in the study lost its single readable contour. All missing cases remain in the [original records](launch.json).

## Numerical limits matter here

| Pitch, length 448, matched speed | Radar speed | Rate error | Width error | Signed momentum drift / initial energy |
|---|---:|---:|---:|---:|
| 1/8 | 0.32784 | −0.0345% | +0.0714% | −0.0026744 |
| 1/16 | 0.33040 | −0.0087% | +0.0167% | −0.0006747 |
| 1/32 | 0.33105 | −0.0022% | +0.0051% | −0.0001691 |

At length 448 even the old sampled width clears the 2% screen but retains a +0.571% discrepancy at pitch 1/32. The revised width and rate errors are finite-resolution residuals. Their reduction under refinement does not measure a fundamental departure from special relativity.

The tiny late charge deficit is comparable to the numerical charge drift. For the matched fine run the total charge grew by 0.0059% and the radius-16 deficit turned slightly negative. The radius-12 deficit in the slower material also turned negative. The large decline with pulse length is visible, while the limiting amount actually lost is unresolved. The observation window is tied to launch length. A different settling interval or choice of core can change the small residuals.

The test has removed the prescription of a moving profile for this comparison. It still supplies a rest solution, its incoming radiation, a characteristic speed in the kinetic term and an ideal instrument. The simulations show that how a body was accelerated can matter at nearly identical final speeds. They establish neither an adiabatic theorem nor an independent derivation of the symmetry of all matter.
