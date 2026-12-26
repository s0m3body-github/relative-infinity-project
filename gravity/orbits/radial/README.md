# Can three radial stations distinguish the exterior?

[Registered protocol](protocol.md) · [Derivation](derivation.md) · [Runs and limitations](runs.md) · [Signed evidence](evidence.json) · [Experiment contract](../../../simulator/lab/specs/radial-exterior.v1.json)

The fixed transfer clocks in [Clock, ruler and ray](../../../repo/publication/clock_case/math.md) agree on the leading static orbital and light coefficients. Put three stationary test spheres around the mass. Give the two intervals equal proper radial length **after weighting by the clock rate along the path**. Measure each circumference. Does the middle one equal the average of its neighbours?

For a Schwarzschild exterior it does. For **every reciprocal transfer ruler**, the average exceeds the middle reading. The same strict inequality holds for the harmonic ruler when the load is genuinely split. The effect persists in weak fields, though it can become too small to resolve. The sign follows from the model. There is no measured station triple here.

## What survives finite precision?

With central isotropic radius 1, mass length 0.2 and weighted step 1/16, define $D=(C_-+C_+)/C_0-2$ using the three circumferences. These values come from separate numerical integrations.

| Fixed clock | Reciprocal $D$ | Harmonic $D$ |
| --- | ---: | ---: |
| One transfer | 0.000176215 | 0 within numerical error |
| Two equal | 0.000161694 | 0.000004982 |
| Three to one | 0.000165301 | 0.000003741 |
| 1023 to one | 0.000176157 | 0.0000000195 |
| Infinitely fine | 0.000156947 | 0.000006624 |
| Two checks outside the family | 0.000290848 | −0.000067509 |

The entire reciprocal transfer family lies between the infinitely fine and single-stage readings. Independent placement errors of $10^{-6}$ in units of central radius and relative circumference errors of $10^{-6}$ still leave a guaranteed separation above 0.00014094 from Schwarzschild. At $10^{-4}$ the observations can overlap. No uniform nonzero tolerance resolves every harmonic split. Even with perfect instruments, using equal *coordinate* steps gives a spurious +0.0000648193 in the Schwarzschild control.

## The physical constraint

The [surface work law](../../compact_binary/strong_fall/support/derivation.md) with exact universal passive fall for all its admitted one- and two-surface preparations forces the exponential reciprocal pair on a connected weak interval. That pair gives positive $D$ there. Ordinary Einstein vacuum requires zero. Under these simultaneous assumptions there is a conflict **before any strong-field extrapolation**. A modified gravity theory must explain the radial defocusing. A change to the work law must also recover the supported and freely moving controls.

This mathematical study introduces no collapsing source, verified microscopic theory or new astronomical measurement. It leaves the original Mercury, stellar and image comparisons intact. [What dynamics would have to establish](derivation.md#what-a-dynamical-model-must-supply).
