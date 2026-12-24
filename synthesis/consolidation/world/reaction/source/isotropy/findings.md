# Which subtraction sets the rotation from rest?

24 December 2026 · [Protocol and forecasts](calibration.md) · [Scheduled work](runs.md) · [Positive local links](README.md) · [Spatial torque](spatial.md)

**Most of the rotation in the finely resolved spherical example comes from the inertia calibration in a periodic volume.** Changing the propagation rule alone left nearly the same mechanical rotation. Using one infinite-lattice calibration in the unit box reduces it in all 12 preselected comparisons. The measured binary predictions have not changed. The simulated source still has a fixed centre and an externally prepared orientation.

## Audit of the preceding release

The [310-job comparison](free_results.json) reports 3,723 stable settings and exclusions for 109 step limits and 102 nonpositive inertias. Its gap remains in the archive. All earlier excluded point cases are present. Two different issues produced the flags.

* At n = 32 all 24 extended-source exclusions occur on a new geometry tick. For the primary rule the field margin is +0.232815. Even the uncoupled oscillator has margin 1 − (Ωδ/2)² = −0.250583. The matter clock is too slow before any coupling is added. Both masses, both shapes and all three placements are retained on both longer clocks. Stable waves alone cannot justify the tick.
* Of 530 overlapping settings, one reading differs by 1.468 × 10⁻¹⁰ against the 10⁻¹⁰ criterion. This is the deliberately incomplete angular diagnostic that omits the interaction, on the 192-cell unplaced point with the quarter step and lower inertia. The [nine-job replay](rounding_results.json) reproduced both arithmetic paths. The original code gives 17.32423899325837 and the regrouped code 17.32423899340513. An independently accumulated recurrence with 63 explicit fraction bits gives 17.32423899337291. Changing the floating evaluation of the same symbol and weights moves the result through this interval. Both code paths use the same physical law. Keep the original missed tolerance. Extended precision is a numerical control.

Among the stable [001] eight-site spherical trials at the original step and lower inertia, changing from 62 to 574 links reduced the magnitude of the signed rest peak in 11 settings and increased it in four. The discrepancy in positive-launch energy rate from the weak estimate increased in 13 of 15, and the largest paired phase-charge change increased in 14 of 15. With h/2 all 15 rate discrepancies increased. These three measurements ask different questions.

## Independent calibration and propagation checks

The [static reduction](static_results.json) compares two quadrature orders with the independent earlier calculation of the contact and scalar terms. The 48 common configurations agree within 1.80 × 10⁻¹⁶ in normalized units. The two inverse checks stay within 1.50 × 10⁻¹⁴. The uniform stress subtraction is included in the box. All three wave symbols have a [verified complex-frequency bound](image_results.json). The [derivation](images.md) controls every known separation of the compact source at each impulse lag. The bound concerns the exact rational model evaluated at its fixed coefficients. It excludes numerical roundoff and the propagation of any error through the material response.

The [290-job comparison](fixed_results.json) reports no flags. It reproduced 3,088 native cases and 352 earlier release comparisons. The largest common rate error was below 1.60 × 10⁻¹⁴. Enlarging the selected grids again changed the histories by at most 1.78 × 10⁻¹⁵ in tested units. The three release tests also include the original isolated finite-support pulse.

## Signed readings with the same hold

The table gives the signed mechanical angular momentum in units 2MΩ at its largest magnitude over four periods from rest. The two tensor coordinates start with equal positive components. The table uses the [001] axis, lower inertia, original step, eight-site stress and 512 cells per unit length. The native and three installation columns use the **same periodic field** including the stationary hold. B alone changes the inertia subtraction. D alone changes the stiffness subtraction. Both columns together make the fixed comparison. The last column also removes travelling and stationary images.

| Rule and radius | Native | B alone | D alone | Both installed | Isolated |
|---|---:|---:|---:|---:|---:|
| Original 1/16 | +9.10837 × 10⁻⁷ | +5.96780 × 10⁻⁹ | +9.05083 × 10⁻⁷ | +5.81271 × 10⁻¹⁰ | +1.26667 × 10⁻¹⁰ |
| Full 1/16 | +9.10685 × 10⁻⁷ | +5.84589 × 10⁻⁹ | +9.04932 × 10⁻⁷ | −4.61643 × 10⁻¹⁰ | +2.73219 × 10⁻¹³ |
| Average 1/16 | +9.10685 × 10⁻⁷ | +5.84553 × 10⁻⁹ | +9.04931 × 10⁻⁷ | −4.61630 × 10⁻¹⁰ | +1.31645 × 10⁻¹³ |
| Original 1/32 | +9.02843 × 10⁻⁷ | +9.55612 × 10⁻⁹ | +8.97183 × 10⁻⁷ | +4.12259 × 10⁻⁹ | +3.90401 × 10⁻⁹ |
| Full 1/32 | +8.98698 × 10⁻⁷ | +5.65350 × 10⁻⁹ | +8.93039 × 10⁻⁷ | −5.50924 × 10⁻¹⁰ | −1.16545 × 10⁻¹⁰ |
| Average 1/32 | +8.98663 × 10⁻⁷ | +5.62074 × 10⁻⁹ | +8.93004 × 10⁻⁷ | −5.79360 × 10⁻¹⁰ | −1.51159 × 10⁻¹⁰ |

The fixed criterion was a peak magnitude below half of the native value. All six rows passed and so did their six h/2 counterparts. The smallest isolated results fall below the numerical reproduction threshold. Their signs cannot establish a nonzero physical effect. The primary narrow sphere gives −1.15932 × 10⁻¹⁰ at h/2.

Compare whole histories to attribute changes. Across the grid the maximum mechanical change from rest was 2.10410 × 10⁻⁶ when installing both coefficients, 4.95549 × 10⁻¹³ when replacing the travelling response, and 6.89535 × 10⁻¹⁰ when removing the stationary copies. These extrema occur at different inputs. At 512 the certified wave grid can equal the physical unit box. A zero difference between those two numerical histories then reflects reuse of a bounded approximation.

## What remains adverse

At 64 cells the wider primary sphere changes from −1.00545 × 10⁻⁶ to −2.07317 × 10⁻⁶ in isolation. Across both radii on the original step the absolute peak increases in five of 16 primary spherical cases. At 512 the product at radius 1/16 retains +6.30688 × 10⁻⁶ in isolation. The product is held fixed to the axes.

The primary wider sphere gives a positive-launch rate of 0.02531563 with the native subtraction and 0.02531564 in isolation. The independent weak estimate is 0.02516352. For the narrow sphere the isolated rate is 0.05115649 against 0.05091029. Correcting a difference between the two bearings leaves a common rate discrepancy. The reference assumes weak sinusoidal motion. The measured simulation interval includes transients and feedback.

The [four spatial instruments](angular.md) now give the signed readings with this field and calibration. The moment of force on the material, the interaction term and flux of the field are distinct. A small motion from rest cannot establish total angular momentum balance or a prediction for a freely moving binary.
