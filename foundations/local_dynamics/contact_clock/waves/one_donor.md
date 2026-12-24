# One incident wave, two detector forecasts

Frozen for the 15 December 2026 queue. Preserve the [earlier two-donor calculation](measurement.md). This retrospective check uses the same archived signed measurements. Both reserved detector records have been examined in earlier work. Neither enters the new estimate of the incident signal.

## Inputs and split

Use [LIGO–Virgo P1700349](https://dcc.ligo.org/LIGO-P1700349/public) after noise subtraction and the existing [filter and data checks](reduce.py). A rerun on all three original 4,096 Hz HDF5 files reproduced [the archived record](data/gw170817.json) byte for byte before launch. The reference epoch comes from the network discovery. The optical position, Earth rotation and surveyed arms fix the geometry and the geographic arrival corrections at light speed. Fit template mass, time and phase on Livingston alone at 65–85 Hz. Use the fixed common spectral weights, including off-event detector noise, and the 68 simultaneous 16-second background windows. Preserve all three complex projections at 90–120, 120–160 and 160–230 Hz. A template defines a common filter. It does not predict the merger.

The [radio afterglow analysis by Mooley et al.](https://arxiv.org/pdf/1806.09693) reports a proper-motion position angle of 86 ± 18 degrees in Fig. 1 and viewing angles between 0.25 and 0.50 radians under their jet models. Assume the sky projection follows the binary axis and ignore precession and higher harmonics. Use the example inclination 0.35 radians and 86 degrees east of north for both sites. Keep both signs of circular handedness separately. The radio jet does not determine the orbital sense. Sample inclination 0.25 through 0.50 by 0.01 radians and position angle 68 through 104 by one degree. These are sensitivity samples, with no probability interpretation or fitted angle.

## Composition

The [moving exchange model](derivation.md) supplies a response to two transverse shear components. Assume an incident elliptical quadrupole with plus and cross weights $(1+\cos^2 i)/2$ and $\pm i_{\rm imaginary}\cos i$. This polarization relation is an added source assumption shared with the GR calculation. Rotate the polarization axes by the radio orientation. For each detector j, contract these same weights with its arm response to get complex $A_j$. Compare the direct material arm calculation with independently tabulated LAL antennae, reversing the cross convention. At each frequency band b estimate one incident complex coefficient $s_b=L_b/A_L$ after background centering. Both targets must follow $H_b=A_Hs_b$ and $V_b=A_Vs_b$ with the same three coefficients, inclination, angle and sign. There are no independent gains, phases, delays or source fits for the targets.

Use the 12 signed residual components in one vector, prediction minus measurement. Order the real H bands, real V bands, imaginary H bands and imaginary V bands. Construct the paired residual in every off-event window before estimating the covariance. This retains shared Livingston error, cross-band terms and H/V correlations. With sample covariance S use $(1+1/68)S$ and the 95% Hotelling prediction threshold $12(67)/(68-12) F_{12,56}(0.95)$ for a fixed choice, conditional on independent Gaussian windows and stationarity. Report both site-only distances, the control leave-one-out counts and the [original gain and phase sensitivity](measurement.md) common across each site's bands. This last covariance is a sensitivity only. Comparisons against zero, identical aligned response and transverse breathing use the same donor and targets.

The [distributed reduction](one_donor.py) records both handednesses and the entire grid. No best orientation or sign selected by the target counts as a forecast. A shared pass supports the specified composition under common weak tensor assumptions. It cannot distinguish mechanisms that yield the same incoming record. This check is distinct from the LIGO–Virgo collaboration's [tests of GR](https://dcc-lho.ligo.org/LIGO-P1800059-v8/public).

## Results from the archived event

On 15 December 2026 all [53 jobs](https://scheduler.invalid/?study=bb9dbc975035493cb1374ec2d4c9def2#studies) finished. At the specified radio geometry the following squared distances use 68 off-event windows. Smaller means better agreement. Each column has its own prediction threshold.

| Handedness or control | Joint | Hanford | Virgo | Joint with calibration sensitivity |
|---|---:|---:|---:|---:|
| Exchange −1 | 11.311 | 9.644 | 0.337 | 10.690 |
| GR −1 | 11.311 | 9.644 | 0.337 | 10.690 |
| Exchange +1 | 22.544 | **18.445** | 1.147 | 19.959 |
| GR +1 | 22.544 | **18.445** | 1.147 | 19.959 |
| Zero signal at both targets | 70.516 | 67.053 | 1.474 | 52.759 |
| Same response as Livingston | 139.902 | 134.217 | 13.879 | 102.536 |
| Pure transverse breathing | 33.706 | 30.857 | 0.521 | 26.177 |
| Nominal 95% limit | 27.703 | 14.581 | 14.581 | 27.703 |

A single Livingston record propagates through the two detector responses consistently with the joint measurement for both senses of rotation. The −1 branch also satisfies both individual checks. **The +1 branch misses Hanford**, even under the gain and phase sensitivity (16.600). The joint test allows deviations across twelve components and uses the full covariance. It need not reject every failure in a six-component subset. Respectively 44 and 9 of 68 leave-one-out background distances exceed or equal the joint scores for −1 and +1. At Hanford the corresponding counts are 14 and 2. Keep the two branches separate. A choice based on the Hanford measurement would need another test on unused data.

All 962 radio geometries per sign pass jointly. The ranges are 11.283–11.335 and 22.503–22.612. These are repeated calculations on one event. The largest absolute difference from the GR joint statistic is 3.58 × 10⁻⁷. The common geometry and incoming polarization assumptions leave very little difference for the data to resolve. The experiment checks a shared incident signal and the response of the arms. It supplies no independent derivation of the incident waveform or unique global state.

**Virgo alone permits even a zero signal.** Consequently the two reported site passes carry unequal information. The joint record rules out copying Livingston and predicting silence under either error treatment. The apparent exclusion of a pure breathing response disappears in the joint calibration sensitivity. The sensitivity column uses the nominal threshold for comparison only. Additional calibration uncertainty changes the conditions of the Hotelling calculation.

[Signed predictions, covariances and input hashes](https://scheduler.invalid/api/runs/286e7b2b09584fdd8363f397a479f042/evidence) · [Study revisions and collection](../../../../repo/continuity/composition.md)

The final evidence packet has SHA-256 `883c237b25ebd8bad6bb0d8d98e0ef0aea364bea776ade7dcdfc2d2a8bed641c`. Checking the complete chain of 53 packets and repeating the reduction reproduced the reported orientation grid and primary signed records exactly. Recomputing the controls locally agreed within 10⁻¹¹.
