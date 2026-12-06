# What an electron leaves behind in hydrogen

Research update · 6 December 2026

Williams and colleagues measured which orbital hydrogen occupies after an electron strikes it. The finite collision model uses Coulomb interactions and spin exchange. Replacing three radial basis functions with isolated-atom 3s, 3p and 3d shapes keeps the primary target at 34 orbitals. This improves the calculated 1s–3p oscillator strength from 0.0866080 to 0.0791212 against the isolated-atom value of 0.0791016. No collision count sets the new shapes. [Atomic input protocol](protocol.md) · [Williams et al., experiment and reference curves](https://researchportal.murdoch.edu.au/esploro/outputs/journalArticle/Differential-cross-sections-for-excitation-to/991005543860207891)

| Observation | Revised primary target without an extra contact | Published reference |
| --- | --- | --- |
| 54.4 eV third shell | 17/17 angular readings and 3/3 integrals within two plotted statistical bars | PECS covers all 17 angles |
| 19.6 eV third shell | 11/13 angles and 3/3 integrals | PECS covers 11/13 angles and 1/3 integrals. Wang covers all 13 angles |
| Six weighted elastic-to-excited ratios at 100 and 200 eV | 6/6 within three quoted errors, also under each of three molecular corrections | The coupled-channel optical calculation covers all six |

The two lower-energy angular misses require incompatible changes to the common absolute normalization. At 20° the 3s reading needs a scale of at least 1.0728, while at 10° the 3p reading permits at most 0.8503. The 36-orbital control also misses the 54.4 eV integrated 3d reading. The detector replay includes both controls, a uniform contact that fails at 54.4 eV, and the 200 eV polarization miss. [Signed errors by orbital](angular-residuals.png) · [Ratio measurements](https://doi.org/10.1088/0022-3700/20/17/031) · [Optical reference](https://doi.org/10.1103/PhysRevA.41.5916)

## The 100° limit

A separate experiment measured **summed 2s and 2p excitation** at 54.4 eV and 100°. Its printed two-standard-deviation interval is **0.00542–0.00660 Bohr²/sr**. On the revised primary target, a reciprocal contact calibrated on 25 independent 100 eV counts gives 0.004368. Allowing every strength from −1 to +1 raises the upper bound only to **0.005012**. The published optical result, **0.00553**, lies inside the measured interval. The bound covers this target and this contact law. [Williams measurement](https://doi.org/10.1088/0022-3700/14/7/014) · [Original table](../../data/williams_original.csv) · [Strength protocol](strength-protocol.md) · [Numerical enclosure for all 45 settings](data/strength-bounds.json)

The enclosure uses 8,192 equal cells in strength. In each cell, a bound on the derivative of the outgoing amplitude times the half-width, plus a numerical allowance of 10⁻¹⁰, bounds the change from the centre. Squaring the upper amplitude gives the cross-section ceiling. Omitted orbitals are a separate source of uncertainty.

## Reproduce the detector scores

From the repository root, run the following command. The first status column scores the finite model and the second scores the named reference. Add `--json` for the individual readings, uncertainties, predictions, and the archived 100° enclosure. This replay uses the saved scattering outputs. The two simulator preparation choices give identical records for these collision experiments.

```sh
python3 -S -m quantum.electron_current.collision_light.response.spectral_target.score
```
