# Has Hajduch reached GR/SR parity?

23 December 2026 · [Updated 31 December](#where-to-focus) · [Review protocol](status-protocol.md) · [Returned comparison](status.json) · [Matched binary tests](reaction/matched.json) · [Reproduction](#reproduction)

**All selected GR/SR successes have a working implementation under the original scoring rules. Full predictive parity remains unestablished.** A model can reach a measured band somewhere in an allowed range while missing the very setting at which GR passes. The binary calculations below distinguish these claims.

## What was counted

Both the ideal and stage-survival registers match the [latest full simulator replay](reaction/source/laboratory/response/crossing/flight_regression.json) by digest after using the scheduler's JSON format. The 980 passing software tests include checks that earlier failures remain visible.

| Scope | Result in each preparation |
|---|---|
| [Selected whole cases](../../relativity/individual/tide/coverage.json) | 62 covered. 49 pass directly. The 13 replacements all use cases already in those 49. |
| Separately scored components | 19 covered, including 12 velocity contrasts from one binary. |
| Additional J0651 calibration | Conditional. The recovered masses were chosen using the timing measurement. |
| [Full register across all sciences](../ledger.json) | 261 cases and 165 whole-case reference passes. The 52 unresolved entries comprise 5 whole cases, 32 components and 15 calibrations including 3 unscored. |

The full register preserves the original mechanisms. Its two unresolved entries inside the selected families are the original Sgr A* shadow and the extra J0651 calibration. The [shadow comparison](../../relativity/individual/README.md#sagittarius-a--which-prediction-passes) checks both mass priors for the same image. The [tidal response](../../relativity/individual/tide/README.md) keeps the inherited masses, spin and stored quarter. Neither recovery changes the original verdict. The [shared effective equations](README.md) reproduce the selected decisions with explicit assumptions about the exterior, inertia and transverse radiation. They reuse archived trajectories for Mercury and the Moon.

The [family selection](../../relativity/parity/audit.py) contains one case labelled SR, the pooled mass–energy ratio. In [separate laboratory checks](../../relativity/parity/results.md#the-laboratory-clock-rule) the lithium and muon readings pass. The original aluminium clock plot has a shared miss at 14.84 m/s. These checks cover specific observables.

## Four more explicit GR references

Searching the reference descriptions outside the selected families found four universal free-fall successes and two lunar forecasts that both models miss. The [existing common response](more.py) predicts zero differential fall when all supported energy contributes equally to gravitational and inertial mass. Each original comparison requires agreement within 1.96 combined standard errors. The last column is prediction minus observation in the row's units.

| Pair | Unit of Eötvös ratio | Measured ± one error | GR and shared rule, signed residual |
|---|---:|---:|---:|
| MICROSCOPE Ti alloy − Pt alloy | 10⁻¹⁵ | −1.5 ± 2.746 | +1.5 |
| Be − Ti | 10⁻¹³ | +0.3 ± 1.8 | −0.3 |
| Rb-85 − Rb-87 | 10⁻¹² | +1.6 ± 3.847 | −1.6 |
| Rb-87 − K-39 | 10⁻⁷ | −1.9 ± 3.2 | +1.9 |

The four pass in both preparations. Keep them separate from the original 62. The test assumes universal coupling. The [material derivation and controls](../../../gravity/material_universality/README.md) explain what would have to enforce it. A search for explicit names cannot guarantee complete coverage.

## How many binary clocks pass at nominal inputs?

The [audit](status.py) takes every distinct comparison in the [shared replay](edition.json) that measures an orbital period derivative. The original criterion permits an intersection with a range of forecasts. For a second diagnostic, hold the inputs at the recorded nominal values and retain the same measured band. Repeated reductions count once per system. Both calculations pass the same **four of eight systems** in this diagnostic. The other four have a shared nominal miss. A nominal input can itself depend on prior modelling.

| Binary | Shared model residual | GR residual | Nominal outcome |
|---|---:|---:|---|
| J1738, two timing estimates | −1.642 and −0.342 | −1.642 and −0.342 | Both pass |
| B1913 | −4.355 | −4.628 | Both pass |
| J1012, VLBI | +3.408 | +3.408 | Both pass |
| J2222 | +6.324 | +6.324 | Both pass |
| J0348, spectral | −22.834 | −22.834 | Both miss |
| J1757, NE2025 | −11.912 | −12.670 | Both miss |
| J0737, two projected orbits | −0.00271738 | −0.00271791 | Both miss |
| J0651, original and Brown central | +0.79758 and +1.28413 | +0.79758 and +1.28413 | Both miss |

Units are fs/s except for J0737 and J0651, in 10⁻¹² s/s. All eight have a range pass under the indicated comparisons. The separate J1012 EPTA calibration gives +20.008 fs/s for both models and a shared range miss. The four J0651 registrations use two nominal mass pairs and one survey. At zero spin, the timing-selected 0.277 and 0.520 solar masses give a residual of +0.05580. The [eleven adverse eclipses](README.md#what-still-matters-for-j0651) remain outside the successful eight-arrival comparison.

## Does the choice of radiation law matter?

**Yes, even when both pass the original range test.** We compared the [prompt and stored versions](reaction/README.md) at identical inputs. The prompt version emits directly and propagation still takes time. The other version retains half the amplitude for one crossing, rotating it with the mean orbit before release. At leading order the prompt prediction agrees with GR in every setting checked here.

For [J1757](../../../gravity/compact_binary/strong_fall/moving_shell/stress/delay/observations.md) the apparent rate is −5282 ± 2 fs/s. The accepted interval is [−5286, −5278]. Hold the conservative masses fixed. Before the common motion and Galactic correction, the prompt and GR predictions are −5274.34183 fs/s. Storage gives −5273.58385 fs/s. That difference enters at emission. Adding the same correction preserves it.

| Trial distance at nominal motion and Galactic field | GR and prompt | Stored | Within the band |
|---|---:|---:|---|
| 8.35 kpc | −5282.385 | −5281.627 | All |
| 13.40 kpc | −5286.376 | −5285.618 | Stored only |
| 16.50 kpc | −5278.335 | −5277.577 | GR and prompt only |

The [matched test](reaction/matched-protocol.md) crossed 401 distances with three Galactic corrections and five proper motions. At 967 settings all passed, at 114 only GR and prompt passed, at 86 only storage passed, and at 4,848 all missed. The comparison used the same inputs on each row. These are sensitivity trials for one measurement. The three dispersion estimates NE2001, NE2025 and YMW16 all give misses for all three laws at nominal motion and field. None of the example distances was inferred independently here.

For **J0737**, varying just the second projected orbital size also changes which law passes. In units of 10⁻¹² s/s the upper cut is −1.247624. At 1.51473255654 light seconds GR and prompt give −1.247624250 and storage gives −1.247623727. At 1.51488293350 light seconds only storage passes the lower cut. These sizes were chosen by inverting the GR rate near the cuts. The differences survive the two numerical resolutions and an independent calculation of emitted power. They do not bound omitted higher-order physics. The [full record](reaction/matched.json) retains the centre, original endpoints, signs and numerical tolerances.

The [regression tests](reaction/test_matched_grid.py) recovered every grid decision from the [previously saved rates](reaction/selection.json) in each preparation and checked both directions of disagreement with the earlier J0737 calculation. The scheduled comparison records a gap for storage under the stronger same-input check. The original range decisions stand. **Use prompt emission as the simpler baseline** and preserve storage as a distinct prediction. The data here cannot independently select a delay.

## Where to focus

**31 December 2026 · [Six additional binaries](../../relativity/individual/binaries/README.md)** We kept the orbital law fixed and inferred the masses from periastron advance and Einstein delay. Both prompt and stored emission passed the seven orbital decay readings at central inputs. Five readings passed directly and two remain conditional. J1913 lacks a printed kinematic correction and our J1829 subtraction differs from the authors’ account. The two distance reductions for J1946 share one system. The largest difference between the two emission predictions was 0.0067 of one quoted error. This [retrospective transfer](../../../repo/continuity/frontier.md#does-the-fixed-orbital-law-carry-to-binaries-we-never-used) leaves the earlier eight-system diagnostic unchanged.

**31 December 2026 · [Torque refinement](../../../repo/continuity/frontier.md#does-the-unassigned-source-torque-vanish-under-refinement)** The prediction was a decrease of at least fifth order from mesh 512 to the finest mesh. In the [1024 results](reaction/source/isotropy/order_finest_results.json), all 16 full-rule series met that forecast and all 16 mean-rule series missed. The residual continued to shrink for both. The tested measurement shows no plateau that would require a separate physical recipient of angular momentum.

**24 December 2026 · [Actuator comparison](reaction/source/rotation/flux/isolated/drive/README.md)** Equal spherical deformations in two orientations require unequal work on the tested finite links. The contrast is visible in the commanded force alone, and the direct field energy confirms it. For smooth pulses the difference shrinks rapidly under refinement with four-site placement. This locates a finite directional response before any choice of field angular momentum. The body is still driven at a fixed centre. The results leave the timing comparisons and register above unchanged.

The [Stanford tungsten result](reaction/source/laboratory/response/crossing/flight.md#what-changes-below-300-µs) is classified as atom interferometry. The extra +8.95 cm upper miss is against the published semiclassical curve. Shorter kicks still require an unmeasured field and timing choice. Further fits to the same pooled readings cannot establish those settings independently.

For the relativistic model, the remaining task is to generate the measured motion and radiation from the same material dynamics. The [rotating finite source](reaction/source/rotation/README.md) now has both independent shear components at a stationary centre. It reproduces the earlier exclusions and balances energy under reversal. The field rotation assigned separately within cubic groups gives an apparent loss even for a spherical source in isotropic space. A separate mechanical rotation from rest depends on the spatial domain. The earlier [surface measurement](reaction/source/rotation/flux/README.md) left a torque unassigned after accounting for angular transport and storage. The new refinement result concerns the extended eight-site measurement. A transfer to pulsars still requires a common definition of rotation and a material source that produces the field. The [full replay](reaction/source/rotation/regression.json) leaves the observational decisions unchanged.

## Reproduction

The audit reused both full register receipts. All six jobs at `5a13e07040705d65ef11258e1daf788feae200f3` completed, including 46 tests. The matched check completed nine jobs at `0a888acd16bd939d628e417fbb7320facf9268a3`, including 11 tests. These checks overlap earlier tests. The [two regression tests](reaction/matched_check.json) passed in `world-matched-check` at `ce27ef6c35dae2fd040051bc07037f6798f1848a`. The [Stanford collection](reaction/source/laboratory/response/crossing/flight-runs.md) also finished. No simulator law, original criterion or public release changed.

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 7b8bf441ddf9419486ec6192598464ac
python3 -S -m rip_queue.client fetch f60c19b1cd1f4dae8e6fabec460781ec
python3 -S -m rip_queue.client studies cd9c0e4bd5c0482cb0ac2c0ad97c473f
python3 -S -m rip_queue.client fetch 311a3e6719674ffd9315f40e2829f50f
python3 -S -m rip_queue.client fetch 4d291f594eaf4b6eac790436409cc3e9
```

[Audit study](https://scheduler.invalid/?study=7b8bf441ddf9419486ec6192598464ac#studies) · [Matched study](https://scheduler.invalid/?study=cd9c0e4bd5c0482cb0ac2c0ad97c473f#studies) · [Audit source](status.py) · [Matched source](reaction/matched.py)

Each fetched file under `build/brain-compute/results/` contains the corresponding evidence in `.files["summary.json"].data`. The two scheduler study names are `world-status` and `world-matched`. Use the pinned revisions above for idempotent submissions.
