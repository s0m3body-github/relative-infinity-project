# Positive propagation bonds and matched source tests

24 December 2026 · [Findings](README.md) · [Queue](../../../../../../ansible/README.md#queue-a-whole-study)

Collected [all 58 placement jobs](../rotation/flux/isolated/drive/runs.md#collect-first) first. Study `bc3f476718c94cffa1130ad528a08ecb` at `cf4ef6af02fc48a11317eda425129466a72fdacf` has comparison `eaa16bf7d28943c0a203ac16b6c30cff`. All calculations below use the shared Brain, D1 and D2 scheduler. Each study includes its dependent reduction. Revisions identify the private scheduler source.

| Study | Jobs | Pinned revision | Dashboard and study ID | Reduction |
|---|---:|---|---|---|
| world-isotropy-survey | 67 | `b6b841f4e33f2cb93d4e00c21ceddc17e154dcb6` | [`4dbd5d908ee44d52b2edfc2e66e3737f`](https://scheduler.invalid/?study=4dbd5d908ee44d52b2edfc2e66e3737f#studies) | `0c740ed99f2c4b7f99a3f858e7e600ba` |
| world-isotropy-cover | 66 | `a3c0876086e48a1b052b7a7f6e9962830e6dce21` | [`3bf9c439189540eaaa17da696b3e3a51`](https://scheduler.invalid/?study=3bf9c439189540eaaa17da696b3e3a51#studies) | `bd91ebcc89134e3092a094b32cee54d8` |
| world-isotropy-extended | 130 | `1295319221363f2c7dbc2eec17b41d36ba2f15bb` | [`25b6caaeb7894fe5a7cbbc7b5fd75477`](https://scheduler.invalid/?study=25b6caaeb7894fe5a7cbbc7b5fd75477#studies) | `29d4c0ebe7dd4daebb5ba657ae0411c1` |
| world-isotropy-witness | 66 | `a35f15d69c0b8061508f1567b0c361ede0c8185b` | [`4f0461b93d5d4bb09785e7a1e08fe334`](https://scheduler.invalid/?study=4f0461b93d5d4bb09785e7a1e08fe334#studies) | `da2b4c385ef2405a803470fc6a0adc93` |
| j0651-debug-regression | 6 | `ae2e3b98f116753b0cc42d38fd63eca97f989a70` | [`31f32bcc4d454950acbdd870f91f1c86`](https://scheduler.invalid/?study=31f32bcc4d454950acbdd870f91f1c86#studies) | `c99b24f8f6a6440c86a08af96e30b112` |
| world-isotropy-drives | 181 | `a6d44f653eb2dea738ebaf741afabf3262bff0e4` | [`3123dcb246684016ba775e43d078dfc8`](https://scheduler.invalid/?study=3123dcb246684016ba775e43d078dfc8#studies) | `95d63861562542e494270d08b706ab01` |
| world-isotropy-free | 310 | `48cf254ab5ab8efb09edf747758de39e502e4f8e` | [`0ec1cadc6f0444d79358134086157bdd`](https://scheduler.invalid/?study=0ec1cadc6f0444d79358134086157bdd#studies) | `e54c89a834b1409bb62b8989d035e331` |
| world-isotropy-rounding | 9 | `0350132930e1e29c73e23a91484310ad71750087` | [`0dd212a2494b439b8fb36e2caf03f129`](https://scheduler.invalid/?study=0dd212a2494b439b8fb36e2caf03f129#studies) | `c513bc31cc2f433aa9c8442a1c44ea80` |
| world-isotropy-images | 47 | `e4bde8892aa1cdcf4530428c30a21f8815b3c339` | [`17ef023672634fc2b601ab9c170e8191`](https://scheduler.invalid/?study=17ef023672634fc2b601ab9c170e8191#studies) | `20dd1dbdaf414477be6faf9deb52225b` |
| world-isotropy-static | 50 | `70b74fc76c37bdaa1daca679e12ad86ad7c371c3` | [`c113350d40f54c878e05718671506cd8`](https://scheduler.invalid/?study=c113350d40f54c878e05718671506cd8#studies) | `6f09732f7f3f45e7b1cfede664e52927` |
| world-isotropy-fixed | 290 | `d4beabcbe7bfb1f29f8dffda9a580d6dc54aa88b` | [`8bcf280c3ce14b7fa413569b4ab20e09`](https://scheduler.invalid/?study=8bcf280c3ce14b7fa413569b4ab20e09#studies) | `b37b7d250f8b4a8abcb0772ea9a292ed` |
| j0651-debug-regression | 6 | `6a8be58397a1f3500fddb1ea709499ac6683a5ca` | [`0f9f5e9130954395a18214f576e084d3`](https://scheduler.invalid/?study=0f9f5e9130954395a18214f576e084d3#studies) | `fbbc0d13138044bdb4e61570893840c6` |
| world-isotropy-torque | 349 | `f9ea38a888804699e647192c273b0711029311db` | [`644572d66777468b952c2efe24c2a74d`](https://scheduler.invalid/?study=644572d66777468b952c2efe24c2a74d#studies) | `70cf2084622a4502aaf40526dfe9ff7f` |
| world-torque-onset | 350 | `e0e8a07b2622a983b6c4acb1f53d28fc88598653` | [`d4a63394c7e14de2916a9f0fa975d9d4`](https://scheduler.invalid/?study=d4a63394c7e14de2916a9f0fa975d9d4#studies) | `da96179c607749f5b6efd81b74e28e54` |
| j0651-debug-regression | 6 | `76cd9cf8b36147a21c420b5797aa496ecf8327a4` | [`ee2de11c55a5446186e9cac6ca24849e`](https://scheduler.invalid/?study=ee2de11c55a5446186e9cac6ca24849e#studies) | `e08fbb618cde436386c55a5b1e666861` |
| world-torque-moment | 349 | `8022e5488800dbe38fde07e0c7d8e0f0066919ce` | [`994669a8c4624a7bbc317748dfb4d17c`](https://scheduler.invalid/?study=994669a8c4624a7bbc317748dfb4d17c#studies) | `91104f9c48a04b2e938c2b40007214fb` |

- `world-torque-moment-check` ran as `dd9f72476fba4e3baf8c88e8e794694b` at `76cd9cf8b36147a21c420b5797aa496ecf8327a4`. D1 passed the [three tests](moment_tests.json) of the radial inverse, component interpolation and returning impulse before the full comparison.
- `world-isotropy-audit` ran as `602816891f6d4dd08cdac04350f4bec4` at `99c7ac35a5bcb03174a9f431ab580329a5285e8c`. The [second cover](audit_results.json) reports no flags with seven tests.
- `world-isotropy-check` ran as `7e11597936a54fd387b675931e317a6d` at `ae2e3b98f116753b0cc42d38fd63eca97f989a70`. The [ten checks](checks.json) cover both selected roots, link and material weights in real space, retarded work and releases.
- `world-isotropy-spatial-check` ran as `b5689dee161a47d79447197d649b3d22` at `6a8be58397a1f3500fddb1ea709499ac6683a5ca`. All [three tests](spatial_tests.json) passed before the angular study.

## Collect first

Collected the 349-job [comparison of twelve angular instruments](moment_results.json), including the score of all 348 parents. Brain completed 161 jobs, D1 completed 96 and D2 completed 92. All eight [predictions](higher.md) passed. The two primary trial IDs are `52dfd10c2cda42289832ca1e77c0c78d` for 1/16 and `f9dc62a6879e48d69b6c53f78574f773` for 1/32. The [results](angular.md#twelve-instruments-on-the-same-motion) preserve both residuals. The [expansion study](../../../expansion/runs.md) tests the new question separately.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 994669a8c4624a7bbc317748dfb4d17c
python3 -S -m rip_queue.client fetch 91104f9c48a04b2e938c2b40007214fb
jq '.files["summary.json"].data | {tests, flags, maximum, decisions, missed, counts, channels}' build/brain-compute/results/91104f9c48a04b2e938c2b40007214fb.json
python3 -S -m rip_queue.client studies ee2de11c55a5446186e9cac6ca24849e
python3 -S -m rip_queue.client fetch e08fbb618cde436386c55a5b1e666861
jq '.files["summary.json"].data | {tests, ideal:.results.ideal.counts, stage:.results["stage-survival"].counts}' build/brain-compute/results/e08fbb618cde436386c55a5b1e666861.json
~~~

For completed comparisons use these retrieval commands.

~~~sh
python3 -S -m rip_queue.client fetch dd9f72476fba4e3baf8c88e8e794694b
python3 -S -m rip_queue.client studies d4a63394c7e14de2916a9f0fa975d9d4
python3 -S -m rip_queue.client fetch da96179c607749f5b6efd81b74e28e54
jq '.files["summary.json"].data | {tests, flags, maximum, counts, largest, cut}' build/brain-compute/results/da96179c607749f5b6efd81b74e28e54.json
python3 -S -m rip_queue.client studies 644572d66777468b952c2efe24c2a74d
python3 -S -m rip_queue.client fetch 70cf2084622a4502aaf40526dfe9ff7f
jq '.files["summary.json"].data | {tests, flags, maximum, original, previous, controls, largest, cut}' build/brain-compute/results/70cf2084622a4502aaf40526dfe9ff7f.json
python3 -S -m rip_queue.client fetch c513bc31cc2f433aa9c8442a1c44ea80
python3 -S -m rip_queue.client fetch 20dd1dbdaf414477be6faf9deb52225b
python3 -S -m rip_queue.client fetch 6f09732f7f3f45e7b1cfede664e52927
python3 -S -m rip_queue.client fetch b37b7d250f8b4a8abcb0772ea9a292ed
python3 -S -m rip_queue.client fetch b5689dee161a47d79447197d649b3d22
python3 -S -m rip_queue.client fetch fbbc0d13138044bdb4e61570893840c6
python3 -S -m rip_queue.client studies 3123dcb246684016ba775e43d078dfc8
python3 -S -m rip_queue.client studies 0ec1cadc6f0444d79358134086157bdd
python3 -S -m rip_queue.client fetch 95d63861562542e494270d08b706ab01
python3 -S -m rip_queue.client fetch e54c89a834b1409bb62b8989d035e331
jq '.files["summary.json"].data | {tests, flags, maximum, missed, cut}' build/brain-compute/results/95d63861562542e494270d08b706ab01.json
jq '.files["summary.json"].data | {tests, flags, maximum, original, changed, missing, excluded, cut}' build/brain-compute/results/e54c89a834b1409bb62b8989d035e331.json
~~~

For full trial packets, append `--fetch` to the study command. Read `.files["reading.json"].data.row` for one trial. The verified angular reduction is archived from `.files["summary.json"].data` as `moment_results.json` here. Keep flags and missed predictions even when the jobs completed.

- [Twelve instruments](moment.py) records all seven signed peaks and ends, three tilted readings at tick one, the odd peak and end, its peak tick and the first tick with magnitude above 10⁻¹⁰. The three rows of `parts` are the odd contributions at tick one, the odd peak and the end. Columns are density, momentum, stress, static position and static velocity. The summary keeps the two main instruments and all twelve at n = 512 for the smaller inertia. In `counts` read the number of cases, improvements in absolute odd peak, new peaks within the threshold and earlier peaks within the threshold. Only `decisions` scores the eight forecasts, using the individual signed kick peaks. Compare `extended_four` and `adjusted_eight` separately.
- [First return](onset_results.json) records the first tick after each kick, the even and odd combinations and the coefficients at each inertia. In `counts` read total cases, bounds above the threshold and bounds still above it after the sensitivity allowance. In `cut` read the lower bound, even and odd readings at the original step for the adjusted four-site instrument and its largest absolute reading across the two steps and three launches.

- [Spatial torque](torque.py) retains the full seven launches and all four instruments in each trial. The comparison keeps the three tilted launches with both impulse signs, the native, fixed and isolated readings and the largest full-history differences. Compare the mechanical rest peak with the corrected four-site angular reading. Check the source and static terms separately, including the kicked cases. Keep earlier impulse and charged-field discrepancies. The spatial result does not itself assign a physical recipient.
- [Fixed calibration](fixed_results.json) reports no flags and all twelve forecasts pass. The keys follow the free series. `B` and `D` denote one installed change at a time. `fixed` changes both in the periodic field. `wave` uses the isolated propagator with the periodic static return. `isolated` also removes the static copies. Read the [findings](findings.md), [isolated subtractions](static_results.json) and [frequency enclosures](image_results.json). The [guard](fixed_regression.json) gives the same 980 tests and both reports as the preceding regression.
- The [original release comparison](free_results.json) preserves its step exclusions and one failed point reading. The [arithmetic replay](rounding_results.json) identifies the affected column without revising the earlier threshold. The [drive comparison](drive_results.json) retains the eight forecasts and their adverse controls.

- [Drives](drives.py) use keys model, side, n per unit length, time step, inverse radius, density and placement. Read `columns` for the two principal works in units MΩ², four angular contrasts in units MΩ, signed work difference and fraction of the mean. Retain the single spike and both inverse durations. The eight predictions under `cut` use the unit box, spherical density and eight-site placement. Compare `full` and `old` at fixed step. Check both work shifts. The separate `native` result uses the new geometry clock. The volume and isolated differences are diagnostics. Only a like-for-like old periodic control enters the numerical reproduction check.
- [Free releases](free.py) use model, n, inverse radius, density, placement, normal, step and inertia index in the [original order](../release.py). The first 15 columns follow the earlier release archive. The next is the signed mechanical rotation at the largest magnitude from tilted rest in units 2MΩ. For each of seven preparations keep the last pair of rates, energy rate minus the weak estimate, peak absolute charge change and signed final change. A missing logarithm preserves a zero or sign crossing. Check `stability` on all rows, especially the shortest wavelength point source and the longer geometry tick. Nonpositive inertia, field or coupled step exclusions are distinct. Read `changed` and `missing` before using the old model as a control. Compare the slopes and the signed rotations separately. Keep the four tilted normals on the smaller meshes and the original failures.
- The [geometry](witness_results.json) and published comparisons are fixed. Selecting a different successful cubic start after reading a drive is a new fit. An improved pulse result alone cannot establish autonomous angular momentum balance.

## First 512-cell readings

The following trial IDs are the common-step examples in the [work and release tables](README.md#work-and-release-at-512-cells). The upper and lower masses and both durations share packets. Use `python3 -S -m rip_queue.client fetch ID` to retrieve each trial.

| Radius | Operator | Drive | Release |
|---|---|---|---|
| 1/16 | old | `8406ff1e1e8647af9f7a13885b0114e7` | `938b39b07ca64527aaa9fb0dc59bbc82` |
| 1/16 | full | `32c39f150b3a40d1b88f0b913c4b1e9b` | `ae528f6d12824a49a9d379189443eda5` |
| 1/16 | mean | `6f290d0f76104399a04a2a693c06083b` | `0797cb0b865b435bb9f638ca5c0a1c19` |
| 1/32 | old | `683fb2398f1e4237a763820598b9a02a` | `f59e217cd1544ff2a10b048df9676dbc` |
| 1/32 | full | `de385be8c5334dcc850c9499b56526e5` | `701eee642910456f80dbf246ce059abc` |
| 1/32 | mean | `e8903933a59341a197ebc4d408e84f11` | `6d3d52ab20ee491f99ed3de8637613fc` |

## Returned evidence

The [survey](survey_results.json) preserves its two mistaken coordinate tests and the [first cover](cover_results.json) the subsequent corner arithmetic failure. The [audit](audit.py) checks the correction and reconstructs the original matrices before applying its vertex bound. The [extended trials](extended_results.json) used only geometry, followed by [exact checks](witness_results.json) on all cubic trials. The one failed cubic input remains in `failed`. In the [full regression](regression.json) the two measurement and two parity jobs carry scientific gaps. The simulator tests passed. The two preparations match the earlier reports.

~~~sh
python3 -S -m rip_queue.client fetch 0c740ed99f2c4b7f99a3f858e7e600ba
python3 -S -m rip_queue.client fetch bd91ebcc89134e3092a094b32cee54d8
python3 -S -m rip_queue.client fetch 602816891f6d4dd08cdac04350f4bec4
python3 -S -m rip_queue.client fetch 29d4c0ebe7dd4daebb5ba657ae0411c1
python3 -S -m rip_queue.client fetch da2b4c385ef2405a803470fc6a0adc93
python3 -S -m rip_queue.client fetch 7e11597936a54fd387b675931e317a6d
python3 -S -m rip_queue.client fetch c99b24f8f6a6440c86a08af96e30b112
~~~

For a deliberate reproduction use `python3 -S -m rip_queue.client start NAME --revision SHA` with the table entry, or `python3 -S -m rip_queue.client submit NAME --revision SHA --key NAME-SHA` for a single job. Use the original manifest at its specified revision. Leave the calibrated simulator cases and previous physical discrepancies in place.
