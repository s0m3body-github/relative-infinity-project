# Which illumination history reaches the camera?

20 December 2026 · [Protocol and signed comparisons](protocol.md) · [Study IDs](jobs.json) · [Pilot jobs](pilots.json) · [Shortened test](interim.json) · [Automatic comparisons](joins.json) · [Actual scheduler snapshot](node-status.csv)

A fixed spread of pump intensities moves the first three measured displacements closer to their centres in both calculations. Could a change in **which portion of the cloud receives which light** leave its own signature even when the distribution of intensities stays fixed? We compare seven preparations of the drive, including two opposite directions around the same three intensity levels. The important observations are the positions inferred from the camera images. Work at the switch and transverse occupation are conditional calculations. There is no recorded laser history to select one sequence. Keep the question of what the apparatus actually did separate from the question of what either mechanism can reproduce.

## Combined comparison collected on 22 December

Brain completed `f635319511424fa3897e559f7177b51d` at `42868ce706c764d78e0e3b38553541351b1f805f`. The verified envelope SHA-256 is `62f3d0180a4053779d7221f1d316bb1b6d059729e303db829e90d174741edd60`. All 15 parent checks passed. With equal preparation both solvers meet all 11 displacement criteria for each of the seven illumination histories. The fixed spread lowers mean absolute standardized error from 0.536 to 0.407 for local and from 0.535 to 0.408 for wave. The ten-atom initial width still misses. The worst equal-preparation omitted tail reaches 0.0449 and the edge population reaches 0.00000942.

At 5 ms the equal-preparation fitted cycle-minus-reverse contrast remains positive in all five panels, spanning 0.01449–0.02118 cells per cycle locally and 0.01511–0.02145 for wave. At 15 ms both span zero. Changing the local energy origin shifts the fine-panel contrasts by +0.00077 and −0.00153 respectively. The sign at 15 ms is unresolved. These data do not select a mechanism or a unique illumination history.

## Six more speeds on 21 December

Brain returned [the curve panel](curve.json) in comparison `3ec5cfa1fd4f4c879ecad2f4d21532e0`, SHA-256 of the complete envelope `7f0990ea70edb11115deb9e3703fbaae552ae93dc5831d3b6f0666f654975e00`. At 10, 20, 30, 40, 50 and 60 ms both solvers remain inside two reported widths with the equal preparation under each of the seven illumination histories. The ten-atom initial width still misses. For cycle illumination the equal-preparation tails are below 0.001260, edge populations below 2.64e−8 and the panel state errors below 2.89e−11.

The strongest cycle-minus-reverse fitted contrast here is at 10 ms. Local predicts +0.03768 and wave +0.03947 cells per cycle, or +0.280 and +0.293 of the original displacement uncertainty. Raw centroids give +0.02289 and +0.02419. The apparent opposite fitted signs at 20 ms (+0.00058 and −0.00106) are both negative in the raw centroids. There is no paired order measurement. Preserve the energy-origin sensitivity and unresolved refinements at 5 and 15 ms. Check the combined job `f635319511424fa3897e559f7177b51d` after the three other studies finish.

## Refinement on 21 December

The [first refinement](initial-refinement.json) changes the conclusion about the sign. D1 returned comparison `0e6f75a302dc46fe9baf6ec89dd2d75b`. The table compares its equal-preparation fitted camera signal with `d504e10cfbca422bb62dcc04a5b63517`. All values are cycle minus reverse in cells per cycle. The last column changes the energy origin in the local calculation.

| Duration | Grid | Local | Wave | Shifted local |
| --- | --- | ---: | ---: | ---: |
| 5 ms | 16 × 10 | +0.01449 | +0.01511 | +0.01629 |
| 5 ms | 20 × 14 | +0.02117 | +0.02143 | +0.02194 |
| 15 ms | 16 × 10 | +0.00713 | +0.00707 | +0.00918 |
| 15 ms | 20 × 14 | −0.00878 | −0.00767 | −0.01032 |

At 15 ms even the raw centroids change sign in both dynamics. The instability reaches the predicted density moment before the Gaussian camera fit. Spatial resolution and the stencil change together here. The 5 ms sign survives but its magnitude moves substantially. The local energy-origin dependence remains larger than the separation between solvers at both finer-grid settings. Wait for the matched clock and spatial refinements before choosing a sign. These are hypothetical order contrasts, with no paired measurements.

The separate equal-preparation [fixed illumination](../series/README.md) report `7d6762078c0a485382cc81e867c3a214` retains all eleven primary readings for both dynamics at all three spreads. Broad illumination changes the mean absolute deviation in reported widths from 0.536 to 0.407 for local and from 0.535 to 0.408 for wave. The ten-atom width failure remains. These comparisons cannot select one law. Preserve the final order job `f635319511424fa3897e559f7177b51d`.

## First readings on 21 December

The earlier eleven-reading comparison `9fb74dde363a4e01a3cc41e4cea9f835` on Brain preserves all eleven primary passes for both laws. The mean absolute residual in quoted widths is 0.5363 for local and 0.5346 for wave. The ten-atom initial width misses all eleven in both calculations. These are shared observations.

D2 returned the early and reflected comparisons below. Each entry gives the fitted camera displacement for cycle minus reverse in cells per cycle. The equal preparation and the drive intensity distribution are held fixed. The reflected entries have their laboratory sign reversed for comparison.

| Speed setting | Local | Wave | Local with energy zero shifted | Reflected local | Reflected wave |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2.5 ms | +0.000548 | +0.000543 | — | — | — |
| 5 ms | +0.014489 | +0.015107 | +0.016288 | +0.014489 | +0.015107 |
| 15 ms | +0.007126 | +0.007065 | +0.009176 | +0.007126 | +0.007065 |

At 5 ms the order effect corresponds to 0.131 and 0.137 of the original reading's uncertainty. There was no measured order contrast. The local energy-origin dependence exceeds the local–wave separation at both 5 and 15 ms. Neither sign stability under reflection nor the small difference between methods settles that issue. Check the fine, time and space controls.

The original [comparison IDs](joins-original.json) used a module without its command-line entry point. Two jobs returned empty evidence. We verified their replacements on D2, replaced all seven comparisons using the same dependency lists and retired the five pending empty comparisons and their final join. No production calculation was cancelled. The [replacement join](joins.json) holds all 15 dependencies. The original totals below describe the initial submission.

## Scheduled work

The shared scheduler accepted **1,512 production sectors**. Each sector prepares an incoming set of modes once, carries them through the first half, and branches into the possible second halves without resetting the momentum, phase or local time levels. It reuses fixed-depth branches when compatible. The 7 studies include one reduction each, giving 1,519 jobs. Six shortened pilots, a regression job, an end-to-end check, seven comparisons with prior records and a final comparison bring the new total to **1,535**. These jobs are parts of one investigation on existing data. The spreadsheet of assignments is a snapshot. Refresh it before interpreting coverage.

| Study | Jobs including reduction | Thermal reduction | Comparison with archived images |
| --- | ---: | --- | --- |
| [order-clock](https://scheduler.invalid/?study=ebbbf64f6a7f4f4f9b93daf86ca56939#studies) | 145 | `4e9ca86938ac4d188c6db1996c6423ce` | `837580484c8b4b31972c1270602ea5a3` |
| [order-curve](https://scheduler.invalid/?study=10c9ead7e6584193bbb4ed34505520fa#studies) | 433 | `988645910c00422689e45577ad1fed7f` | `3ec5cfa1fd4f4c879ecad2f4d21532e0` |
| [order-early](https://scheduler.invalid/?study=e158cdd7007f452da8ac16f77f24079f#studies) | 217 | `6e6b1f9e609545ac907852db4060ea42` | `d504e10cfbca422bb62dcc04a5b63517` |
| [order-fine](https://scheduler.invalid/?study=6d217d647d8d4265bdf82e896dc7e4bf#studies) | 145 | `d17a60b3e7b24864ba301437d043f020` | `0e6f75a302dc46fe9baf6ec89dd2d75b` |
| [order-mirror](https://scheduler.invalid/?study=20f5df344ce04b55bbc5327d47defbbe#studies) | 145 | `b5c9ef7e36c34d669f80dec43bf68457` | `a80ee34f475e465f868adbcbd3807e9a` |
| [order-slopes](https://scheduler.invalid/?study=7e30012e1cb34144a193a3ebe1eb0ae9#studies) | 289 | `f3205b06ba82436197dc60d60f701091` | `a714a8cb94aa41738c45d75632369c6e` |
| [order-space](https://scheduler.invalid/?study=c2a0822a5cbc4290bcf913401a8a9ca0#studies) | 145 | `81563f006f2347279cd038d87328531e` | `012f523f097c4682b819906ccb5a3956` |

- The 19 tests and six pilot jobs ran at `937dfbbdd15743a413a10411c4e03893f99c55b2`. The tests cover the original detector, control depths, prior series, integer-cycle continuation of both solvers, independent branch storage and an independent potential-energy check. The six pilots finished. A CLI parameter type conversion rejected the initial numeric choice arguments before admission. The corrected submissions used string choices through the same scheduler API.
- The [seven grids](jobs.json) and [thermal reductions](analysis.py) use `f3728eea7d1aa76344c1179f93d6230a43d56dc8`. A reverse sweep has its laboratory sign retained and its images reflected for like-for-like comparison. The first state determines all weights. The local clock is fixed across all three intensities and the two energy origins, also when the native step of a stationary branch would change. The archived and the common-step predictions are stored separately.
- [Comparisons](review.py) use `fe0c2477f366a36f314d645dcf56cc0cdd6b8b38`. The [short test](smoke.py) uses `28fe60f154fb8f200341cc8948240416b670097d`. Reuse the [nominal images and static profiles](../series/README.md) at the measured settings and [three refined controls](../README.md). Each comparison depends on its new study and the corresponding older controls, including those still running at submission. The short test applies a null switch to old frames, then runs the full 72-sector image reduction on a shortened mirror drive. Its latter scores have no experimental interpretation.
- The final comparison `f635319511424fa3897e559f7177b51d` runs at `42868ce706c764d78e0e3b38553541351b1f805f`. All 15 dependencies were accepted. Its outputs include all 11 records, signs and lost passes versus the original calibration, the other nine controls, all five thermal choices, time and space changes, sign under reflection and the response to an arbitrary energy shift. Preserve misses, including the ten-atom initial width. Inspect maximum edge population, omitted tail and state checks before crediting a result.

## Collection

The 22:04 UTC snapshot has assignments on Brain, D1 and D2. The regression job passed, all six pilots completed, two production sectors completed and no job had failed. The packet from `e3f70855ceef49579ebe056d6ccae812` was verified through the scheduler fetch command. It contains an unshortened 2.5 ms run from low depth, including both alternatives for the wave and all three local continuations. The diagonal wave is reused. The shortened reduction `65a42293c0574e939acf92862edd4523` was still running. Check this too at collection. No mechanism is selected by a single sector.

The scheduler keeps working without this controller. From the project root, inspect the two original comparisons and the new one. Fetch only complete records. The worker snapshot command reads scheduler metadata and does no physical calculation.

~~~sh
python3 -S -m foundations.local_dynamics.motion_phase.connected_pump.links.circulation.probes.transverse.cloud.resolve.beam.order.workers
python3 -S -m rip_queue.client status 65a42293c0574e939acf92862edd4523
python3 -S -m rip_queue.client status 0bcd912ea0aa4f00ada69bc9fea3c023
python3 -S -m rip_queue.client status 7d6762078c0a485382cc81e867c3a214
python3 -S -m rip_queue.client status f635319511424fa3897e559f7177b51d
python3 -S -m rip_queue.client fetch f635319511424fa3897e559f7177b51d
~~~

For an earlier partial result, inspect each row’s comparison job. In the verified packet read `files["comparison.json"].data.results` for the speeds in that study. The combined packet uses `transfer.scores`, `transfer.signals` and `refinements` under the same data key. The diagnostic verdict describes successful computation. The measured tests remain in the signed data. Do not select a different illumination law for each reading or interpret the order contrast as an observation of time reversal.
