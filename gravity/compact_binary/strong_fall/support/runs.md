# Scheduler and evidence record

**20 December 2026** · [Study](README.md) · [Frozen gravitational tests](protocol.md) · [Local transport](links.md) · [Actual dispatch snapshot](node-status.csv)

The two studies and five individual entries are accepted through the shared scheduler. There are 581 entries including checks and reductions. Hardware assignments are observations made during dispatch. A dash in the host column means that no worker had yet been recorded. Queued work survives the controller. Check the live scheduler before starting any replacement.

| Work | Pinned private revision | Scheduler IDs |
| --- | --- | --- |
| Eight identity tests on D2 and 69 existing gravity regression checks on Brain, plus twelve measured cases | `c87b4a4a5bfb4743b35d8545f75dbd6144dc5801` | `e0156f4080314f3298a7e7ea8eddb1e3`, `4a02c013c87e419eb38da8b46226d5db` |
| [Gravity and material, 382 entries](https://scheduler.invalid/?study=398cce739c194567845fb8cadc25dbaa#studies) | `d03dc00317a56d454d52d8c38b44af2547b6ddb0` | Study `398cce739c194567845fb8cadc25dbaa`. Structure `5b0aebf7d869428b9b7e45f7ee558588`. Comparison `2c733faf472241d68c563b59c78425ab` |
| Published register reconciliation, one per parent measurement replay | `cb04b6f796ab244be514fd0903e2f45ac4f8fa0d` | Ideal `8416770c5fd04024b677b3fadf1061ba`, stage-survival `8fd984af15754b53a45ea450602dc199` |
| [Local transmission, 194 entries](https://scheduler.invalid/?study=a72bf037270343cd812588b2087b1cb0#studies) | `88978be01ba089bd5909e8ee7ef8edca39f99623` | Study `a72bf037270343cd812588b2087b1cb0`. Tests `94a47f88763d446eb01fc9a5630d9cde`. Comparison `e7350f04d8214990a0d7109ae97111e0` |
| [Joint reading](joint.py) of the two comparisons, dependencies verified | `7b239746851cba028dbc2885ec7de0b48867892c` | `bd447e72544c4508b2d316306e72b9e1` |

## Records checked during dispatch

- The gravity study finished all 15 material and orbital packets during dispatch. It reuses five matching early orbital solutions at [the exact earlier protocol](../../../../repo/publication/diligence/clock-runs.md). The single-transfer shell signs and eight-thousand-layer numbers come from Brain `c2432a79ff99445c87f464ae5c19d88f`. The two independent variables for integration at central log enthalpy 0.18 are in `9ed610d43a234bac9eecc3098c6f6566` and `ea6ef3bafcb74f5ebb6e2bbe46c1dae8`. The two-stage orbit examples are Brain `ce39083c68034401a0ee49d957f3c652` and D2 `bd89615fc84742ff8713db5ae0fd2ffc`. D1 completed both the eight-stage product `fd3bb05432f346e9835deaa5d4049cf6` and 64-stage constant-tension case `332c0a9c77c8493483e67e1bf3ce84c3`.
- Four new link tests, four original solar tests and the five-reading solar control passed. For the six-neighbour signal table use `5b9058a0ae874e5a83b5db03260afdae`, `55d5232a7def44d7916a60e0960da632`, `19df2d7adcfb4c31b00be3512e788613` and `26c2f7063466484f9c4d24bfbc923a2c`, in that order. The twelve-neighbour example is `9a3bffb386754585ac52d78ce38eb03e`.
- All 968 simulator discovery tests passed on the pinned base. Measurement and parity runs deliberately return a scientific gap while open cases remain. In each preparation they scored 260 cases with 131 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only passes. The priority command gives 55 unresolved items. The source pinned at dispatch predates the combined lunar rotation registration and the optical interval adjudication. This version differs from the publication.
- The [reconciliation runner](../../../../repo/publication/diligence/reconcile.py) uses a private [eight-file snapshot](../../../../repo/publication/editions/2026-12-14-register-overlay.tar.gz) of the existing local registration sources, two tests, lunar forecast and priority table. Each job applies those files in its own scratch directory. The existing working files and the 260-case run are unchanged. Compare each original per-report hash with its replay and compare every verdict and observation count to the [frozen publication](../../../../repo/publication/editions/2026-12-20.1-final.tar.gz). Check priority decisions separately against the archived extracts. The supplement has SHA-256 `7a5af91d1db9d7c9795710af706b9dce13050933d2b46a8911402d919ac69d71`.
- The ideal preparation reproduced all 260 common report hashes and all 261 published verdict pairs. The additional case is `lunar-combined-rotation`. All seven supplemental checks passed. The published rules have 165 reference-passing cases, 52 open items and two decisions under a merged interval. Neither hydrogen decision erases a failure or supplies positive support between the two intervals. Collect the stage-survival receipt separately.

## Completed comparisons on 21 December

The [final scheduler snapshot](node-results.csv) retains the original IDs and their hosts. Brain completed the 382-entry gravity and 194-entry transport studies with D1 and D2. Brain returned the structure, gravitational, transport and joint comparisons. D2 checked the three linked receipts, all stellar inputs and the separation between covered and straddling intervals in `a82b17af5dc44fc2b865c23859ba173f` at `25d5344eb68a1c85c1a68d7e3d6a67ad88eebc02`. [Result](results.md) · [Returned comparison](results-20261221.json)

The D1 stage-survival replay finished its computation but the returned archive contained absolute links from the temporary source overlay. Brain rejected that transfer. We saved [the original D1 report](../../../../repo/publication/diligence/stage-worker-8fd984af.json) before retiring the retrying job. The replacement removes the temporary tree on exit and retains the archive checks. D1 completed `ee3a7070cb154688bde97137bfe1507b` at `42868ce706c764d78e0e3b38553541351b1f805f` with parent `d68511b699a145fb8c00e1a127323a7d`. The [three original records](../../../../repo/publication/diligence/stage-extract.json) were checked against that parent's report hashes before comparing individual fields.

The [verified replay](../../../../repo/publication/diligence/stage-comparison-20261221.json) remains a **gap** under exact hashing. All three differences were numeric. Largest absolute changes were 1.55 × 10⁻¹⁵ in the Stanford position diagnostic, 2.22 × 10⁻¹² statistical widths in the three-cloud residual and 4.44 × 10⁻⁹ microradians in the tungsten residual. The scale is consistent with floating-point differences. No implementation cause has been isolated. Both preparations reproduced all 261 verdict pairs and record counts, 52 open items and two merged decisions. The new gravity study has no entries in those counts.

## Collection

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 398cce739c194567845fb8cadc25dbaa
python3 -S -m rip_queue.client studies a72bf037270343cd812588b2087b1cb0
python3 -S -m rip_queue.client status bd447e72544c4508b2d316306e72b9e1
python3 -S -m rip_queue.client fetch 8416770c5fd04024b677b3fadf1061ba
python3 -S -m rip_queue.client fetch ee3a7070cb154688bde97137bfe1507b
python3 -S -m rip_queue.client fetch a82b17af5dc44fc2b865c23859ba173f
python3 -S -m rip_queue.client fetch 5b0aebf7d869428b9b7e45f7ee558588
python3 -S -m rip_queue.client fetch 2c733faf472241d68c563b59c78425ab
python3 -S -m rip_queue.client fetch e7350f04d8214990a0d7109ae97111e0
python3 -S -m rip_queue.client fetch bd447e72544c4508b2d316306e72b9e1
~~~

Fetch completed records only. Read the verified JSON in `build/brain-compute/results`. The joint file is `shared-law.json`. Check the sign of the clock and transit discrepancies, actual central preparations, numerical warnings, both image priors and flagged S2 position. Entries labelled ambiguous under a dwarf bound cannot be counted as successes. The earlier [optical pump studies](../../../../foundations/local_dynamics/motion_phase/connected_pump/links/circulation/probes/transverse/cloud/resolve/beam/order/README.md) run independently. Their shortened thermal and camera test `65a42293c0574e939acf92862edd4523` passed on Brain.
