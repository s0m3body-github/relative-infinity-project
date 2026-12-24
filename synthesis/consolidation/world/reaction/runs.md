# Node studies and collection

23 December 2026 · [Result](README.md) · [Frozen tests](protocol.md) · [Field protocol](lattice.md) · [Emission protocol](propagation.md) · [Queue instructions](../../../../ansible/README.md#queue-a-whole-study)

All numerical runs, checks and reductions use the shared scheduler. The previous publication study `259d46eb24d24c8f9fa88b6e9cc1464b` had completed. Its [seven-job verification](../publication.json) and the [frozen measurements](../edition.json) remain the baseline. No tagged source or published evidence was replaced.

| Study | Private revision | Study ID | Reduction ID |
|---|---|---|---|
| [world-reaction](periodic.json) | `dacdfc9bd26b4e461d08540fad1b246d8f59ccd4` | `79e0d696cd80441799aa27f3f969ea10` | `7ad3777689bf4ae4b709bc95402a0c17` |
| [world-evolve](forward.json) | `6302c2c13449cc757bbdb950707e10a287d6434a` | `394ae2d0e53e4b2c92d6d3ccdda92e67` | `e514d1aa10c14325b6d78c2b802a7957` |
| [j0651-debug-regression](regression.json) | `6302c2c13449cc757bbdb950707e10a287d6434a` | `4704a56d33194aec856eb091975b1915` | `d8efe20f32b445f2b4bb3ddf2aa4dc07` |
| [world-source](selection.json) | `7558dbed4ecab9bbcf11e7c6c2afbcc102af31b3` | `2b79b0f3fc3d445f86c8ba5fa3ff4612` | `bb98ff29db0749e1a1e0c1987c41da42` (failed), `f34e7702161b451ebfee3b3a70f00bcf` (replacement below) |
| [world-neighbours](neighbours.json) | `e3e6087a52d4f6998302386abfc8f9859c015cc7` | `02622fd1384f42d7aedfaaebf3d7000b` | `e68b92acde884575a7298dc06bf783d5` |
| [world-emitter](emission.json) | `f44e7b8a53dc3a0cf3b73318e516040639145808` | `7b54bb8fab084fb690e0921c7257ea4a` | `f738985933024774b57feaefe96fd141` |
| [world-time](step.md) | `155454c3c563fd6d29d8df4ea7067c6247bf7eda` | `e786bfb4b8a042759c8d83c3d8665151` | `2e482fb71da24390b2154e775bc22f37` |
| [world-check-time](verification.md) | `fea2fb34f446467a4abde4942057886f920d791f` | `f2f55b348e1f441ea7b8494c6d1875f6` | `8067381e847b4583a4a352b78ffe5f40` |

The first 125 jobs ran on Brain, D1 and D2 in groups of 16, 53 and 56. The 191 forward jobs ran in groups of 26, 77 and 88. The full simulator regression used Brain and D2. The 51 source trials succeeded. Their first reduction required identical floating-point preparations. The direct J2222 fast endpoint was −8.2850125608808 on D2 and −8.285012560880801 fs/s on Brain. These are adjacent binary64 numbers. The 70-digit decimal calculation from the published Shapiro inputs gives −8.28501256088078375… fs/s. The original observation is −14.3 ± 7.6 fs/s. The [replacement reduction](audit.py) at private revision `e34c80500554fa4881b7e1962ecb13fca4dc77a9` reused all 51 parents and checked their source hashes. It scores both preparations independently. It preserves those two endpoint values, requires equality elsewhere and keeps the original measurements and criteria. No calibration or physical law changed in the repair.

Collect each study from the project root. A fetched packet includes the parent digests. For each completed reduction the research data are under the summary.json entry in the packet.

~~~sh
python3 -S -m rip_queue.client studies 79e0d696cd80441799aa27f3f969ea10 --json
python3 -S -m rip_queue.client fetch 7ad3777689bf4ae4b709bc95402a0c17
python3 -S -m rip_queue.client studies 394ae2d0e53e4b2c92d6d3ccdda92e67 --json
python3 -S -m rip_queue.client fetch e514d1aa10c14325b6d78c2b802a7957
python3 -S -m rip_queue.client studies 4704a56d33194aec856eb091975b1915 --json
python3 -S -m rip_queue.client fetch d8efe20f32b445f2b4bb3ddf2aa4dc07
python3 -S -m rip_queue.client studies 2b79b0f3fc3d445f86c8ba5fa3ff4612 --json
python3 -S -m rip_queue.client fetch f34e7702161b451ebfee3b3a70f00bcf
python3 -S -m rip_queue.client studies 02622fd1384f42d7aedfaaebf3d7000b --json
python3 -S -m rip_queue.client fetch e68b92acde884575a7298dc06bf783d5
python3 -S -m rip_queue.client studies 7b54bb8fab084fb690e0921c7257ea4a --json
python3 -S -m rip_queue.client fetch f738985933024774b57feaefe96fd141
python3 -S -m rip_queue.client studies e786bfb4b8a042759c8d83c3d8665151 --json
python3 -S -m rip_queue.client fetch 2e482fb71da24390b2154e775bc22f37
python3 -S -m rip_queue.client studies f2f55b348e1f441ea7b8494c6d1875f6 --json
python3 -S -m rip_queue.client fetch 8067381e847b4583a4a352b78ffe5f40
~~~

The registered worker modules are [study](study.py), [integration](integration.py), [replay](replay.py), [audit](audit.py), [neighbours](neighbours.py), [emitter](emitter.py), [timing](timing.py) and [the independent check](verify_time.py). The scheduled regression runs simulator discovery, all measurements and the priority register in both preparations. The world-source trials use the 261-case supplement in an isolated directory. The private regression runs the original 260-case simulator. Do not mix their counts. The main tests and adverse cases stay separate from the trial laws.

## Independent field check

The four field batches finished. Brain, D1 and D2 completed 53/20/25 jobs for the original static force and wave tests, 24/44/30 for the driven tensor, 12/18/20 for the new step and 13/16/21 for the [positive-energy check](confirmation.json). The latter packet has SHA-256 `93407580e8eebdc621de3f5c2072bb4645866f65ae3e4224b6639c2c958244c5`. The two independent energies agree to within 1.28 × 10⁻⁸ in units of the continuum energy. Both strictly stable stencils improved the integrated energy at both high resolutions and all four durations.

At 384 cells the larger absolute sector errors on the face grid are 0.00001222, 0.00002992, 0.00011599 and 0.00019901 for durations 1/4, 1/5, 1/7 and 1/8, rounded. The same numerical clock left a small signal strictly before the nominal light arrival. The largest sampled early field scaled by radius was 6.61 × 10⁻⁹ or less for the face pulse. The direction splits in field and force both grew slightly for this pulse. At the final time the switched-on steady source on the midpoint grid also had a slightly larger force error. The `larger` lists in the packet retain all deteriorations by mesh and preparation. Interpolation after acquisition and the nearest-step readings are separate. Do not infer a measured propagation speed, an exact finite causal bound or an empirical limit on the cell spacing.
