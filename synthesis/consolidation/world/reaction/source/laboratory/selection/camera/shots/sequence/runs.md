# Trial order and complementary ports on Brain, D1 and D2

23 December 2026 · [Findings](README.md) · [First camera study](../../runs.md) · [Earlier shot statistics](../runs.md) · [Scheduler](../../../../../../../../../../ansible/README.md#queue-a-whole-study)

Before starting, confirmed all 38 jobs of `1d022734ede34c85b96f419ae7e0f376` at `10c59e5afd58a437f3dc81a4556445d44f1e1cfd` and verified that reduction `746e49bf7b2042f88caf091550de406d` matches the archived summary byte for byte. All numerical work, including tests and reductions, ran on the shared queue. The controller prepared source and submissions and collected evidence. Read each listed JSON as the summary of the verified fetch. Its inputs record the parent IDs and hashes.

| Study | Private revision | Study ID | Reduction | Evidence |
|---|---|---|---|---|
| j0651-debug-regression | `cdaefb1c5ec68a47767511cb5f7624ef8dd2dcb0` | `ab75f0e5c3564f87acdfa905d4cf8832` | `eadd736338264fa19f78bdda2934cace` | [regression](regression.json) |
| world-trial-order | `e642578190a75276cfedeaf6482e54700979844e` | `bf155a2151314cd3b5d1e7fd89ae8961` | `fc69091ece5d45e9861b955a75c6f57e` | [order_results](order_results.json) |
| world-trial-motion | `6121dabdd990e2d41017a92f425fd3a8aa974592` | `32f8271352914ad4ab85b9fe948bb59a` | `c19d1c42437349abad2e640a805bdaac` | [motion_results](motion_results.json) |
| world-trial-ports | `af09874be225a141c03462528d33f60ecb0fa4d2` | `e56289068fdb4c8f981f6c34d32a218d` | `665c507dcdf643ffa76c25ccf292eb05` | [ports_results](ports_results.json) |
| world-trial-flux | `1f246d30eceaafe8a3d70ad7d10cc2db060ac0ad` | `61a44c7fcad24e80949e13dd9221ca14` | `1f76d0bb70714a7c910e94af80d4fa2e` | [flux_results](flux_results.json) |
| world-trial-aperture | `cbe97c2f2c4e2de1a4b8802548464f0ebe40e3a8` | `888d386d409b469bb2cb0376a2d99081` | `7249ce30c74f43f392b6c00e0bd06e02` | [aperture_results](aperture_results.json) |

## Diagnostics and provenance

After the repository-wide commit, the first API call for the simulator replay reported that the revision was outside private main. The remote already pointed to that exact commit. The same pinned request reached Brain through its quorum endpoint. Only one regression study was accepted. Six jobs completed and all 980 tests passed. In both preparations, 261 cases and 9,284 readings give 132 shared passes, 33 reference-only passes, 83 shared gaps and 13 candidate-only passes. The priority ledger has 52 open entries. Its change from 55 reflects the newly committed combined lunar replay and two merged hydrogen entries, separately from this optical research.

All 133 jobs in the order study completed. Five tests on order statistics, 14 timing and Bragg tests, 13 phase tests and 17 clock tests passed. Each trace uses 16 independent batches of 8,192 permutations. Each batch shares its shuffles between the two readings of marker position.

All 98 motion jobs completed. Five tests check the constant-rate limit, the pathwise error inequality, the density bound, inversion and the observed sequence. The 96 simulated batches retain each family, noise setting and the two independent halves.

All 119 jobs for the paired images completed. Five tests passed, including the deliberate change to the held-out port. The largest change in the Gaussian aperture integral at the finer quadrature was below 3.5 × 10⁻¹⁵. Preserve the upper-only solution at the maximum wavelength, all omitted-strip results, and the zero-blur failures.

The direct sum study completed 38 jobs. Four tests passed. Refining the quadrature changed the largest visibility difference by less than 2.6 × 10⁻¹³ and the error on held strips by less than 2.7 × 10⁻¹⁰ in normalized units. The two profiles share information between sum and difference.

The final 20 jobs checked the continuous aperture and wavelength intervals at two grids. Four more tests passed and the decision relative to the 5% requirement was resolved in every interval family. The coarse 0.038665 upper bound for the full asymmetric case with blue calibration tightens to 0.038019. No numerical flags remain. See [the assumptions](aperture.md) before applying it to a mask.

All six reductions were fetched. No study from this batch remains pending.

## Inspect and collect

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies ab75f0e5c3564f87acdfa905d4cf8832 --json
python3 -S -m rip_queue.client fetch eadd736338264fa19f78bdda2934cace
python3 -S -m rip_queue.client studies bf155a2151314cd3b5d1e7fd89ae8961 --json
python3 -S -m rip_queue.client fetch fc69091ece5d45e9861b955a75c6f57e
python3 -S -m rip_queue.client studies 32f8271352914ad4ab85b9fe948bb59a --json
python3 -S -m rip_queue.client fetch c19d1c42437349abad2e640a805bdaac
python3 -S -m rip_queue.client studies e56289068fdb4c8f981f6c34d32a218d --json
python3 -S -m rip_queue.client fetch 665c507dcdf643ffa76c25ccf292eb05
python3 -S -m rip_queue.client studies 61a44c7fcad24e80949e13dd9221ca14 --json
python3 -S -m rip_queue.client fetch 1f76d0bb70714a7c910e94af80d4fa2e
python3 -S -m rip_queue.client studies 888d386d409b469bb2cb0376a2d99081 --json
python3 -S -m rip_queue.client fetch 7249ce30c74f43f392b6c00e0bd06e02
~~~

## Pinned reproduction

Check for existing results before launching. The studies already contain their reductions. Each revision reads the archived inputs at that commit.

~~~sh
python3 -S -m rip_queue.client start j0651-debug-regression --revision cdaefb1c5ec68a47767511cb5f7624ef8dd2dcb0
python3 -S -m rip_queue.client start world-trial-order --revision e642578190a75276cfedeaf6482e54700979844e
python3 -S -m rip_queue.client start world-trial-motion --revision 6121dabdd990e2d41017a92f425fd3a8aa974592
python3 -S -m rip_queue.client start world-trial-ports --revision af09874be225a141c03462528d33f60ecb0fa4d2
python3 -S -m rip_queue.client start world-trial-flux --revision 1f246d30eceaafe8a3d70ad7d10cc2db060ac0ad
python3 -S -m rip_queue.client start world-trial-aperture --revision cbe97c2f2c4e2de1a4b8802548464f0ebe40e3a8
~~~
