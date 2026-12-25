# Evidence and reproduction

**Relative Infinity™ · 25 December 2026 · [Findings](README.md) · [Mathematics](mechanics.md) · [Measurements](microwave.md)**

The author supplied the initial determinant, directional and proper-delay proposals, with the original histories already inspected. The [first protocol](protocol.md) includes a separate derivation. All simulations and checks ran on Brain, D1 and D2 through the shared scheduler. Separate calculations and replay by one collaboration leave external replication open.

## Public order of decisions

| Protocol | GitHub commit | Push receipt, UTC |
|---|---|---|
| [Storage and field](protocol.md) | [77e97ce](https://github.com/s0m3body-github/relative-infinity-project/commit/77e97ce9d99f87f046a3b3294eb9dfca2cf638a7) | [12:47:34](protocol-push.json) |
| [Microwave supplement](hoi-protocol.md) | [bdce10d](https://github.com/s0m3body-github/relative-infinity-project/commit/bdce10d84a585011902070a0f5e2852c29c28bd2) | [12:54:05](hoi-push.json) |
| [Two-body returns](return-protocol.md) | [f5072aa](https://github.com/s0m3body-github/relative-infinity-project/commit/f5072aac397d4a52880e9cf5b858039956ecb1c3) | [13:03:11](return-push.json) |
| [Flux refinements](flux-protocol.md) | [5edef59](https://github.com/s0m3body-github/relative-infinity-project/commit/5edef596530ae4ea0c6e1589d3fc514a9574ecc1) | [13:10:10](flux-push.json) |
| [Clock without a schedule](counter-protocol.md) | [bacce20](https://github.com/s0m3body-github/relative-infinity-project/commit/bacce20d9e834fba2400b1a56ba588103f622fcc) | [13:13:15](counter-push.json) |
| [Two intermediate couplings](threshold-protocol.md) | [f83c730](https://github.com/s0m3body-github/relative-infinity-project/commit/f83c730e4f4f096dd7d9088fa8babae8d0e7566f) | [13:18:22](threshold-push.json) |

The [noise controls](noise-protocol.md) were registered with the two-body returns after inspecting the primary microwave scores. The Hoi comparisons use already published data. The two intermediate couplings were chosen using the end points. No physical measurement was prospectively predicted here.

## Reproduce from the public tree

Run at repository root with Python 3.12, NumPy, SciPy and preferably Numba. The portable solver can run without Numba but fine meshes take substantially longer. Allow 4 GiB for one high-resolution replay. The checked implementation uses the same units as the protocols. These are instructions for an external reproduction. In the research environment use the corresponding scheduler jobs below.

~~~sh
python3 -m synthesis.consolidation.world.relational.reflector.verify
python3 -m synthesis.consolidation.world.relational.reflector.replay
python3 -m synthesis.consolidation.world.relational.reflector.replay packets_mass1-e2 field_free-16-dark flux_e2-512-g16 counter_L512-g64
python3 -S -m unittest simulator.test_relational simulator.test_reflector simulator.test_hoi
python3 -S -m simulator check --case hoi-coherent-power --json
python3 -S -m simulator check --case hoi-photon-correlations --json
python3 -S -m simulator check --include-supplements --preparation ideal --table
python3 -S -m simulator check --include-supplements --preparation stage-survival --table
~~~

Measurement exit code 1 indicates retained scientific discrepancies. Keep assertions enabled. [Verification](verify.json) checks evidence, dependencies and the energy stored in each body against cumulative measured flux. [Replay](mirror-replay.json) recomputes the original seven study reviews, records the 26 focused tests and repeats 18 selected rows including the large-product failure. The tests overlap with full regression. Numerical row comparisons use relative 10⁻⁸ and absolute 10⁻¹⁰ with matching nonnumeric fields. Compiler and library differences can change the last digits or adaptive step counts. The [later threshold comparison](mirror-threshold.json) has its own check. To regenerate all eight of its rows individually without scheduler metadata, use

~~~sh
python3 - <<'PY'
from synthesis.consolidation.world.relational.reflector import replay, threshold
original = replay.read("threshold")
rows = {key:threshold.evaluate(key) for key in threshold.TRIALS}
replay.compare(rows,original["results"])
replay.compare(threshold.review(rows),original["audit"])
PY
~~~

The source checks use paths relative to this repository. For the original circulating histories [the first portable revision](https://github.com/s0m3body-github/relative-infinity-project/commit/5edef596530ae4ea0c6e1589d3fc514a9574ecc1) preserves the earlier source. The [current audit](verify.json) records two changes. The integrator now also logs lab energy, rapidity and excitation at window boundaries. The test suite explicitly rejects the old coarse balance and checks the finer mesh.

### Recreate the experimental inputs

Save [Hoi et al. 1201.2269](https://arxiv.org/pdf/1201.2269) and [Hoi et al. 1210.4303](https://arxiv.org/pdf/1210.4303) as `build/reflector/hoi.pdf` and `build/reflector/hoi2.pdf`. The PDFs and generated pages are outside this evidence package. Poppler 24.02 produced the SVG paths used for the raw coordinates. The [marker reader](markers.py) compares both transcriptions byte for byte and stops if the expected path layout changes. The [axis calibration](hoi-protocol.md) distinguishes the measurements from smooth fitted curves.

~~~sh
pdftocairo -f 1 -l 1 -svg build/reflector/hoi.pdf build/reflector/hoi.svg
pdftocairo -f 4 -l 4 -svg build/reflector/hoi2.pdf build/reflector/hoi2.svg
python3 -S -m synthesis.consolidation.world.relational.reflector.markers build/reflector/hoi.svg build/reflector/hoi2.svg
~~~

## Study ledger

The pins identify the research repository. The public protocols and source digests make the decisions and inputs inspectable without scheduler access. The earlier packet and single-body runs, the microwave comparison and the control and refinement studies each have separate review packets.

| Evidence and job definition | Pinned revision | Study ID | Final job |
|---|---|---|---|
| [Packet invariant and storage](mirror-packets.json) · [10 jobs](../../../../../rip_queue/studies/mirror-packets.json) | `3c4bf63ae61035e0487f527973dbd113d253adbd` | `bf1157a17f114b94af3a5f9459eed955` | `f3f03090bb954880964dfdf56ebfbb05` |
| [Single oscillator and phase](mirror-field.json) · [74 jobs](../../../../../rip_queue/studies/mirror-field.json) | `a3bce1273d1a9f9c22cd9e5aff0cce96f5afaf34` | `41d7b38528bb4bcdb60fb3ead842633a` | `165931807b034148a72ab285397f0325` |
| [Both preparations and parity](regression.json) · [6 jobs](../../../../../rip_queue/studies/world-relational-register.json) | `9d93e7a218900a12a40ff358ddd83a95880473e2` | `151b54b29bf844a4873153e8a6006a8e` | `2be5f4d08c3145afb85f2e07ba5d7f9f` |
| [Microwave comparisons](mirror-hoi.json) · [13 jobs](../../../../../rip_queue/studies/mirror-hoi.json) | `fe334665a3d72b4d6cc2facdd84bd276c4d7f26d` | `e396dba04f52479e8fcaae96a526b0a5` | `09b0fd90e8214a74b8b68bc73f1b3145` |
| [Correlation and 265 cases](mirror-noise.json) · [13 jobs](../../../../../rip_queue/studies/mirror-noise.json) | `229404c6051e71e8118973c1ee612b4deb754296` | `180fbdfec4734de1abe0a8ea9626b393` | `28af301a5a0e493c918d4b6c92bd2750` |
| [First compiled attempt](initial.json) · [22 jobs](../../../../../rip_queue/studies/mirror-returns.json) | `d6994b68654e790536a1001a6690a46450787800` | `f95709a1b7ea4dae843c2447998218b7` | `4ea1c49dbf57490da42feffe40c12adb` |
| [Circulating field](mirror-returns.json) · [22 jobs](../../../../../rip_queue/studies/mirror-returns.json) | `97ed72fbb26c2795c4b5d720f7710e3afdda2ac6` | `c14de1e53bc8471293cd300a5f8cf06a` | `2c366a575c304506b69c76ede83a5772` |
| [Local balances and finer meshes](mirror-flux.json) · [12 jobs](../../../../../rip_queue/studies/mirror-flux.json) | `994e7736467ef23c1af50d33d9ee7e1b80e54321` | `def99e8d132f4623923c819e33bcb793` | `721cccd7c2394a11a84f1b11fab830c4` |
| [Local counter](mirror-counter.json) · [12 jobs](../../../../../rip_queue/studies/mirror-counter.json) | `8a33bc044e903ce377b2ff105eb4021db561be4d` | `81b7bbd0a4084f4dbf548925000dbdaa` | `2e7454be0a9549cbbad54eccfa4af64b` |
| [Numerical replay](mirror-replay.json) · [21 jobs](../../../../../rip_queue/studies/mirror-replay.json) | `ffcb79e48ad605c2474213abd128b9d0c4127e74` | `ff5de93584b44128b1273d4a834df2b2` | `9c41ff415ef54c1f8a84adc1c550fb63` |
| [Fixed switch](mirror-threshold.json) · [9 jobs](../../../../../rip_queue/studies/mirror-threshold.json) | `64f1cdfd62543cf2ccbaabb3c43f4049b3e0977d` | `5d7dc90d36ae432ab231a16f9331991a` | `a1497ba5535f44c290945351524269bd` |
| [Package and cumulative balance](verify.json) · [single job](../../../../../rip_queue/recipes/mirror-verify.json) | `dca2edce8b6388d411ad7e6606bc394cc67b3675` | Single submission | `ab19b3f8f7d14c578587ac2ad5ac61fa` |

### Failures and changes

* The [initial compiled attempt](initial.json) kept the four histories returned by Brain, including the weak late signal that missed the refinement criterion. D1 and D2 lacked g++. Sixteen trial jobs and the dependent review failed. The test job recorded two compiler errors. The review ID in the table has no results. The archived packet IDs are in the four records. The [C++ source](circulation.cpp) is optional for reproduction.
* The [portable integration](circulation.py) ran the same suite on all three nodes, accumulating incident energy and first moments separately within each window. Cumulative subtraction in the compiled record gave a maximum clock difference of 0.000836 for the very faint g = 0.25 case despite absolute energy differences below 7.34 × 10⁻¹⁵. Preserve both records. The [original coarse balance test](mirror-returns.json) failed for g = 16. The finest original mesh alone cannot establish convergence.
* [Refinement](mirror-flux.json) used both higher resolutions without changing the predictions. It confirmed the g = 16 product and separation failures. In the weak g = 0.25 control two late left windows were below the energy gate. The [counter](mirror-counter.json) has a distinct threshold and observation period. Its failure to register an event does not determine the energy crossing the gap.
* The [full regression](regression.json) passed 997 software tests with no changed verdicts, including 33 reference-only passes and 52 unresolved parity targets per preparation. Both [extended preparations](mirror-noise.json) give 134 joint passes, 34 reference-only passes, 13 candidate-only passes and 84 joint gaps. Different channels and multiple plotted markers are not independent experiments.

### Collection on the research scheduler

All available review packets have been collected. Use the existing studies before commissioning new work. The initial incomplete study is preserved separately.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies f95709a1b7ea4dae843c2447998218b7 --json
python3 -S -m rip_queue.client fetch f3f03090bb954880964dfdf56ebfbb05
python3 -S -m rip_queue.client fetch 165931807b034148a72ab285397f0325
python3 -S -m rip_queue.client fetch 2be5f4d08c3145afb85f2e07ba5d7f9f
python3 -S -m rip_queue.client fetch 09b0fd90e8214a74b8b68bc73f1b3145
python3 -S -m rip_queue.client fetch 28af301a5a0e493c918d4b6c92bd2750
python3 -S -m rip_queue.client fetch 2c366a575c304506b69c76ede83a5772
python3 -S -m rip_queue.client fetch 721cccd7c2394a11a84f1b11fab830c4
python3 -S -m rip_queue.client fetch 2e7454be0a9549cbbad54eccfa4af64b
python3 -S -m rip_queue.client fetch 9c41ff415ef54c1f8a84adc1c550fb63
python3 -S -m rip_queue.client fetch a1497ba5535f44c290945351524269bd
python3 -S -m rip_queue.client fetch ab19b3f8f7d14c578587ac2ad5ac61fa
~~~
