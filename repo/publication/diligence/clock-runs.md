# Clock and shadow evidence · 20 December 2026

[Scientific review](README.md) · [Study](../clock_case/README.md) · [Equations](../clock_case/math.md) · [Previous checks](evidence.md)

The [15-job study](https://scheduler.invalid/?study=ede12d3c8e344539a01e75c46dd9db8d#studies) completed using revision `f4f17c8e1ae6189aadc49252bb799d642621760c`. [The protocol](../clock_case/protocol.md), test conditions, inputs and model grid predate these fits. The observations and prior studies were known. The [runner](../run_clock.py) took the S2 solver and data from [the earlier edition](../editions/2026-12-20.tar.gz), checked its SHA-256 and added the callable law interface. The public package is assembled at `gravity/orbits/clock_case`. Its sibling is the frozen S2 package. Commands refer to that public layout. Private Markdown links point to the working copies or the fixed public edition. Do not execute the private source folder as a standalone package.

| Job | Node | Verdict | ID |
| --- | --- | --- | --- |
| one / inverse | brain | diagnostic | `c2b7fcb7e09941da9115171adebec453` |
| one / harmonic | brain | diagnostic | `d02b277428124d718a3c3ff7d60f159d` |
| limit / inverse | brain-d2 | diagnostic | `e2797a3cace04d30a796ae1ea020e346` |
| limit / harmonic | brain-d2 | diagnostic | `568ba7c7ff014c37af32a475950f90b8` |
| checks / inverse | brain | diagnostic | `b8ae2d1d331b46979311d2376c3d8de9` |
| checks / harmonic | brain-d2 | diagnostic | `974c7f388332474cbb9b9a1831dfccbc` |
| two / inverse | brain | diagnostic | `3de23a2fc3d14d6aaba9e0e448584a8c` |
| two / harmonic | brain | diagnostic | `b5e1295ca12149d1973fbf200458ce16` |
| unequal / inverse | brain | diagnostic | `e7d77aaa32764fc99f638bcd6dd8d6bb` |
| unequal / harmonic | brain-d2 | diagnostic | `4b470c6fe73d406db9338e8f9b9d4642` |
| four / inverse | brain-d2 | diagnostic | `43538563730a4feab1ab51032b616634` |
| four / harmonic | brain | diagnostic | `f94315718b284a7c9fed498bc618352f` |
| new | brain | pass | `c2930c9b4b104cd1ac1ed809007fa6a1` |
| benchmark | brain | pass | `c26a49d546c24928a816b665054a723a` |
| combined grid | brain | diagnostic | `007da6d4e2f64ddba93a1c858031f969` |
| Direct extrema and rounding | brain-d1 | pass | `e41d475d37db44a6b0a919a74282635c` |

The last row was added after examining the grid. It uses revision `bc3084cb14d4adc6d9a65ba7ea97de702fb3b124`, without the first solver's implementation or derivatives. It compares with the already recorded floating-point answers and analytic special cases. Keep this distinction from the prespecified checks. [Decimal output](../clock_case/results/direct.json) · [Complete numerical grid](../clock_case/results/grid.json) · [Tracking](../clock_case/results/tracking.json)

The new tests included all six contact, drift, derivative, tracking and critical-ray regressions. The benchmark ran 33 tests of Mercury, station calibration, the beam, clock intervals, contact clocks and strong fall. Both smooth Mercury comparisons passed for the candidate and the reference. The old linear clock and the reciprocal shadow retained the original candidate miss and reference pass. Diagnostic jobs report results for analysis even when the science fails a criterion. The scheduler fetch verified each receipt. Retrieve with

~~~sh
python3 -S -m rip_queue.client studies ede12d3c8e344539a01e75c46dd9db8d --fetch --json
python3 -S -m rip_queue.client fetch e41d475d37db44a6b0a919a74282635c
~~~

For a changed law, preserve the old fixtures. Run fresh checks via the shared scheduler using `clock-ruler`, then pin the new complete grid before submitting `clock-ruler-checks --param mode=direct`. Keep controls for the same spatial optical index in two cases, primary and correlated stellar predictions, flagged position, the 13 affine and 12 quadratic floors, the original 220 later ranges, the strong sensitivity to rounding at Keck and the stationary exterior assumptions. Never count the 24 shadow reductions as independent telescopes. Treat the direct prior test and the S2 angular scales as separate conditional reductions. The same stellar work contributes to both.

## Interpretation for the next researcher

The harmonic clock-and-ruler variant with a single transfer imports the full static Schwarzschild point-particle and ray laws. It is an essential control. No multiplicity of successes using that identity can explain why a local mechanism would require that ruler. Next derive the spatial response from a specified energy and momentum exchange. Hold the ruler fixed before returning to the orbit, interferometric or imaging data. No change to a registered physical law was made in this edition.
