# Can the earlier orbit predict the later clocks?

**17 December 2026 · PSR J1757−1854.** For the retained calibration and polarization solution 4, Hajduch’s alternating advance and the GR advance pass the same seven drift tests in the same two sampled distance ranges. The apparent success depends on choosing the distance with timing data. An independently calibrated distance is still missing. The two calculations share the rest of the [orbital and pulse model](j1757.md).

## What the 433 completed jobs establish

[Distance and drift](distance_drift.py) used 108 stellar structures, four polarization solutions, five advance laws, two timing calibrations, nine spin settings and 513 shape values. The [first checks](composite.py) retain earlier timing constraints and seven reductions of later clock and orbital estimates. A single physical state must also pass the original screen and predict omitted visits, bands and years against the eleven-coefficient refit. [Drift stability](drift.py) requires this at **all** of 0.90, 0.97, 0.99, 1, 1.01, 1.03 and 1.10. Values through unity remove the indicated fraction of the slope projection. Above unity the slope is fully removed and the excess removes part of the orthogonal curvature projection.

| Galactic correction | Near stable points (kpc), both advances | Far stable points (kpc), both advances |
| --- | ---: | ---: |
| McMillan | 8.25–8.45 | 13.95–16.10 |
| Solar height variant | 8.25–8.45 | 13.90–16.10 |
| Piffl | 8.25–8.40 | 14.40–16.20 |

Each point has at least one survivor. Parameters may differ between distances or between advances. The 0.05 kpc grid covered 8.25–8.75 and 12.10–16.20. The near range reaches the lower search boundary and the Piffl range reaches the upper one. The Galactic correction close to the Galactic centre has additional model uncertainty.

* At 13.85 kpc with McMillan, linear removal leaves **90 of 129,067** eligible alternating settings and **53 of 129,047** GR settings. Neither has a stable survivor. At 8.50 kpc neither passes even the linear comparison.
* At 8.30 kpc, **56,162** alternating and **55,945** GR settings survive all seven levels. Grid counts depend on sampling and do not estimate probabilities.
* Across the entire study no setting passed even the first checks at the NE2001, NE2025 or YMW16 markers. [Singha et al., Figure 8](https://arxiv.org/pdf/2606.23926#page=10) gives approximately 7.38, 10.93 and 19.56 kpc from alternative electron distributions applied to the same dispersion data. There is no basis here for rejecting one of them. Preserve each and allow the inclusive 7.38–19.56 kpc envelope for systematic uncertainty. Its interior has no assigned likelihood. Choosing a distance from the pulsar's decay cannot then validate that decay independently.

The [audit](window_audit.py) reproduced all ten archived counts in each of 80 checks at 8.50 and 13.85 kpc. The original evaluation file has SHA-256 `b37ca01bf80df979dd3600a4b0a17ae6116a1717c3d5db3f07641548c7c35a0c`. Keep both calibrations and all adverse controls.

## Predicting the omitted observations

For the pre-existing 12 km smooth supported example, solution 4, alternating advance at 13.85 kpc, the original screen misses by +0.092. Packet `63d55cb3de7d40c293c90f5dc87a2c40` gives these signed loss differences against a free orbit trained on the remaining groups. Lower is better. A positive value misses the comparator.

| Orbit and receiver treatment | Visits | Bands | Years |
| --- | ---: | ---: | ---: |
| Moving, linear removal | +3.631 | −15.266 | −1.488 |
| Moving, slope and curvature learned on training groups | +6.923 | −11.020 | +2.246 |
| Same coefficients with four varying terms frozen, learned drift | +7.575 | −10.352 | +2.903 |
| Moving, learned drift and error scale | +25.040 | +25.751 | +25.674 |

Motion helps relative to freezing under the joint drift fit. This example still loses to the free prediction on visits and years. Compare scores within each treatment. The [full transfer study](phase-transfer.md) must finish before assessing how often this happens.

## Tests fixed before the new reductions

1. **Check coverage.** [Extend](distance_extension.py) through the missing grid points from 7.40 to 19.55 kpc with the same three Galactic corrections. Repeat the four old edges. Require exact agreement on 48 boundary arrays across both timing calibrations and five advances. The combined original ranges include prior data. Only the extension and its four repeated boundaries have the same-state intersection `extension_stable_and_gain` of stability, learned forecasts and improvement over freezing. Separate marginal counts cannot establish this intersection.
2. **Select by the earlier arrivals.** Use the [Cameron release](https://doi.org/10.26185/647e84c9b6a9b) and [earlier polarization inputs](https://arxiv.org/pdf/2305.14733#page=13). [Rank](early_selection.py) with the six-year timing residual score relative to a free constant orbit on 23,627 arrivals. Start from the archived TCB ephemeris and 129 values of the shape parameter from 0.887 to 0.923. Retain the archived orbit, one bounded linear update of eight controls (twice the earlier quoted errors), and the same update on the nested 65-point grid. Recompute the physical history and the transverse-motion correction after the update.
3. **Keep the comparisons separate.** Freeze 270 choices across five advances, three Galactic corrections, three fitting procedures and six distance choices. These comprise a search over the envelope, both old timing-selected distances and the three dispersion markers. Rebuild each state and check its training score. Report the twelve earlier components and shared F1 score, later orbit constraints, seven later estimators including the conservative 98% joint contour, and the original visit screen with all four forecast treatments. Preserve the signed residuals, the calculated masses and every failure. No winner may be replaced after looking at these outcomes.
4. **Control the spin calibration.** The first ranking carries the later spin frequency and derivative used by the shared solver. The paired ranking uses the original ephemeris at MJD 58499, 46.517616625667094 Hz and −5.685247157386666 × 10⁻¹⁵ Hz/s. Use that pair for aberration, angular momentum and spin energy loss throughout both time spans. Compare the selected history and all four outcomes within each identical search. Give priority to the archived-spin result when assessing transfer.

These are retrospective tests. The nine-year measurement includes the earlier observations. Some of its inputs come from a reconstructed plot. The model family, clock response, spin precession, propagation assumptions and distance scenarios were already informed by prior work. Agreement would show conditional consistency for this source. GR/SR experimental parity remains open.

## Node handoff

The owner prefers short turns, parallel batches through the [shared scheduler](../../../ansible/README.md#queue-a-whole-study), and analysis on the nodes. Each full study includes 432 physical cells and its own evaluation. Collect the completed evaluations first. Launch further calculations through the API. Leave local work to source preparation and inspection.

| Study or audit | Pinned private revision | Evaluation or run |
| --- | --- | --- |
| [Original distance grid](https://scheduler.invalid/?study=7d94b47c11614340bfa878882a3e3400#studies) | `4d9ddc010d7060c712b63adc74bf90edb75c2467` | `3b86dfd326ce4aaaad102badc7fe3298` |
| Verified original controls | `4485ea4bf74b65ae5ba0a49ed82128f712d5e11b` | `392cd6b2814845389ade806d09a1ca04` |
| [Learn drift outside each group](https://scheduler.invalid/?study=c73478b42c4f4919939bc7a6212d7d62#studies) | `ea5a1713cc7f4035ae43a81b43909ffb4c1c4b1a` | `7a824b8230ba4aa3a53dc581dbcaf1eb` |
| Six shared counts in 11,640 cells | `4485ea4bf74b65ae5ba0a49ed82128f712d5e11b` | `163426dcf5394c6097220a22950d9a53` |
| [Distance gaps and edges](https://scheduler.invalid/?study=18b64d8b2d8349e78e5efc157540cf05#studies) | `543f87c30a5d9b601348c58091511932fe0f1d3c` | `e6874b3aa14041639a6c0382603b9bbd` |
| [Earlier residuals, later spin](https://scheduler.invalid/?study=55aa35e4e5aa4bafade8a86ed8f4c9a3#studies) | `aa0936be06fec24ca9801bfc53849168c1c30760` | `410256762bfa4d48a223a95d60afbbfc` |
| [Earlier residuals and spin](https://scheduler.invalid/?study=88a654ef4c8741a99701c0424406d41b#studies) | `62abe2df5f4fc9d88c776bd3d2828e879a23965d` | `050fe775965045e997da77b01b7f7869` |
| [Paired histories, outcomes and nested grids](spin_audit.py) | `d4f080366e3eb2492a0f4e44c01fbde9dc0ba2e7` | `ae90b06a4bee41f29e987f18a25bd7e9` |

Node pilots `e698cae6b8d54addb11f2f7d354a652f`, `38ebcbee581146759ab3888e35ac359f` and `a0ea40745f614564bb0ef5896f7b702f` passed on the three respective study revisions. The initial selection test `8f2295aee990426398b7eecd03e33df5` on `4d2c59e6f7758b6ebdc1d70277d05ff331b718b9` looked up the outer phase instead of the centre. The corrected test checks 168° and 172° separately. The selection grid was unchanged.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client fetch 7a824b8230ba4aa3a53dc581dbcaf1eb
python3 -S -m rip_queue.client fetch 163426dcf5394c6097220a22950d9a53
python3 -S -m rip_queue.client fetch e6874b3aa14041639a6c0382603b9bbd
python3 -S -m rip_queue.client fetch 410256762bfa4d48a223a95d60afbbfc
python3 -S -m rip_queue.client fetch 050fe775965045e997da77b01b7f7869
python3 -S -m rip_queue.client fetch ae90b06a4bee41f29e987f18a25bd7e9
~~~

First check each audit and the extension's 48 exact matches. Then read `earlier_all` and `later_all` as lists of searches passing every criterion with earlier and later **spin**, respectively. Inspect `outcomes`, the signed `winners` records and `refinement` before using any agreement. Keep disagreements between the two grid resolutions visible. The same observations enter multiple searches.
