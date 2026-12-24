# Can the same illumination preserve all eleven readings?

[Follow-up on intensity order](../order/README.md) · The three early readings improved in both calculations when a wider fixed intensity distribution was assumed. The follow-up tests whether identical distributions in each half can yield different camera readings if their order changes. Keep this fixed-intensity series as its control.

20 December 2026 · [Grid](jobs.json) · [Checks and pilots](pilots.json) · [Reused exposures](interim.json) · [Reports](joins.json) · [Worker snapshot](node-status.csv)

The [first two-speed reconstruction](../README.md#first-reconstruction-from-stored-frames) motivates this transfer. Preserve [nine two-cycle displacements](https://arxiv.org/pdf/1507.02223#page=4) and [both six-cycle slopes](https://arxiv.org/pdf/1507.02223#page=3). These outcomes are already known. The work tests consistency across preparations. No blind experimental validation is claimed.

Use the 16 × 10 grid, eighth-order stencil and half-step settings of the [successful eleven-reading comparison](../../README.md#full-speed-series-with-half-steps). Reconstruct each nominal exposure from its archived sector records. Verify the raw and fitted readings on both dynamics before crediting a successor. New runs change only the long depth by ±3% of its own value. Forward keeps 20/30 and sliding keeps 0/40 as the nominal short/long settings. The relative offsets and weights remain the same for every speed and both laws.

[Compare](review.py) nominal illumination with two symmetric profiles, each using offsets −3%, 0, +3%. The weights are (1/18, 8/9, 1/18) and (1/4, 1/2, 1/4). Mix pixel counts before the fit. Preserve every signed error, both transfer signs, and the five preparation choices including the ten-atom initial-width miss. Report the other nine readings separately from 5 and 15 ms. A profile that improves those two readings at the expense of the other nine fails the intended transfer test. Keep that outcome in the record. A shared improvement would warrant independent beam calibration.

The [nominal reconstruction](measurement.py) and three new studies use `129a116`, the early, curve and transfer comparisons use `dd8f976`, and the final comparison uses `3f17a3b`. Fetch the final packet once complete.

```sh
python3 -S -m foundations.local_dynamics.motion_phase.connected_pump.links.circulation.probes.transverse.cloud.resolve.beam.series.workers
python3 -S -m rip_queue.client status 7d6762078c0a485382cc81e867c3a214
python3 -S -m rip_queue.client fetch 7d6762078c0a485382cc81e867c3a214
```
