# Can one distribution of optical depths explain both speeds?

20 December 2026 · [Studies](jobs.json) · [Pilots](pilots.json) · [Archived controls](interim.json) · [Comparisons](joins.json) · [Worker snapshot](node-status.csv) · [Transfer to all eleven readings](series/README.md)

The [earlier depth test](../README.md#depth-sensitivity-at-fixed-spatial-resolution) moved the 15 ms verdict in both dynamics. At 5 ms, either signed depth offset raised the predicted displacement. This motivates testing a spread of intensities at a fixed mean. The [apparatus drawing](https://arxiv.org/pdf/1507.02223#page=12) constrains our interpretation of the potential. It does not measure a spatial distribution of laser intensities.

## Optical model

The physical preparation is an incoherent mixture of independently evolving clouds. A subcloud sees the same relative depth offset throughout its preparation and motion. The initial weights come from its own trapped spectrum. We assume fixed fractions of subclouds, the same atom preparations at every offset, and a linear camera response before fitting. This approximation omits exchange between regions and correlations of initial position with intensity. All spread widths below are exploratory.

The [reduction](analysis.py) adds the expected pixel counts at each exposure and fits a single Gaussian with the original background. It also retains the density moment, widths, missed tails, edge occupations, separate fits and alternate camera reductions. Averaging the fitted centres would describe a different protocol. Both dynamics keep the same distributions, initial controls and two-error criteria. The initial width is a shared control.

| Study | Grid | New depth offsets from 30 | Existing controls |
|---|---|---|---|
| beam-depth | 20 × 14, half steps | ±1%, ±2% | 0 and ±3% |
| beam-clock | 20 × 14, quarter steps | ±1%, ±3% | 0 |
| beam-space | 24 × 18, half-step setting | ±1%, ±3% | 0 |

All use the same twelfth-order stencil. The actual local step follows the grid stability limit. Each calculation matches the two initial states, records the quarter-cycle state diagnostics and repeats the ±1% runs with a uniform energy shift at the same local update count. Each of the 24 sectors per setting retains its occupations until the reduction. Use the same five preparations. The camera fit with nominal depth must recover the previous reading.

[Direct comparisons](compare.py) include a symmetric ±1% pair, a distribution with 1/18 at each ±3% endpoint and 8/9 in the centre, and, on the dense depth grid, 1/8 at each ±2% endpoint and 3/4 in the centre. All three have 1% rms relative spread. A difference among them tests sensitivity to shape. Keep separate the wider profile with 1/4 at each ±3% endpoint and 1/2 in the centre. Check changes of sign, the energy shift, and both resolutions before treating a local-minus-wave gap as physical.

## First reconstruction from stored frames

The [archived exposure comparison](prior-evidence.json) combines the original 20 × 14 half-step pixels for the equal mixture. Entries are fitted displacements in cells per cycle. The two signed errors use the original reported uncertainty.

| Exposure | Nominal local / wave | Wider profile local / wave | Wider signed errors local / wave |
|---|---:|---:|---:|
| 5 ms | 0.4513 / 0.4503 | 0.5262 / 0.5246 | −0.306 / −0.321 |
| 15 ms | 0.9404 / 0.9398 | 0.8582 / 0.8569 | +0.890 / +0.877 |

Both move towards the measured centres. For the local calculation, fitting after mixing instead of averaging the individual fits changes the result by +0.00018 and −0.00112. The larger effect is from sampling the nonlinear depth response. This is a retrospective sensitivity check. The independent [full-series transfer](series/README.md) keeps both tested profiles fixed.

## Collection

The three studies, three pilots, ten replays and regression suite use `acc91ac`. The three separate comparisons and original-frame reconstruction use `f67f8a5`. The combined comparison uses `ec65b28`. The original finest 15 ms control waits for the remaining `tube3-axes` blocks. Each other comparison can finish independently.

```sh
python3 -S -m foundations.local_dynamics.motion_phase.connected_pump.links.circulation.probes.transverse.cloud.resolve.beam.workers
python3 -S -m rip_queue.client status 0bcd912ea0aa4f00ada69bc9fea3c023
python3 -S -m rip_queue.client fetch 0bcd912ea0aa4f00ada69bc9fea3c023
```
