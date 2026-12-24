# Can the same exchange turn a gyroscope and carry a wave?

22 December 2026 · [Assumptions and equations](derivation.md) · [Study revisions, evidence and collection](runs.md) · [Stationary model](../README.md) · [Moving stars](../dynamics/README.md)

**One conditional rule now connects three calculations.** Suppose observers regroup the same events into different local slices of time. In empty space this should create no new source of gravity. Within the tested family this fixes how changes in neighbouring rulers combine. The same coefficient then sets how much rotating matter drags nearby axes, how fast a wave propagates and how much energy a slow source radiates.

The strongest assumption is the freedom to regroup the events. An unobservable common label for change does not by itself imply that freedom. The successful action recovers familiar GR under a metric description. This is progress toward a common formulation. The finite processing limit still needs a mechanism that produces it.

## What selects the rule?

[Vacuum results](vacuum.json) · [Stellar calculations](axial.json)

A test with offsets along a single direction cannot fix the overall strength. With bends in two or more directions, the largest deviation of either recovered coefficient from unity was 0.000250 or less on the finest grids. The largest normalized constraint residual was 0.000407 or less. Reducing the common coefficient by a quarter left at least 0.1827 normalized energy error in those examples. Keeping only positive independent stores also fails. Changing the sign of the clock displacement reversed the momentum constraint and preserved the energy constraint. These are geometric checks on simulated slices.

In a star, a steady rotation carries angular momentum. A changing pattern with two or more angular lobes can carry a wave. We used the same spherical backgrounds from nine material choices. The first ascending branch supplied 25 stars across three masses. The plain material lacked the two heavier stars. For angular orders 2, 3 and 4 we tested 20 frequencies, two meshes and 512, 2,048 and 8,192 interior cells. The largest fine-grid phase difference between direct transport and the conventional potential was 0.000000912 radians or less. A signed example at 1.3375 solar masses, order two and dimensionless frequency 0.4 gives an early-minus-late return phase of −0.06275 radians. This hypothetical signal separates two materials in the model. The two propagation equations describe the same physics here.

## What do actual instruments allow?

[Earth and three wave receivers](receivers.json) · [Pulsar transfers](binary.json) · [Original timing criteria](../../relativity/double/evidence.md)

Write **s = c / wave speed**. The hypothesis ties the angular response to 1/s² and the leading radiated power at fixed source motion to s. The common value s = 1 was selected by the empty-space condition before the new comparisons. Earlier measurements were already known.

| Reading at s = 1 | Measured | Linked calculation | Conventional reference |
|---|---:|---:|---:|
| [Gravity Probe B west–east drift](https://doi.org/10.1103/PhysRevLett.106.221101), mas/year | −37.2 ± 7.2 | −39.220 | −39.2 |
| [LARES-2 plus LAGEOS](https://www.nature.com/articles/s41586-026-10715-0), mas per 14 days | 2.352 ± 0.0019 formal | 2.352716 | 2.352716 |
| [GW170817](https://gwosc.org/events/GW170817/) three-band squared discrepancy | threshold 14.58 | 1.33 | 1.33 |

The original satellite comparison adds the authors' systematic allowance to 1.96 formal errors. The resulting tolerance is 0.008429 mas. It relies on the authors' fitted orbit and systematic budget. A separate [assessment of oblateness sensitivity](https://arxiv.org/abs/2503.07264) motivates an independent orbit fit. [Measurement protocol and daily laser records](../../../foundations/local_dynamics/contact_clock/recoil/README.md)

The [original wave comparison](../../relativity/transfer/waves.md) admitted three disjoint sampled ranges of s under every sampled calibration and frequency split. They were 0.490–0.535, 0.945–1.075 and 1.320–1.375. Earth rotation alone requires 0.998365–1.001949, rounded, **if the same coefficient applies**. This removes the two distant alternatives. Across 405 closer samples we repeated both arm models, the 3-, 6- and 12-band tests, 68 noise windows and all 1,089 shared detector calibrations. Every Earth-compatible sample passed. The worst squared discrepancy there was 71.7% of its threshold. These linked screens are conditional, with no combined confidence level. They do not measure an exact propagation speed. Data credit goes to the Gravitational Wave Open Science Center, LIGO Laboratory, LIGO Scientific Collaboration, Virgo Collaboration and KAGRA.

### The unresolved eclipse reading

The two previously selected materials are called early and late. We kept both, seven sensitivity alternatives and five orbital prescriptions. We recalculated angular inertia, mass, spin and the received pulse timing together. The original 129 calibration settings remain a separate check at unit response. Once the angular current is fixed by s and geodetic transport by the stationary solution, 32 binary parameter corners and the centre remain. The following are sampled ranges of one million times (s − 1) on the shared 12 ppm grid. They require every binary setting, both loss prescriptions and the earlier Earth and wave screens.

| Orbit assumption | Early material | Late material |
|---|---:|---:|
| Reference advance | −144 to +84 | −132 to +84 |
| Alternating advance | −132 to +84 | −132 to +84 |
| Reference advance with unchanged emission power as a control | −1,632 to +1,944 | −1,632 to +1,944 |

The added sensitivity comes primarily from **orbital decay**. At the reference advance and early material, moving from −120 to +120 ppm shifts the signed decay error from +1.52 to −2.27 quoted errors. The iterative eclipse error barely moves, from −2.44 to −2.46. No shared sample repairs the extra eclipse criterion for either material. Even on the wider grid the nearest passing iterative point for the reference advance is −7,000 ppm. We retain both eclipse analyses, which reuse observations. Away from unity this is a sensitivity test with the other conservative terms held fixed. The quoted ranges cannot serve as new observational speed limits.

## Remaining work

The [joint J0614 contour test](nicer/README.md) found shared examples for both selected materials at 95% and neither at 68%. Preserve the marginal misses and the two flagged controls. The [final comparison](comparison.json) checks all five studies. The [existing parity register](../README.md#how-close-is-grsr-parity) is unchanged. The Sgr A* shadow and the Brown calibration of J0651 remain unresolved. No simulator law was replaced.

The next theoretical question is whether a finite exchange around a closed face can generate the signed area terms in the derivation while preserving the constraints during local motion. The most useful observational follow-up is to isolate the eclipse geometry and spin inference at fixed orbital timing. A global change in shear would spoil the decay measurement first.
