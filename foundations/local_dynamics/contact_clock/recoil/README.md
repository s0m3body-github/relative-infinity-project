# What moves with a clock?

Two bodies coast side by side. Send a flash from the first to the second, reflect it, and count the ticks until it comes home. Then repeat with the bodies free to fall toward each other. The flash comes home earlier. How much earlier depends on what each body does to the other while the flash is travelling.

Hajduch’s stationary clock and light rules already specify how a moving piece of matter responds to a resting source. Suppose the work exchanged by two small pieces of matter depends on their relative motion, and that an exchange travels at the empty light speed. That specifies the work for *any* two coasting pieces at first order in gravitational strength. The same choice fixes the inertia of a weakly bound, closed body with reversible supports and the effect of a rotating mass on a passing instrument. It takes no new fitted coefficient for either effect. A second choice uses a physical external rest frame. Both choices reproduce the calibration with the source at rest in that frame. [Derivation of the two rules](derivation.md#two-moving-ends)

Continuing common-boost invariance through second binding order fixes the inertia of a settled isolated shell to its total rest energy. This rules out the kinetic repair needed by the old pulsar model. A different field work based on the relative clock rates changes the active source while preserving the original local clock. The same material then predicts a different central echo. [Two shell equations, finite clock bound and archive tests](../../../../gravity/compact_binary/strong_fall/moving_shell/README.md)

For a time-dependent, conserved sheet source, the same moving-matter weight supplies the directional part of an optical signal. A specified retarded kernel and a positive-energy return alternative give different phase signs. [Radiating counterstreams and the detector record](../waves/README.md)

The closed-body result now has a measured check on 620 later lunar laser echoes. The explicit translating scalar gives the same first-order failure as the external-rest rule. Carrying the relative exchange to second binding order is necessary to predict the fall of the pulsar in J0337. [Bound on the lunar return and the required stellar inertia](../../../../gravity/compact_binary/strong_fall/derivation.md#later-lunar-echoes-and-the-missing-momentum)

## What the instruments measure

| Measured quantity | Relative motion | External rest rule | Published value | Conventional reference |
| --- | ---: | ---: | ---: | ---: |
| Earth minus Moon, fractional difference in fall toward the Sun, units of $10^{-13}$ | 0 | −35,600 | −0.8 ± 1.3 | 0 |
| Gravity Probe B, west–east spin drift, milliarcseconds per year | −39.21975 | 0 | −37.2 ± 7.2 | −39.2 mission value |
| LARES-2 plus LAGEOS, rotation of the two orbital planes, milliarcseconds per 14 days | 2.352716 | 0 | 2.352 ± 0.0019 formal | 2.352716 on the same mean orbits |

The lunar test uses the published Earth and Moon binding energies, a common response of bare matter and an equilibrium size set by an internal echo. The two Earth-spin tests hold the ancillary orbital models fixed and place the Earth’s centre at rest in the external-frame alternative. The LARES team reports a separate systematic budget of 0.2%, about 0.0047 milliarcseconds on the combined arc. Its fitted scale relative to the reference effect is 1.001, with 0.001 statistical error and 0.002 systematic uncertainty. The scale and the angle come from the same laser ranges. The weak moving-source kernel also follows from linearized GR. Both stationary clock proposals have the same term linear in load, so the spin observations test how motion enters the exchange. These are retrospective comparisons using the published reductions. [Lunar laser ranging](https://arxiv.org/abs/1203.2150) · [Gravity Probe B, Table II](https://arxiv.org/abs/1105.3456) · [LARES-2 fitted angle and uncertainty budget](https://www.nature.com/articles/s41586-026-10715-0/tables/2)

The two new simulator cases score the corrected gyroscope drift and the combined satellite angle. The earlier geodetic case uses another component of the same four gyroscopes. The primary laser normal points are publicly archived by satellite and date. The new satellite case uses the paper’s two published mean orbits and fitted spin angle. A fresh orbit determination would also require the gravity field, tides, force models, tracking corrections and their uncertainties. [Orbital inputs](data/satellite_orbits.csv) · [Angle and error transcription](data/combined_nodes.csv) · [Laser ranging archive](https://edc.dgfi.tum.de/en/satellites/) · [Earth gravity models](https://icgem.gfz.de/tom)

We retrieved both primary ranging files for **1 July 2024**. They contain 116 two-way normal points from 15 LARES-2 station sessions and 145 from 24 LAGEOS sessions. A normal point combines accepted laser returns in a time window. The files retain the epochs, flight times, station and system identifiers and calibration records. They provide a reproducible starting point for the orbit fit. One day of ranges cannot isolate a multi-year orbital-plane trend. File hashes and time ranges are in the saved report. [LARES-2 daily data](https://edc.dgfi.tum.de/pub/slr/data/npt_crd_v2/lares2/2024/lares2_20240701.np2) · [LAGEOS daily data](https://edc.dgfi.tum.de/pub/slr/data/npt_crd_v2/lageos1/2024/lageos1_20240701.np2) · [ILRS record specification](https://ilrs.gsfc.nasa.gov/docs/2021/crd_v2.01c.pdf#page=17) · [Local copies](data/)

## How much source detail earns its place?

At a single event, give the calculation the total incoming weak source strength. For source speeds up to one tenth of the empty light speed and probe speeds up to one fifth, **four more bytes suffice** to predict the work response for every allowed probe direction. The worst absolute error is 0.000998 in units of that total strength. Two clouds moving in opposite directions can have exactly the same total strength and different effects on the same passing body. Part of the four bytes records which way matter moves. [Exact bound, example and counterexample](finite-work.md#four-bytes-at-one-event)

For the final mean work along a prescribed straight flight through freely coasting matter, **seven bits suffice and six can fail**. Fix the total mass, the path and its minimum allowed clearance from a source. Give the flight one clearance light travel time. The seven-bit value predicts the normalized mean to within 0.005. There are 65 admissible preparations, all within a finite region, whose readings are far enough apart to require different answers. Six bits can distinguish only 64. If a reader also wants the work over different parts of the trip, a 320-byte trace provides 64 time bins with a uniform error bound of 0.004732. Both statements concern the record supplied to the reader. Producing it takes the source trajectories and a calculation. [Flight assumptions and proof](finite-work.md#seven-bits-for-one-final-reading)

In the released two-body example the same exchange predicts both impulses and one clock’s return time. The first-order clock change is independent of every subdivision along the light path. Integrating the force across an enclosing sphere also gives the same impulse for every allowed radius and every division into angular bands. The calculation uses initially quiet fields. A general accelerating body changes the source seen by its neighbour and can send energy across the region’s boundary. A controlled balanced kick now gives the transit momentum, a gravitational flux through an internal cut and one returning clock reading. A second local response matches the coasting controls and changes that reading. [Driven flash and finite bound](driven/README.md) [Prepared release and competing predictions](derivation.md#one-clock-two-bodies) · [Earlier wave solver and its separate assumptions](../../../../gravity/spatial_cell_test/refinement/README.md)

~~~sh
python3 -S -m unittest simulator.test_contact_recoil
python3 -S -m foundations.local_dynamics.contact_clock.recoil.study
python3 -S -m simulator check --case earth-moon-differential-fall --json
python3 -S -m simulator check --case gpb-frame-dragging --json
python3 -S -m simulator check --case lares-combined-nodes --json
~~~

The saved report contains signed residuals, numerical enclosures and the complete four-byte example. [Reproduced calculations](results/work.json)
