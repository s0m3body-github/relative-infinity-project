# A clock made from a finite transfer of work

The same reciprocal material clock can live in two different fields. The original absolute-load work and a common-boost-invariant completion miss the pulsar fall bounds. A work based on neighbouring rate ratios changes the active gravitational charge and gives a different return time for the identical shell. [Closed moving material and a certified clock reading](../../../gravity/compact_binary/strong_fall/moving_shell/README.md)

Suppose a place has as many opportunities to supply a clock as the clock needs to complete its cycles. A load takes one opportunity away from the supply and adds one to the work required. If each side started with 100 and five are transferred, the clock can complete **95 cycles for every 105 it completed before**. Reversing the transfer reverses the ratio. This is a proposed physical mechanism for Hajduch’s computational dimension. A “contact” is one opportunity for a local exchange. Its microscopic carrier is open.

In a stationary region, neighbours exchange this load. The same rule says how strongly a body draws on its neighbours and how fast a clock beside it runs. The input for one clock is the added mass and one property of the empty surroundings, their response to a unit draw. The boundary supplies the start and stop signals. Each clock carries its own count. [Local work, two variations and finite proof](derivation.md)

| Stationary four-port preparation | Empty count | Count after adding mass length 0.04 |
| --- | ---: | ---: |
| Six equal outer rods with squared length 8 | 2.8722813233 | **2.8139387382** |
| Opposite rod pairs with squared lengths 6, 8 and 10 | 2.8722813233 | **2.8170707446** |

We specified the port areas and lengths from the empty apparatus. Splitting any source-free tube into shorter tubes preserves the predicted clock count exactly. One can change the shape while keeping the same total empty supply response and obtain exactly the same count for every admissible load. Knowing only the mean squared rod length misses the difference in the table. These are predictions for supported, stationary clocks. The earlier freely solved signed-angle region has different dynamics and boundary events. [Rational enclosures](results/clock.json) · [Earlier clock protocol](../free_clock/blocking/README.md)

We can also let the material find its own size. In a spherical example, a wave confined to the surface pushes against a constant tension. Varying the radius and the load in the same work gives two independent equations. With the unloaded size set to 1, outer radius 100 and mass length 0.04, the clock runs at **0.9594686899** of its empty rate and the count during an internal echo is **0.9788872239** of its empty count. Every finer source-free radial split preserves both predictions. A finite bound selects the stable weak branch. [Both equations and the finite certificate](derivation.md#let-the-support-find-its-own-size)

During a controlled change of motion a light drive carries the impulse to each body. The same weak field predicts a nearby clock’s returning flash and the outgoing directional wave. A local redistribution of energy in the drive has a measurable-in-principle effect on the echo. [Clock during acceleration](recoil/driven/README.md)

A spring-driven pair gives an autonomous example. The signed difference between the two light paths can be read from how far the source turned. Two successive receptions distinguish direct propagation from a passive stored return. [Source motion, recoil and both clock readings](waves/redirector/README.md)

A sheet of the same moving material can send a weak disturbance to two calibrated arms. The timelike exchange fixes its directional stress. Choosing how it propagates determines the returning phase. [Source, alternatives and finite phase record](waves/README.md)

## Which observations distinguish the rules?

A signal that uses contacts at both ends of a link gives a solar limb deflection of **1.75119 arcseconds** in the weak spherical field. Requiring service only at departure gives **0.87560 arcseconds**. The Wyoming eclipse gave **1.752 arcseconds** with 3.4% uncertainty. This tests where the signal draws service. Both choices of internal clock considered here give the same leading bend. [Five eclipse reductions and uncertainties](results/measurements.json) · [Wyoming photographs and astrometry](https://arxiv.org/abs/1802.00343)

The same reciprocal material rate now has a strong-field test. With settled positive matter and whole-energy inertia it predicts at least +24.85 ppm in the J0337 triple. The two telescope campaigns allow 2.60 ppm or less. A different local inertia obtained by translating the scalar field is already contradicted by later lunar echoes. [Derivations and observation-level checks](../../../gravity/compact_binary/strong_fall/README.md)

Mercury separates the two clocks under an additional motion assumption. A reversible exchange between oppositely travelling signals gives **42.9806 arcseconds per century** for the Sun’s spherical contribution with the transfer rule. Requiring two independent successful checks for each tick gives **46.5623**. The published tracking analysis attributes **42.9799 ± 0.0009** to that contribution after modelling the planets, the Sun’s shape and other effects. This comparison uses the published orbital reduction. The mechanisms were proposed with these historical results already known. [Orbit derivation](derivation.md#what-a-moving-clock-predicts) · [MESSENGER analysis](https://dspace.mit.edu/entities/publication/376acd74-0228-439d-ba96-2fef07d91acf)

The iron tower experiment agrees with the weak rate gradient. The moved tungsten and falling atoms still expose a miss. With the independently calibrated mass scale and approximate selected-cloud distribution the prediction is **0.546938 rad**, against **0.547870 ± 0.000063 rad**. Finite source loading in the stated nominal apparatus is far too small to account for the difference. [Tungsten assumptions and errors](../../../gravity/tungsten_phase/clouds.md) · [Observed phase, p. 5](https://arxiv.org/pdf/1412.7954#page=5)

## What would decide more?

The Earth and Moon fall toward the Sun. The transfer law gives two answers depending on how a body keeps its size. For an interior with uniform load, a round trip gives a clock count proportional to the radius in boundary units divided by the clock-rate factor. Keeping that count fixed is a specific law for the material support. Hold its radius fixed in the calculation and it predicts roughly **13 metres** of monthly lunar range variation from gravitational binding. Hold the number of internal clock ticks during an echo across the body fixed and the work of the support cancels that signal to first order. In units of $10^{-13}$ the two predicted Earth-minus-Moon mass ratios differ from the measured **−0.8 ± 1.3** by **−4449.2** and **+0.8** respectively. This uses the published binding energies, universal bare composition, and the assumption that the moving body carries its stationary energy as inertia. [Two variations and four predictions](derivation.md#a-material-length-and-the-fall-of-the-moon) · [Measurements and orbit fit](https://arxiv.org/pdf/1203.2150)

One material example reaches the echo length by itself. A trapped standing signal pushes two ends apart against constant tension. Balancing the two energies sets both the length and the total resting energy proportional to the local clock rate. A moving extension now derives the momentum of a closed wave-and-tension support through first binding order. Its microscopic tension and causal transport during acceleration remain open. [Moving contacts, recoil and a returned flash](recoil/README.md) For fixed rods even a single supported body has a mismatch between exterior draw and stored work, exactly 16/19 at load ½. During recoil the momentum in its links must be accounted for. [Source work](derivation.md#what-moves-with-a-bound-source)

~~~sh
python3 -S -m unittest simulator.test_contact_clock
python3 -S -m simulator check --case earth-moon-differential-fall --json
python3 -S -m foundations.local_dynamics.contact_clock.study
python3 -S -m foundations.local_dynamics.contact_clock.check_equilibrium
python3 -S -m foundations.local_dynamics.contact_clock.measurements
~~~
