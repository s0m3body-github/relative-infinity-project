# What escapes from a falling source built from local exchanges?

Released from rest at ten Schwarzschild radii, the clock reaches one Schwarzschild radius after **195,940.51 of its own ticks**. It keeps ticking. For ordinary long-wavelength light, the last scheduled flash to reach a receiver at 100 Schwarzschild radii leaves at tick **195,000**. The exchange law reproduces all 196 arrivals of the independent GR calculation. The same finite contacts also carry a signal whose phase alternates between neighbouring sites. A signal confined initially to a single site just above the surface at tick **196,000** reaches the receiver with **18.84–19.11% probability** by the chosen deadline on the 16-cell-per-radius mesh. The finite network therefore admits communication across its ordinary-light horizon. [Complete pulse train](results/pulses.csv) · [Single-site detection probabilities](results/receiver.csv) · [Independent collapse in GR](../README.md)

## What the two clocks record

The source is an isolated uniform sphere of pressureless matter initially at rest. Its gravitational mass fixes the length unit $R_s=2GM/c^2$. The time unit is $R_s/c$. The surface and the supported receiver both count 4,000 ticks per unit of their own elapsed time. The surface emits every 1,000 ticks through tick 198,000. The distant clock reads zero when the ordinary release flash arrives. Both signal types use that same zero. A faster signal launched at release arrives about 112,471 receiver ticks earlier.

| Surface tick | Surface radius in $R_s$ | Ordinary arrival, receiver ticks | Alternating-phase arrival, same clock |
| ---: | ---: | ---: | ---: |
| 193,000 | 1.601983 | 262,033.77 | 107,522.33 |
| 194,000 | 1.414374 | 267,085.45 | 108,930.95 |
| 195,000 | 1.210963 | 274,642.86 | 110,359.95 |
| 196,000 | 0.985836 | trapped | 111,814.78 |
| 197,000 | 0.727353 | trapped | 113,304.95 |
| 198,000 | 0.403429 | trapped | 114,851.98 |

These are arrival times of wave envelopes in two specified parts of the dispersion relation. The ordinary trapping statement assumes the isolated exterior persists. The finite single-site detector below counts actual deposited excitation and needs no assignment of an arrival time to a wavefront. Tick 198,000 is the end of the emission schedule. [Clock derivation and error bounds](derivation.md#the-emitter-and-the-receiver) · [Refinement of both clocks](results/refinement.csv)

![Ordinary and alternating-phase speeds, and the distant clock for the same late emissions](results/escape.png)

## Why two signals give different answers

The old stationary contacts determine the round-trip light time and the supported clock rate. A moving source requires a rule for direction. Here each newly exposed shell receives a counted deposit from the surface. Its neighbours continue to exchange the same current. A coherent contact to the occupied sites supplies an amplitude proportional to the square root of the local load. We give that current the inward orientation on two signal channels, which propagate in opposite directions in empty space. A local exchange between the channels gives the moving material clock its rest frequency. These are additional microscopic hypotheses. The Newtonian mass calibration, spherical connections and reference sequence of exchanges are inputs. Whitten’s and Sharma’s budget proposals motivate testing a finite capacity. The directed contacts and clock mixing used here are project assumptions. [Comparison of the three proposals](../../../foundations/process_budget/horizons.md#what-the-three-budgets-supply) [Register debit and deliberately empty-shell control](results/deposits.csv) · [Local Hamiltonian and clock](derivation.md#an-occupied-contact-and-a-moving-clock)

At radius $r$ in units of $R_s$, the inward drift is $u=1/\sqrt r$. An ordinary outward pulse moves at $1-u$ in network time. Below $r=1$ even that pulse travels inward. Alternating the sign of the excitation from site to site reverses its group velocity on the *same* links. On the normally inward channel the alternating pulse moves outward at $1+u$. The distinction persists on a finite, nonuniform lattice. Related tilted-lattice models and their additional propagation modes have been studied in condensed matter. The calculation here follows a specified emitter and a finite receiver through this collapse protocol. [Dispersion and reciprocity](derivation.md#an-outgoing-channel-inside-the-ordinary-horizon) · [Könye et al., lattice horizon models](https://arxiv.org/abs/2206.04138)

## Can a local transmitter use it?

* **One launch site and a receiver 100 radii away.** Place one excitation at the first exposed port above each late emission radius. The inner end records returning excitations, and a second register at $100R_s$ records arriving excitations. With 16 cells per $R_s$, the outer register collects 18.84–19.11%, 18.85–19.12% and 18.66–18.93% for the three late emissions respectively. Each observation lasts approximately $140R_s/c$ from emission. At the first emission about 70.5% returns to the inner register. This finite readout detects a message even when the source has access to a single port. The fractions depend on the receiver, bandwidth and time window. [All spacings, bounds and uncollected probability](results/receiver.csv)
* **A prepared pulse.** Launch two compact packets below $r=1$ with identical site populations and opposite phase patterns. On the normally inward channel, after $0.15R_s/c$ the alternating packet has over 99.999998% of its excitation above $r=1$. The smooth packet has about $1.33\times10^{-8}$ there. A separate finite-size bound guarantees over 99.73% delivery of a distributed pulse from below $r=1$ to a small interval just beyond $100R_s$. That bound allows very large registers. [Direct evolution](results/packets.csv) · [End-to-end certificate](results/delivery.csv)
* **A material clock.** An independent massive two-component pulse begins entirely above $r=1$ after the dust has exposed the test region. At the finest spacing and largest rest frequency tested, both clock components move inside with probability exceeding 0.999999998. Their relative phase gives 0.219656 elapsed units against 0.219696 for the falling ray. This tracks the same prepared clock across the boundary. [Finite Ramsey calculation](results/moving_clock.csv)
* **A receiver entirely outside.** Send a pulse inward from $1.60R_s$ to a mirror at $1.50R_s$. Ordinary reflection returns it after 1,383.087515 station ticks. A mirror that converts to the alternating carrier would return it after 271.668554 ticks. This is a conditional, same-clock way to distinguish the channels. Identifying a physical mirror and its coupling is part of the test. [Echo calculation](results/mirror.csv)

## What the astronomical data constrain

Mercury already tests the smooth spherical field. Its gravitoelectric perihelion advance is 42.98 arcseconds per century. On 220 held-out MESSENGER passes, the smooth Hajduch exterior and GR each give 1.99 m RMS using the same perturbing bodies, solar shape and radio propagation. These are JPL ranges reduced to the planet’s centre. [Mercury field derivation and dated test](../../orbits/mercury/README.md)

The same moving-clock rule, with an isotropic extension to oblique motion, predicts the leading gravitational and velocity-dependent redshift of S2 near the Galactic centre. Fitting only observations before 2018, the model and GR both give **96.18 km/s RMS** on 19 reserved velocities in 2018. Removing both redshift terms and refitting the earlier orbit gives **199.15 km/s**. Shared uncertainty in the fitted orbit matters to this comparison. The observations constrain the ordinary stellar clock far outside the putative horizon. The late flashes and alternate carrier above are model predictions. [S2 data, calibration and uncertainties](../../orbits/s2_redshift/README.md) · [Do et al., public measurements](https://authors.library.caltech.edu/records/sgk8r-c8d85)

## What a universal horizon would require

This candidate reproduces the ordinary clock record and fails the requirement that every locally accessible carrier be trapped. Restricting an emitter to a band is consequential. In a uniform overtilted region no nonzero pulse of finite spatial support can exclude every outward momentum. Optimally shaping ten adjacent sites can reduce that fraction below one part per million. Nine cannot. This is a preparation bound. The measured quantity in the distant-register calculation is a delivery probability. [Sharp finite preparation bounds](results/filters.csv)

The [material emission and absorption study](../material_mirror/README.md) now constructs a passive exterior mirror and an infalling emitter on this guide. A resonant one-site mirror and a matched pair produce different clock records. With identical proper carrier frequencies, a one-site emitter below the boundary deposits 4.76% in the distant readout on the 16-cell mesh. The open question is which vacuum operator the conserved current of ordinary matter couples to. The moving surface here is a test tag of the enclosed mass. Deriving its source current and the response of the full dust interior from the same exchanges remains open. Any permanent one-way transfer on a closed finite register must also account for the distinguishable records it stores. [Finite-memory obstruction and test](derivation.md#finite-preparation-and-permanent-capture) · [Earlier budget alternatives and the global horizon criterion](../../../foundations/process_budget/horizons.md)

## Reproduce

Run from the project root. The arrival intervals, deposits, annular packet propagation, far-packet certificate and filter bounds use the standard library.

~~~sh
python3 -S -m unittest simulator.test_falling_exchange
python3 -S -m gravity.spherical_collapse.falling_exchange.records --out build/falling-exchange/clocks
cmp build/falling-exchange/clocks/pulses.csv gravity/spherical_collapse/falling_exchange/results/pulses.csv
~~~

For the massive packet, single-site receiver and figure, use an environment with NumPy, SciPy and Matplotlib. The first command below also checks a finite detector and the massive clock. The S2 fit has its own reproduction instructions.

~~~sh
uv venv --python 3.12 build/falling-exchange/env
uv pip install --python build/falling-exchange/env/bin/python numpy==1.26.4 scipy==1.16.3 matplotlib==3.11.2
build/falling-exchange/env/bin/python -m unittest gravity.spherical_collapse.falling_exchange.test_clock_packet
build/falling-exchange/env/bin/python -m gravity.spherical_collapse.falling_exchange.clock_packet build/falling-exchange/clocks/moving_clock.csv
build/falling-exchange/env/bin/python -m gravity.spherical_collapse.falling_exchange.receiver build/falling-exchange/clocks/receiver.csv
build/falling-exchange/env/bin/python -m gravity.spherical_collapse.falling_exchange.figure build/falling-exchange/clocks build/falling-exchange/clocks/escape.png
~~~
