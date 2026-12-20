# Relative Infinity Project · Hajduch’s theory

## Hajduch’s universe — Particle Love

*How much independence can two particles retain and still behave as one?*

[![Two dancers in separate pools of light reach towards each other across a starry space](quantum/particle_love/dancers.png)](quantum/particle_love/README.md)

Two dancers know the same two songs. They leave for separate rooms. If one chooses the music at the last possible moment, how does the other know which song to play?

We replayed over two million simulated particle pairs, switching which detector made the choice. **At least one answer changed in 28.56% of pairs.** The average correlations agreed within simulation uncertainty. A comparison with trapped ions shows how much the model depends on sharing the choice. How the detectors could share it remains open.

[**Read Particle Love**](quantum/particle_love/README.md) · [Illustrated PDF](quantum/particle_love/Hajduch-Particle-Love.pdf) · [Reproduce the results](quantum/particle_love/methods.md#reproduction)

## The hypothesis

Hajduch proposes that each region of space has a limited capacity for physical change and exchanges energy with its neighbours. We split each prediction into two parts.

1. **The objective model** describes how matter and light evolve, whether anyone observes them or not. It supplies one physical history.
2. **The observation model** follows the signals to each instrument and predicts its readings. The instrument settings can change. The physical history stays fixed.

We call a limit a **relative infinity** when we can show that adding more detail changes the prediction by less than a specified measurement tolerance. [Explore the five proposed dimensions and the role of precision](repo/publication/basics.md)

Our first milestone is to match the experimental results explained by general and special relativity using one consistent set of physical rules. **That milestone remains open.** Different studies still rely on different assumptions.

## Can one model of what happens predict what different instruments record?

A telescope tracks the star S2 across the sky. A spectrograph records the shifting colours of its light. If we fit the orbit using only early observations, can we predict both sets of later measurements?

[![Schematic of the same S2 orbit predicting five pairs of sky coordinates and nineteen velocities inferred from spectra](repo/publication/figures/orbit.svg)](gravity/orbits/s2_redshift/README.md)

[**Follow the S2 experiment**](gravity/orbits/s2_redshift/README.md) · [The idea in plain language (PDF)](foundations/five_dimensional_model/Hajduch_in_Plain_Words.pdf) · [All 261 comparisons](simulator/measurement-results.md)

## If a clock counts changes, how can a measurement give a negative time?

[![A pulse of light and a weak probe meet in a cloud of rubidium atoms. Receivers record the light on opposite sides.](quantum/energy_exchange/excitation_time/rubidium.png)](quantum/energy_exchange/excitation_time/README.md)

*The amber pulse enters from the left. The turquoise probe comes from the right. The colours and scale are illustrative.*

In [Angulo and colleagues’ experiment](https://journals.aps.org/prl/abstract/10.1103/gjfq-k9dv), a weak measurement gave a negative excitation time for light transmitted through cold rubidium. In our simulation every local exchange proceeds forward. Interference changes the sign of the reading when we select the transmitted light.

The simulation and published quantum calculation each agree with six of seven measured ratios within two reported statistical errors. Both miss the same 27 ns setting. This illustrates the difference between physical change and a detector reading. The model assumes quantum interference and leaves the proposed limit on local change unproved.

[**Where does the minus sign come from?**](quantum/energy_exchange/excitation_time/README.md) · [Three-page note (PDF)](quantum/energy_exchange/excitation_time/Hajduch-forward-change.pdf) · [Reproduce the comparison](quantum/energy_exchange/excitation_time/methods.md#reproduction)

## What else can we test?

| Experiment | What the comparison tells us |
| --- | --- |
| [A caesium atom on the return journey](quantum/energy_exchange/caesium_return/README.md) | Only two of 2,048 routes can reach site +5 under ideal balanced rotations. Even perfect interference falls below the experimental interval there. Which assumption about the apparatus needs to change? |
| [S2 near the Galactic centre](gravity/orbits/s2_redshift/README.md) | Three versions of the orbit model pass the joint test. Removing clock effects still fits the later positions but misses the spectra. Restoring one flagged position makes all three complete versions miss. |
| [Three clock estimates for PSR J1757−1854](relativity/README.md) | Changing the timing analysis shifts the inferred delay by about 8 microseconds. Both models reproduce the estimates conditionally. Both miss a separate check within observing visits. |
| [Hydrogen at a withheld angle](repo/publication/2026-12-10-hydrogen-at-140.md) | At 140°, the measured excitation ratio was **2.17 ± 0.25**. All 59 candidates that passed training predicted **0.104–0.581**. The published reference gave **2.10**. |

These are retrospective tests on published observations. The [14 December register](simulator/measurement-results.md) includes **33 cases where only the standard reference passes**. Several cases share data, and the candidates include competing rules. [How we score a test](repo/publication/how-we-test.md)

## Try a measurement

Raise an optical clock by 33 centimetres. How much faster does it tick? From the repository root with Python 3.12, run

```sh
python3 -S -m simulator.examples raised-clock
```

The output shows the [measured shift](https://doi.org/10.1126/science.1192720), both predictions and their signed errors. Both pass using the same Earth model. [Run more examples](simulator/core.md#run-the-examples)

## Check our work

We welcome independent fits of the S2 spectra and independent reductions of the [36 ns rubidium trace](quantum/energy_exchange/excitation_time/methods.md#data-audit). [Report a discrepancy](https://github.com/s0m3body-github/relative-infinity-project/issues/new) with the revision, input data, command and result. If you changed a calibration, include the original result alongside the new one.

[Research notes and next steps](repo/publication/README.md) · [20 December 2026 release](CHANGELOG.md) · [Citation](CITATION.cff) · [Apache 2.0 for original project material](LICENSE)
