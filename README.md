# Relative Infinity Project

**Can one model of what happens predict what different instruments record?**

A telescope tracks the star S2 across the sky. A spectrograph records the shifting colours of its light. If we fit the orbit using only early observations, can we predict both sets of later measurements?

[![Schematic of the same S2 orbit predicting five pairs of sky coordinates and nineteen velocities inferred from spectra](repo/publication/figures/orbit.svg)](gravity/orbits/s2_redshift/README.md)

[**Follow the S2 experiment**](gravity/orbits/s2_redshift/README.md) · [The idea in plain language (PDF)](foundations/five_dimensional_model/Hajduch_in_Plain_Words.pdf) · [All 261 comparisons](simulator/measurement-results.md)

## The hypothesis

Hajduch proposes that each region of space has a limited capacity for physical change and exchanges energy with its neighbours. We split each prediction into two parts.

1. **The objective model** describes how matter and light evolve, whether anyone observes them or not. It supplies one physical history.
2. **The observation model** follows the signals to each instrument and predicts its readings. The instrument settings can change. The physical history stays fixed.

We call a limit a **relative infinity** when we can show that adding more detail changes the prediction by less than a specified measurement tolerance. [Explore the five proposed dimensions and the role of precision](repo/publication/basics.md)

Our first milestone is to match the experimental results explained by general and special relativity using one consistent set of physical rules. **That milestone remains open.** Different studies still rely on different assumptions.

## Three tests of the idea

| Experiment | What the comparison tells us |
| --- | --- |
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

We welcome independent fits, especially of the S2 spectra. [Report a discrepancy](https://github.com/s0m3body-github/relative-infinity-project/issues/new) with the revision, input data, command and result. If you changed a calibration, include the original result alongside the new one.

[Research notes and next steps](repo/publication/README.md) · [17 December 2026 release](CHANGELOG.md) · [Citation](CITATION.cff) · [Apache 2.0 for original project material](LICENSE)
