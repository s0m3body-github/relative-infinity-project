# Simulator core

## Which changes require a shared present?

The [current thesis](../research.md) starts with objective physical state. A simulator can inspect that whole state on a nominated slice. An observer can read only what interactions have brought to its instruments. Compare the two views with `python3 -S -m simulator.present train --now 0.25`. Choose a different chart with `python3 -S -m simulator.present train --frame -0.6`.

The [local circuit](causal.py) checks when a global execution order can be removed while all physical inputs, outgoing values and observations are preserved. [Experiments and reproduction](../foundations/present/runs.md) cover the opposite-clock challenge, the propagation cost of shared capacity and the travelling field. These tests run alongside the calibrated measurement register.

The core advances a finite state from given conditions. An experiment adds a preparation, physical controls, a detector reading and a criterion for comparison. The same scoring code compares Hajduch and the standard reference with the measurement. [Live example code](examples.py) · [Shared comparison code](comparison.py)

## Replay a clock, a light ray and binary orbits

The [One energy account preview](../synthesis/consolidation/world/README.md) separates the [physical equations](world.py) from the [supplied inputs](world_inputs.json) and the [readout](replay_world.py). Run `python3 -S -m simulator.replay_world` from the repository root for ten signed readings. The wider comparison includes archived reductions. The historical register retains its original scores.

## Run the examples

Use Python 3.12 from the repository root. The examples use the standard library.

```sh
python3 -S -m simulator.examples exchange
python3 -S -m simulator.examples raised-clock
```

The exchange starts with one excitation at A. After a quarter of a population oscillation cycle it gives `P(A) = 0.500000000` and `P(B) = 0.500000000` at display precision. The clock example gives the measured fractional shift in units of 10⁻¹⁷, both predictions, both signed residuals and their direct difference.

```sh
python3 -S -m simulator.examples two-photon-yield
python3 -S -m simulator.examples two-photon-yield --preparation stage-survival
```

Both two-photon commands return status `1` for the open gap. The case uses the resonant row of the [swap calibration](../quantum/energy_exchange/detuning/results/chevron_transfer.csv) and [18 paired tomography block reductions](tomography_blocks.csv). The stage-survival trial estimates the preparation efficiency from the one-photon control and scores the separate two-photon readouts. [Published apparatus and measurements](https://doi.org/10.1038/s41467-024-50201-7)

## Run the optical studies

The [rubidium calculation](../quantum/energy_exchange/excitation_time/methods.md) requires NumPy and SciPy. It regenerates the seven ratios, two independent implementations of the weak readout and a phase plot. The [caesium path count](../quantum/energy_exchange/caesium_return/README.md) requires only the standard library. Run each command from the repository root.

```sh
python3 -m quantum.energy_exchange.excitation_time.replay
python3 -S -m quantum.energy_exchange.caesium_return.paths
```

These commands have their own experimental inputs and return success when the calculation completes. The results include experimental discrepancies.

## What one update does

Each configuration carries a complex amplitude represented by rational numbers. For a resonant exchange across one bond, the input is the population cycle count `u`, obtained from the number of cycles of a specified local reference and the exchange-to-reference frequency ratio. The update uses a rotation of angle πu.

```text
a′ = c a + i s b        b′ = c b + i s a        c² + s² = 1
```

The coefficients `c` and `s` approximate the cosine and sine of the angle and obey the stated identity exactly. The rational update therefore preserves total probability. The change in the receiver probability gives the signed excitation transfer. An angular error bound quantifies the difference from the intended rotation. A separate path propagator evolves several bonds together for a constant delivered Hamiltonian, with an explicit bound for its Taylor remainder. [Bond update](local.py) · [Path propagator](energy_path.py) · [Preparation and readout rules](protocols.py)

Run `python3 -S -m gravity.compact_binary.j0651.records` to print the journal and later J0651 forecasts, their timing covariances and the separate tidal and constant-period controls. The command exits with status 1 for the journal discrepancy. [Eclipse data and criteria](../gravity/compact_binary/j0651/README.md) · [Driven-clock calculation](../foundations/local_dynamics/contact_clock/recoil/driven/README.md)

Run `python3 -S -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.optics` to compare the conductance inferred from visible transmission with the independent infrared measurement and the interband reference. [Graphene calibration and clock forecast](../foundations/local_dynamics/contact_clock/recoil/driven/absorbing_drive/README.md)

The coating calculation and the pulse-pair calculation print their observed quantities, signed residuals and calibration assumptions. Both measurements keep their scoring gaps. The heat protocol gives the local gate times and accepts independently calibrated apparatus records. [Run both measurement comparisons](../foundations/local_dynamics/contact_clock/recoil/driven/absorbing_drive/photothermal/README.md#reproduction) · [Whole-assembly heat protocol](../foundations/local_dynamics/contact_clock/recoil/driven/absorbing_drive/heat.md)

Run `python3 -S -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.guard.west` for the six West et al. readings scored after one gain calibration. The JSON includes the two early misses in each cooling calculation. The detector protocol also has a runnable synthetic example for an interrupted graphene pulse. [Calorimeter data and example commands](../foundations/local_dynamics/contact_clock/recoil/driven/absorbing_drive/guard/README.md#reproduce-the-result)

The early-plasma example calculates polarized scattering on 14 directions and prints the exact shear coefficient as a fraction. The polarization and FIRAS examples score the measured spectra using the frozen transfer calculations. The DESI example shows how the galaxy ruler was calibrated. [Run the collision and both microwave comparisons](../cosmology/expansion_rate/acoustic/recombination/README.md#reproduction) · [Run the DESI distance test](../cosmology/expansion_rate/acoustic/README.md#data-and-reproduction)

## Standard predictions on the same inputs

The table records the full research replay, including the case-specific models and calibrations used for gravity, atomic and circuit experiments. Every case identifies the measured record, the reference used, the direct model difference and the verdict for each prediction. The optical-clock, two-photon, eclipse and graphene examples above reproduce their cases from the released inputs. [All 261 cases](measurement-results.md) · [Criteria and both preparation modes](measurement-results.csv) · [How the assumptions enter](../repo/publication/how-we-test.md)

| Reference laws and models | Examples of the records compared |
| --- | --- |
| General relativity and gravitational optics | Optical and rocket clock shifts, solar eclipse deflection, gyroscope drift, S2 stellar velocities, Saturn’s perihelion, Cassini round-trip ranges and the timing of the eclipsing binary J0651 |
| Newtonian gravity, material dynamics and elastic tides | Forces between gold spheres, Hanford rotating-source forces, a moving pendulum's gravity gradient, and lunar tides and reflector ranges |
| Quantum mechanics in an external gravitational field | Neutron transition frequencies, atom-interferometer phases, and differential free fall |
| Atomic and molecular quantum models | Hydrogen collisions and photon polarization, radiative lifetimes, precision transition frequencies, and molecular-ion binding masses |
| Circuit QED and coherent spin models | Cavity swaps and photon-number scaling, two-photon yield, driven spin phases, and molecular coherence readouts |
