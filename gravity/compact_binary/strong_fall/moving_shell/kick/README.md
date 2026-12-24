# What a returning flash and two shrinking orbits tell us about the field

A neighbouring clock can report how fast it ticks. Could disturbances in that one number also carry gravitational momentum and energy? **The simplest version carries too little orbital energy.** With its strength fixed by static attraction and its speed fixed by light, the outgoing scalar wave predicts −4.59 fs/s for the orbital period change of PSR J1738+0333. Radio timing gives −27.2 fs/s with a conservative uncertainty allowance of 3.13 fs/s. The tensor calculation gives −27.54 on the same masses. Eight later eclipses of a separate white-dwarf pair also favour the tensor prediction. Both laws miss an earlier group of eleven eclipses. [Measurements, uncertainties and scope](observations.md) · [Pulsar timing](https://doi.org/10.1103/7j1h-8vf2) · [Eclipse data](https://whitedwarf.org/theses/hermes.pdf#page=113)

The angular calculation itself does simplify. Six directions through opposite corners of an icosahedron recover the full leading quadrupole average exactly. Fewer fixed directions miss some symmetric source. This removes angular discretization as an explanation for the missing power. [Proof, assumptions and minimal direction count](observations.md#how-many-directions-does-the-radiation-calculation-need)

A directional continuation reconstructs the leading quadrupole from the material coasting law. A separate additive test-layer hypothesis fixes a third signed shell forecast on the same pulses. The Double Pulsar and J0348 test how much common radiation strength the measured orbits allow. [Follow-up calculations and retained failures](../stress/README.md)

## Kick the material while the light is in flight

In the simulator a central clock sends a flash to a hollow shell. During the flight the material transfers a known amount of energy from its tension into two waves travelling in opposite directions around it. The shell moves, a field disturbance crosses the surrounding space and the flash returns. A separate knob in the proposed action allows the wall to store energy when its local clock rate changes. Two choices for that storage give identical resting and coasting calibrations. Freeze each choice for two runs and delay the start of the same pressure pulse by one sixteenth of the settled outward flight. [Material law and protocol](protocol.md) · [Equations and finite bounds](derivation.md)

| Surface storage | Earlier pulse | Later pulse | Later minus earlier |
| --- | ---: | ---: | ---: |
| Zero | [0.0149517, 0.0149692] | [0.0189281, 0.0189385] | **[+0.0039590, +0.0039867]** |
| Unit | [0.0083614, 0.0083664] | [0.0032512, 0.0032517] | **[−0.0051151, −0.0051098]** |

Each entry is the change in the return reading divided by the empty reading, **per unit of small drive amplitude at zero drive**. All four kicks delay the return. Moving the same kick later reverses the sign of the *difference between runs* when the storage law changes. This is a calculable way to choose between the two laws. In a separate calibration run, the local fractional stretch of a marked arc at pulse end is 0.0078725–0.0078734 per unit drive for zero storage, and 0.0025128–0.0025131 for unit storage. A measurement precise enough to resolve 0.005 on this scale could select between them before using an echo. The material and this strong-field clock are simulated. [Signed interval results](results/study.json)

How much information can this clock discard? A predictor given only the common coasting calibration must give the same number for both materials. The two allowed pulse contrasts are separated by at least 0.00906885, so at least one error must exceed 0.0045344 in empty-clock units per unit drive. Within these two specified alternatives, a single bit from the independent strain measurement suffices to select the sign.

The same update follows the momentum. For the earlier pulse with zero storage, at reflection the northern shell has gained 0.01074651 momentum units. The neighbouring half-annulus holds 0.00002715 and 0.00128586 has crossed its outer surface at $33R/32$. The material and field tractions across the equator supply their sum. At the return the corresponding numerical values are 0.00478900, −0.00003704 and 0.00219155. The opposite hemisphere balances them. A second cut gives an independent check on the intervening volume. The negative field change is relative to the resting run. [Units, traction and conservation](derivation.md#where-the-momentum-goes) · [Both cuts, both events and grid differences](results/momentum.json)

![The later start raises one simulated echo and lowers the other. The scalar radiation forecast gives less decay than the pulsar timing and less eclipse advance than the later white-dwarf measurements.](results/clock-and-binaries.png)

The pulsar data bars show the published 2012 error and the 2026 covariance allowance. Its prediction bars span the two-marginal-error mass box. The eclipse bands show pointwise early-clock and shared mass uncertainty, with individual observational errors on the points. The scored joint calculation retains all correlations. [Numerical observations and calibrations](observations.md)

## What the failures decide

Retire the universal, canonically normalized, light-speed **scalar-only radiation law** for nearly circular binaries with these mass and orbit calibrations. It predicts one sixth of the tensor power. Even at the favourable edge of the pulsar inputs the needed power is more than 3.53 times the scalar prediction. An arbitrary multiplier would introduce an independent radiation strength. The successful static clock comparison survives as a conditional stationary calculation. A direction-dependent exchange that transports shear has a concrete target for the missing power. The [existing weak tensor calculation](../../../README.md) already attains the reference normalization on its stated inputs. The open question is which material and link degrees of freedom derive it, together with the stationary work and the driven clock. The simulated wall strain can test its own material storage assumption independently.

## Reproduction

Run from the project root. The study, interval bounds and simulator use the standard library. The measured cases return status 1 for the scalar gap. Add Matplotlib for the figure and NumPy/SciPy for the direct characteristic replay.

```sh
python3 -S -m unittest simulator.test_shell_kick
python3 -S -m gravity.compact_binary.strong_fall.moving_shell.kick.study --out build/shell-kick/study.json
python3 -S -m simulator check --case j1738-scalar-radiation --json
python3 -S -m simulator check --case j0651-scalar-eclipse --json
python3 -m gravity.compact_binary.strong_fall.moving_shell.kick.study --out build/shell-kick/study.json --figure build/shell-kick/clock-and-binaries.png
python3 -m gravity.compact_binary.strong_fall.moving_shell.kick.independent --verify --bins 256 --out build/shell-kick/momentum.json
```

The following commands recover 19 optical rows from the pinned paper and vector figure with Poppler, and the 1,019 radio arrival records from EPTA's revision-pinned archive. Fifty-six radio records lack exposure durations. The binary scores themselves use the published corrected timing products and the previously recovered eclipse data.

```sh
python3 -S -m gravity.compact_binary.strong_fall.moving_shell.kick.optical --archive build/shell-kick --out build/shell-kick/velocities.csv
cmp build/shell-kick/velocities.csv gravity/compact_binary/strong_fall/moving_shell/kick/velocities.csv
python3 -S -m gravity.compact_binary.strong_fall.moving_shell.kick.timing_archive --archive build/shell-kick/epta-source --out build/shell-kick/recovered-radio
```
