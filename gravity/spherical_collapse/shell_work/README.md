# What can gravity know from the work of adding one shell?

Place a small amount of matter on a sphere. Weigh it locally, then measure how much the sphere's gravitational pull changes. Now repeat with the same sphere expanding. If a change of speed alters only the free kinetic energy, and if a clock and a moving piece of matter read the same geometry, the two experiments constrain each other. In spherical symmetry they fix the form of the gravitational binding energy. The same coefficient then predicts the clock shift, the fall of the shell and the bending of light.

**A finite result.** At one radius, write down the binding energies for seven equally spaced amounts of matter. One value sets the empty-shell zero. Require a symmetric energy exchange to measure the geometry of the middle preparation. Use two packet sizes and four matched exterior masses. Under those assumptions, the six remaining entries reduce to **one coefficient** wherever binding is nonzero. This is an exact statement about those seven entries. No derivative, extrapolation to infinite speed or arbitrarily small cell enters the proof. A change to the energy at an untested load can evade the entire record. The required moving, self-gravitating shell preparations are a mathematical experiment. [Finite proof, ambiguity and tolerance](derivation.md#two-packet-sizes-on-a-finite-table)

**The physical rule.** In units where energy and mass are measured as lengths, a shell of proper load $q$, circumference radius $R$ and proper radial speed $u$ has exterior mass

$$
m=q\sqrt{1+u^2}-\frac{q^2}{2R}.
$$

The first term counts the energy of the moving material. The second counts the gravitational work released while assembling it. Weak Newtonian gravity sets its scale. Between spherical shells, one mass and the radius determine the vacuum geometry. Two clocks at finite radii can compare rates directly. A material transition still needs an independently specified change in local energy. [Physical assumptions and consequences](derivation.md#what-is-being-measured)

**The comparison with GR.** GR already gives the same short formula from its spherical shell junction and the same stationary energy at a boundary. The gain here is a way to select the formula from finite, testable work comparisons and to identify the information those comparisons can discard. Both descriptions require one exterior mass. A reduction in the number of fundamental laws relative to GR remains open. [Explicit GR shell mass, Eq. 3.3](https://arxiv.org/abs/1909.06253) · [Brown and York's boundary energy](https://arxiv.org/abs/gr-qc/9209012)

## What measurements decide

| Observation | Result |
| --- | --- |
| Light passing the Sun | A speed-dependent binding law can preserve **all** resting-shell weights and clock rates while halving the bending of light. For Bruns's 20 eclipse stars this raises the displacement RMS from 0.0650″ to 0.318″ in one published reduction. In a separate radio experiment it raises the residual RMS from 0.155 to 59.85 milliarcseconds. The full-bending prediction is shared by the shell law and GR. [Eclipse analysis](../../../foundations/finite_math/two_body_echo/measurements.md#eclipse-starlight) · [Radio positions](measurements.md#light-passing-the-sun) |
| The Sun losing gravitating mass | Sunlight, neutrinos and the solar wind give $-8.67$ against $-10.20\pm0.47$ for the EPM2019 orbit solution, and $-8.51$ against $-6.13\pm1.47$ for the MESSENGER solution, all in $10^{-14}$ per year. Both theories miss the first case at its nominal orbital uncertainty. Solar-wind reconstructions disagree, the tracking partly overlaps, and the orbits measure $GM$. [Fluxes, sensitivities and signed residuals](measurements.md#energy-leaving-the-sun) |

![Measured radio constraint on speed dependence, and the two comparisons of solar energy loss with planetary tracking.](results/solar_measurements.png)

The material information still needed is visible even in a sphere. Two shells can have identical mass, radius, speed and exterior clock readings. Give one shell the pressure needed for equilibrium and it remains at rest. Let the other consist of cold dust and it begins to fall. A measured pressure–area relation supplies the missing input. [Exact pressure and free-fall example](derivation.md#which-property-of-real-matter-is-still-needed)

The changing-shape extension derives angular surface work and the signed gravitational response to a near–far stiffness difference. For weak elastic tides one weighted radial average controls its exterior field. The drop, lunar altimetry and GRAIL records test this compression. A general time-dependent source still requires incoming and emitted radiation. [Material work and observed tides](../../material_tides/README.md) · [Weak retarded source](../../compact_binary/README.md)

## Reproduction

Run from the project root. The stored observations and geometry suffice with the Python standard library.

```sh
python3 -S -m unittest simulator.test_shell_work
python3 -S -m gravity.spherical_collapse.shell_work.study --out build/shell-work/reproduction
python3 -S -m simulator check --case vlba-solar-shell-work --table
python3 -S -m simulator check --case solar-mass-loss-epm --table
python3 -S -m simulator check --case solar-mass-loss-messenger --table
```

The full replay covers 412 implementation tests and 109 measured cases in each preparation mode. All 106 previously registered measurement reports reproduce exactly. Of the three new comparisons, the radio record and MESSENGER meet their stated criteria for both models. EPM2019 adds one shared nominal discrepancy.

The EPM case returns a gap at the stated criterion. The optional `--plot` switch uses Matplotlib. The archive instructions reproduce the daily flux records, the published radio tables and the scheduled geometry. [Archive reconstruction](measurements.md#rebuild-the-data) · [Full numerical results](results/comparison.json)
