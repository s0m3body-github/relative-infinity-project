# Can an electric charge use Hajduch’s escaping light mode?

**[Can moving matter and its light share one spatial law?](moving/README.md)** At a measured bismuth speed the original lattice allows a ground ion with continuum kinematics to emit. Giving the ion and photon the same concave spatial difference forbids that channel. Lithium laser frequencies and two bismuth lifetimes then constrain the allowed spacing.

A field that reverses sign between neighbouring sites can still couple to a conserved electric current. **How strongly it couples depends on the charge distribution, the energy needed for recoil, and the electromagnetic field law.** Hydrogen supplies a laboratory test of one proposed answer. Giving an excited atom a second radiation channel as strong as its ordinary one predicts a lifetime of **0.7981 ns**. Two foil experiments measured **1.600 ± 0.004 ns** and **1.60 ± 0.01 ns**. An independent experiment that prepared the emitting state with an electric field found **1.555 ± 0.021 ns**. The ordinary current predicts **1.5962 ns** from masses, charge and the hydrogen wave functions. [Bickel and Goodman](https://ifsc.usp.br/~hoyos/courses/2013/SFI5707/2p-3p-states-hydrogen.pdf) · [Chupp, Dotchin and Pegg](https://doi.org/10.1103/PhysRev.175.44) · [Kelley, conclusion and experimental tables](https://scholarworks.montana.edu/bitstreams/1688fed3-372b-4ed8-b97f-9037237da4dd/download#page=140) · [Predictions and signed residuals](results/widths.csv)

All 15 additional field-free scans reject the equal extra width even at twice the accelerator’s rated energy. The ordinary rate fits 14/15 at the independently reduced quantum-beat velocities and 15/15 at the nominal settings. [Beam counts, energy bound and calibration sensitivity](beam_test/README.md)

The square-flux electromagnetic law now gives an absolute 2p lifetime for both elements. It meets both foil readings, the gas-prepared lifetime, and the same fourteen beam intervals as the ordinary rate at measured velocities. It also predicts the signs and sizes of two helium asymmetries and three measured detector ratios. At the independently chosen mesh resolution all eight earlier metastable-ion controls stay inside two quoted errors. [Spatial and temporal bounds](plaquette.md) · [Measured detector ratios and upper limit on extra width](quench.md)

The subsequent collision study uses the same finite target for repeated electron scattering and the ordinary photon lifetime. It also tests photon polarization in coincidence with the outgoing electron and derives finite angular, frequency and readout bounds. Its two open ratio measurements are both at 100 eV. [One collision and the light it emits](../collision_light/README.md) · [Follow-up calculation](../../../repo/continuity/README.md#the-two-measurements-to-resolve)

## What reaches a receiver outside the collapse?

On the existing two-channel shell model, an excited five-column emitter switches on as its inner edge passes $0.72735R_s$. All five columns lie inside $R_s$. Its local transition and the passive detector have the same frequency. Both couple through a transverse charge current derived from a Hamiltonian with a phase on each bond. The two emitters below have the same total coupling, centre and mean-square width. The detector at $100R_s$ counts by network time $140R_s/c$. [Current derivation](derivation.md#which-field-does-the-charge-sample) · [Earlier moving-source protocol](../../../gravity/spherical_collapse/material_mirror/README.md#a-source-that-continues-to-fall)

| Emitter and detector | 16 cells per $R_s$, bulk detector | 32 cells per $R_s$, bulk detector | 16 cells per $R_s$, detector at guide end |
| --- | ---: | ---: | ---: |
| Smooth orbital at both | 0.0000160% | 0.00000388% | 0.02838% |
| Modulated orbital at both | 1.65079% | 0.90675% | 4.55410% |

These are percentages of the initially prepared excitation. The coordinate of the **inner** column sets the gate trajectory. On the coarser mesh the outermost source column is at $0.97725R_s$. Doubling the resolution holds the proper gate duration approximately fixed and halves the physical width of each device. Refining the time integration alone changes the two coarser bulk probabilities by $2.3\times10^{-13}$ and $4.5\times10^{-11}$ of one excitation. The two orbitals use distinct binding potentials. The gate switches externally, freezes the radial orbital, and assumes that the electromagnetic link projects locally onto the existing optical carrier. A freely translating hydrogen atom has a different energy and momentum balance. [All 18 runs, mixed contacts, loss channels and refinement](results/falling_currents.csv) · [All final orbital states](results/sidebands.csv)

![Two emitters with the same long-wave strength, the alternating current of a resolved hydrogen atom, and an observed hydrogen decay curve with two lifetime predictions.](results/charge_and_light.png)

## What the atomic measurements allow

Let $\eta$ be the additional integrated decay rate divided by the ordinary rate, with the ordinary electromagnetic strength fixed independently. Each lifetime gives an upper value by requiring $\tau_{\rm ordinary}/(1+\eta)$ to lie within two of that experiment’s quoted errors. This is a per-campaign compatibility calculation. A count at one remote detector samples only part of the radiation.

| System and preparation | Measured lifetime | Ordinary current | Largest compatible $\eta$ |
| --- | ---: | ---: | ---: |
| H, Bickel–Goodman foil | 1.600 ± 0.004 ns | 1.59622 ns | 0.265% |
| H, Chupp et al. foil | 1.60 ± 0.01 ns | 1.59622 ns | 1.03% |
| H, Kelley electric-field preparation | 1.555 ± 0.021 ns | 1.59622 ns | 5.50% |
| He⁺, Drake et al. quenching asymmetry | 99.717 ± 0.075 ps | 99.6995 ps | 0.133% |

Bickel and Goodman quote a beam-velocity accuracy better than 0.5%. Allowing that full scale shift in addition to the quoted lifetime errors relaxes the first limit to **0.766%**. The Kelley result lies 1.96 quoted errors below the ordinary calculation. We also reconstructed 23 signal and background count pairs from its run T18. In the longest scan, 202 counts above background survived at the last position. Calibrating intensity at the first position predicts **225** with the ordinary width and **4.3** with the doubled width. The helium limit uses the experiment’s conversion from angular interference to a lifetime and the indicated nonrelativistic current. Its interpretation assumes that the added channel changes the total width while preserving that conversion. [Beam counts and forecasts](results/beam_counts.csv) · [Measurements, controls and source tables](measurements.md) · [Helium experiment](https://doi.org/10.1103/PhysRevA.46.113)

A specific model connects these limits to the spatial current. With the nucleus centred on a site, a binned hydrogen wave function, and two photon modes of equal available weight, the calculated extra rate is **0.196%** at one reduced Bohr radius per cell and **0.607%** at 1.2 radii. The tighter foil bound is crossed near **1.049 radii** in that model. A different recoil law closes the whole high-momentum channel below **2.852 pm** for an isolated hydrogen atom initially at rest. Both calculations treat cell size as a model input. [Atomic form factor and recoil calculation](derivation.md#recoil-of-an-isolated-atom) · [Spacing and energy sweep](results/size_and_recoil.csv)

Electron scattering tests another part of the atom model. A single collision treated in the plane-wave Born approximation reproduces only **1 of 37** measured differential cross sections within two quoted errors. It misses all **six** separately measured elastic-to-inelastic ratios by more than three errors. The published coupled-channel calculation passes **24 of 37** and **6 of 6**, respectively. The two methods use the same observations. These failures limit the collision model’s use for inferring the spatial profile. The optical lifetime measures the transverse current, whereas the collision exchanges longitudinal momentum with the charge density. [Scattering protocols and numerical sensitivity](measurements.md#what-electron-scattering-tests) · [37 angle residuals](results/angle_residuals.csv) · [Six ratios](results/ratio_residuals.csv)

## Does a horizon follow?

Mercury already tests the smooth exterior. Its spherical relativistic precession is 42.98 arcseconds per century, and both the smooth Hajduch branch and GR forecast the same 220 reserved MESSENGER ranges to 1.99 m RMS under the shared calibrations. The latest material calculations test a different condition for an event horizon, whether **every physically accessible signal** is trapped. A local phase symmetry and the measured weak-field orbit leave this question open. Even choosing a nearest-plaquette electromagnetic action removes the cheap alternating photon in vacuum while admitting an outward, high-energy mode inside $R_s$ for one centred drift rule. At $0.72735R_s$ its minimum comoving energy at positive network frequency is approached at $1.0443\hbar c/h$. [Mercury field derivation and forecast](../../../gravity/orbits/mercury/README.md) · [Electromagnetic action and photon cost](derivation.md#changing-the-electromagnetic-field-law)

The next discriminating calculation is a freely falling bound atom and its field evolved by one specified local action, with recoil, internal final states and a distant receiver in the same calculation. The results here supply checks it must meet, including the independent atomic widths and the switched-emitter limit. Whitten’s translation and maintenance budget and Sharma’s three-way split motivate the horizon question. This study’s charge Hamiltonians, recoil alternatives and drift rule belong to the Hajduch investigation. [Whitten](https://causalbudgetframework.com/) · [Sharma, Paper 22](https://www.vijayshankarsharma.com/papers/p22/time-identifying-the-cause-and-effects-and-unifying-general-and-special-relativity.php) · [Project comparison of the proposals](../../../foundations/process_budget/horizons.md)

## Reproduction

Run from the project root. The live measurement cases use the standard library and archived charge columns. The three-dimensional eigensolves, moving-source evolutions and figure use the [existing numerical environment](../../../gravity/spherical_collapse/falling_exchange/README.md#reproduce). The mesh sizes in the atom and collapse calculations are numerical choices with independent units.

```sh
python3 -S -m unittest simulator.test_charge_radiation
python3 -S -m simulator check --case hydrogen-extra-width --json
python3 -S -m simulator check --case helium-ion-extra-width --json
python3 -S -m simulator check --case hydrogen-impact-angle --table
python3 -S -m simulator check --case hydrogen-impact-ratio --table
python3 -m unittest discover -s simulator -t .
python3 -S -m simulator check --json
```

```sh
py=build/falling-exchange/env/bin/python
out=build/charge-probe-reproduction
export OPENBLAS_NUM_THREADS=1
mkdir -p "$out"
"$py" -m unittest quantum.electron_current.radiation.test_spatial
"$py" -m quantum.electron_current.radiation.atom_grid --out "$out"
"$py" -m quantum.electron_current.radiation.flight "$out/falling_currents.csv"
"$py" -m quantum.electron_current.radiation.report --out "$out"
"$py" -m quantum.electron_current.radiation.figure --out "$out"
```
