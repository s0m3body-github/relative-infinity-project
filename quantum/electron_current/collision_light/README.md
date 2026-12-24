# How much of a hydrogen collision does its photon remember?

Calibrating one finite excitation transfer on a separate experiment recovers all six central count ratios and preserves the 140° photon correlation. Two earlier 54 eV measurements exceed the available flux for that transfer even with an energy-specific strength. [Signed measurements, transfer and counterexample](response/README.md)

After an electron excites hydrogen, a detector can register that electron in coincidence with light from the same atom. For a selected scattering angle, **three bytes suffice to predict the conditional probability of any ideal polarization analyzer to within 0.00340**. Absolute intensity is a separate observable. Before the collision ends, the calculation needs substantially more information to predict what those three bytes will contain. [Derivation and finite encoding](derivation.md#what-can-be-discarded-after-the-collision) · [Encoded states and detector readouts](results/polarimeter.csv)

A second simplification concerns frequency. For an 8.11 ps first-order observation of the $2p\to1s$ photon, evaluating the ordinary spectrum at the transition frequency gives a rate within **0.0193%** of the full finite-time frequency integral. An explicit sum with 1,025 positive frequency weights has a **0.0391%** bound against that integral. Both certificates include the spatial phases of the electron and proton currents. The available lifetime measurements have a different preparation and time window. For scale, an exponential decay with the measured-order lifetime already departs from its initial linear loss by about 0.25% over 8.11 ps. [Frequency certificate and assumptions](derivation.md#a-finite-observation-time-for-the-photon-frequency) · [Rational calculations](bounds.py)

## One set of orbitals against three kinds of measurement

We solve the two-electron Coulomb collision, including repeated scattering and exchange of the indistinguishable electrons. The same target $1s$ and $2p$ orbitals determine the electric-dipole lifetime. The incident beam energy, electron charge and particle masses are independent inputs. The nominal calculation uses 24 radial target orbitals, up to 53 coupled angular channels, 600 projectile radial nodes and partial waves through $L=112$. The numerical wavefunction is considerably larger than the photon record. The original single-collision calculation remains separately reproducible. [Calculation and assumptions](derivation.md#solving-the-collision) · [Earlier single-collision test](../radiation/measurements.md)

| Published observable | Finite calculation within tolerance | Standard reference within tolerance |
| --- | ---: | ---: |
| Six elastic-to-excitation ratios, three quoted errors | 4/6 | 6/6, coupled-channel optical |
| 37 absolute excitation cross sections, two quoted errors | 20/37 | 24/37, coupled-channel optical |
| Three independent hydrogen $2p$ lifetimes, two quoted errors | 3/3 | 3/3, analytic hydrogenic dipole |
| Three polarization components at nine angles in deuterium, two quoted errors | 16/27 | 16/27, 70-state convergent close coupling |
| Two angular correlations at twelve angles in the corrected hydrogen figure, two plotted error bars | 21/24 | 20/24, propagating exterior complex scaling |

The absolute cross-section criterion requires at least half the points at **each** energy. Both calculations get only 2/10 at 100 eV. The polarization components in each bin share detected events and calibrations. Counts in the table are descriptive componentwise comparisons. The comparison retains the reported uncertainties, both signed residuals and the direct difference between predictions on each point. [All 97 comparisons](results/measured.csv) · [Cross sections and reference tables](https://doi.org/10.1103/PhysRevA.41.5916) · [Coincidence measurements](https://doi.org/10.1088/0953-4075/37/9/010) · [Corrected experiment](https://doi.org/10.1088/0953-4075/39/20/C01)

![Three panels compare the measured scattering ratios, circular polarization and 2p lifetime with the finite calculation and the reference for each experiment.](results/collision_and_light.png)

### The two ratios that still miss

The follow-up recovered the original spectrometer paper and an independent 1999 measurement. At 60° the later absolute excitation agrees with the 24-orbital model. The directly measured elastic/excited ratio retains its discrepancy. The two larger target spaces test how much angular and radial detail each prediction needs. [Original and later measurements, controls and signed forecasts](response/README.md)

| Incident energy | Electron angle | Measured elastic / $n=2$ | 18 orbitals | 24 orbitals | Published coupled-channel optical |
| --- | ---: | ---: | ---: | ---: | ---: |
| 100 eV | 30° | 11.4 ± 0.7 | 10.63 | 10.58 | 10.6 |
| 100 eV | 45° | 14.5 ± 0.8 | 16.71 | 16.92 | 16.1 |
| 100 eV | 60° | 14.8 ± 0.8 | 16.64 | 17.46 | 15.0 |
| 200 eV | 30° | 25.4 ± 1.4 | 26.58 | 26.69 | 27.8 |
| 200 eV | 45° | 28.8 ± 1.5 | 31.57 | 31.60 | 30.6 |
| 200 eV | 60° | 35.8 ± 2.5 | 32.09 | 31.92 | 29.7 |

All six pass in the wider 18-orbital run. The larger calculation misses the 100 eV points at 45° and 60° by **+3.03** and **+3.32** quoted errors. Holding the 24-orbital target fixed and raising the partial-wave cutoff from 96 to 112 moves those two ratios by less than 0.01. Adding three target $g$ orbitals through $L=14$ gives 16.80 and 17.51 in a mixed-box sensitivity run. Selecting the smaller basis because it passes would conceal the uncertainty in virtual excitation and ionization. The earlier finite plane-wave calculation missed all six. [All basis and angular-cutoff comparisons](results/basis.csv) · [Published ratio measurement](https://doi.org/10.1088/0022-3700/20/17/031)

### How much would a finite detector aperture move those two ratios?

Keep the 24-orbital target and the electron energy fixed. Let a circular detector count electrons uniformly per unit solid angle within a cone around its stated direction. Give the elastic and excited channels the same transmission. The count ratio is the integral of the elastic differential cross section divided by the integral of the summed excitation cross section. This construction can be tested using the archived amplitudes before obtaining the apparatus acceptance.

| Assumed cone half-angle | 100 eV at 45° | 100 eV at 60° | Number of the six ratios within three quoted errors |
| --- | ---: | ---: | ---: |
| Point detector | 16.9209 | 17.4576 | 4 |
| 1° | 16.9176 | 17.4599 | 4 |
| 2° | 16.9080 | 17.4623 | 4 |
| 5° | 16.8369 | 17.4494 | 5 |
| Measured | 14.5 ± 0.8 | 14.8 ± 0.8 | |
| Published point reference | 16.1 | 15.0 | 6 |

The 5° example moves the 45° calculation inside its acceptance band. At 60° the same change moves the ratio by only −0.0083, while −0.2576 is needed to reach the upper edge. Each tested aperture leaves that reading outside. Doubling the integration nodes from 48 to 96 changes the ratios by at most 1.1 × 10⁻¹⁴. This is numerical agreement for the stated cones. The actual angular transmission for elastic and energy-loss electrons and the incident energy spread still need an apparatus calibration. The published reference in the table is a point calculation. The archive retains the six original scores. [Ratios, signed changes and quadrature for both energies](results/aperture.csv) · [Original experiment](https://doi.org/10.1088/0022-3700/20/17/031) · [Independent coupled-channel calculation](https://doi.org/10.1103/PhysRevA.41.5916)

The finite target predicts a lifetime of **1.59619 ns**. The analytic dipole value is **1.59619 ns** to the same precision. Bickel and Goodman measured 1.600 ± 0.004 ns, Chupp and colleagues measured 1.600 ± 0.010 ns, and Kelley obtained 1.555 ± 0.021 ns. The last differs by 1.96 quoted errors. Including the analytic two-body spatial current form factor changes the finite-target value to 1.59621 ns. The earlier hypothesis of a second, equal photon width is still tested separately. [Foil lifetime](https://doi.org/10.1103/PhysRev.148.1) · [Independent foil experiment](https://doi.org/10.1103/PhysRev.175.44) · [Field preparation and distance scans](../radiation/measurements.md)

### What the detector forces us to keep

In the 2004 deuterium experiment at 25°, the directly measured circular Stokes parameter was **−0.307 ± 0.028**. The authors' correction for photon collection geometry and post-collision evolution gives **−0.388 ± 0.035** for the initial excited state. Discarding the imaginary coherence would predict zero and change the fitted probability at a circular analyzer by **0.194 ± 0.018**. The effect survives storing the state in three bytes. Two specially chosen directions also suffice to integrate the total radiation of any planar dipole exactly. Circular analysis retains phase information absent from that total. [Published Table 2 and apparatus](https://mural.maynoothuniversity.ie/id/eprint/9790/1/MC-Direct-Measurement-2004.pdf) · [Finite direction and phase derivation](derivation.md#what-can-be-discarded-after-the-collision)

At 30° the same experiment found reduced circular polarization **−0.354 ± 0.053**. The 24-orbital prediction is **−0.753** and the published conventional curve gives approximately **−0.782**. Its observed polarization degree of **0.58 ± 0.11** corresponds to a minimum probability error of **0.210 ± 0.055** if the reconstructed state is forced to be pure. The 2006 Williams–Mikosza experiment reported stronger circular polarization near this angle and agreement with the conventional calculations. Finite angular acceptance or mixing over collision conditions can change the reconstructed degree. The two campaigns therefore constrain the interpretation of electron exchange differently. The separate 2006 correction to the **1981** experiment is incorporated point by point. [2004 polarimetry](https://doi.org/10.1088/0953-4075/37/9/010) · [Independent 2006 campaign](https://doi.org/10.1088/0953-4075/39/20/009) · [1981 data correction](https://doi.org/10.1088/0953-4075/39/20/C01)

## What this establishes for Hajduch

The finite description has an explicit advantage for a specified question. A subsequent polarimeter needs three bytes per scattering bin at the stated precision, even if its orientation is chosen later. A finite observation of the ordinary dipole photon admits a frequency error bound before any fit. Standard quantum mechanics also admits both reductions. The project still uses the Coulomb Hamiltonian, the electromagnetic field and fermionic exchange to predict the prepared state. A finite two-site counterexample shows that charge conservation and one-electron measurements alone allow different collision laws. An independent microscopic simplification over QED would need to select among them. [Local-law counterexample](derivation.md#what-the-local-interaction-supplies)

For a single charge kick at the six observed momentum transfers, the exact probability outside $1s,2s,2p$ is **74% to 99.7%**. Bounding repeated encounters requires the amplitudes that leak into omitted states and can return before the detector fires. The finite packet residual identifies a specific next calculation and the denominator needed for an elastic-to-inelastic ratio. Under universal proper-time transport the same $2p-1s$ internal energy adds **$1.8181\times10^{-35}$ kg** to the atom's rest mass. Independent experiments on molecular binding address inertia. A new coupling of this excitation to gravity still requires its own measurement. [Collision residual](derivation.md#why-the-same-shortcut-fails-inside-the-collision) · [Molecular mass and gravity](../../../gravity/material_universality/charged_binding/README.md)

[Follow-up session handoff](../../../repo/continuity/README.md) · [Data provenance, digitization and reproduction](reproduction.md) · [Five live measurement cases](../../../simulator/README.md#measurement-cases)
