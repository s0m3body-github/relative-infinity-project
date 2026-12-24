# Measurements and reproduction

The measured angular and molecular calibrations, full 1987 paper, later mixed-beam data and new 34- and 36-orbital runs are available in the follow-up. [Sources](response/sources.md) · [Reproduction](response/reproduction.md)

## Where the numbers came from

| Record | Source and handling |
| --- | --- |
| Elastic / summed $n=2$ ratios | The six Lower et al. observations, errors and independent coupled-channel optical predictions in Bray, Madison and McCarthy Table XI are shared with the earlier impact fixture. The denominator combines $2s$ and $2p$. [Original measurement](https://doi.org/10.1088/0022-3700/20/17/031) · [Published tables IX–XI](https://doi.org/10.1103/PhysRevA.41.5916) · [Shared numbers](../radiation/data/impact_ratios.csv) |
| Absolute excitation | The 37 measurements of summed $n=2$ differential cross section and the conventional calculation come from Table X. The energy of its first series is 54 eV. Two suspicious printed exponents stay in the score. The earlier study gives the alternatives. [Original measurement](https://doi.org/10.1088/0022-3700/8/10/016) · [Shared numbers](../radiation/data/impact_angles.csv) · [Printed exponents and sensitivity](../radiation/measurements.md) |
| Ordinary lifetime | Two foil preparations and a field-prepared beam. The third campaign supplies a shorter lifetime, with a larger statistical error and documented velocity and field systematics. All three are independently scored against the same finite target. [Experiments and reconstruction](../radiation/measurements.md) |
| D polarization, 2004 | Table 2 gives the directly observed Stokes parameters, the authors' reduced parameters with errors and their covariance-aware polarization degree. The target was deuterium, with negligible hyperfine effects in this reduction. The incident energy was 54.4 eV, spread about 0.5 eV. A 10.2 eV energy loss selected $n=2$. The photon cone had half-angle 28°. The electron entrance solid angle was approximately $9\times10^{-4}$ sr, reduced to $7\times10^{-5}$ sr at 10° and below. [Primary PDF](https://mural.maynoothuniversity.ie/id/eprint/9790/1/MC-Direct-Measurement-2004.pdf) · [Table transcription](data/stokes_2004.csv) |
| Conventional polarization | Read the thick 70-state convergent close-coupling curves from the actual vector lines in Figs. 5–7 of the same PDF. Axes are calibrated from grid coordinates and adjacent vertices interpolated at the nine published angles. The three plots have separate coordinate systems and finite line widths. Printed CSV digits reproduce the extraction. At four angles the reconstructed reference norm exceeds one, by up to 0.019. The curves are used component by component. Their derived norms are diagnostic only. [Digitized reference](data/ccc_2004.csv) · [Curve extraction](digitize.py) |
| H correlations, original and revised | The 2006 corrigendum reanalysed the 1981 photon/electron runs after a handed-coordinate error at large angles. Its figure gives seven filled points through 70° and five open points at 80°–140° for each parameter. We read centres, cap-to-cap errors and the independent PECS curve from the embedded 709 × 968 pixel figure. One pixel is roughly 0.00255 in $\lambda$ and 0.00103 in $R$. Where the curve is steep the horizontal placement also affects the reading. $\lambda$ at 70° is about 0.815 in this figure and 0.916 in the earlier Table IX. The figure is used consistently for the score. The superseded rows, including the 130° point absent from the correction, remain available. [1981 experiment](https://doi.org/10.1088/0022-3700/14/7/014) · [Corrigendum Fig. 1](https://iopscience.iop.org/article/10.1088/0953-4075/39/20/C01/pdf) · [Corrected figure readings](data/correlations_2006.csv) · [Earlier Table IX](data/williams_original.csv) |
| Independent new H experiment, 2006 | Williams and Mikosza also published a new Stokes experiment spanning 2°–140°. They report agreement with conventional calculations and a disagreement of up to about four standard deviations with the 2004 circular-polarization measurements near 30°. Its published campaign-level conclusion is quoted separately. The five live cases include no numerical rows attributed to this new run. [New experiment](https://doi.org/10.1088/0953-4075/39/20/009) |

The two Stokes reductions, polarization degree and replay of the detector readings come from the same experiment. The live test uses only the reduced components and their individual errors. The degree has its *own* reported uncertainty. Inverting the authors' Eq. (11) gives the measured-frame diagnostic, including the photon cone. Predictions of the excited state use the central incident energy, scattering angle and a stationary nucleus for the collision. The beam profile and its full spatial and angular response would be needed for a run-specific convolution. The isotope shift in bound hydrogen energies is below 0.03% from H to D. Projectile recoil, two-electron mass polarization and beam systematics are outside the quoted computational diagnostics. [Reconstructed detector readouts](results/polarimeter.csv)

Williams’s 1981 Tables 1 and 2 give two-standard-deviation widths. The archived `williams_original.csv` transcribes the 1990 compilation, which misprints the original 70° population as 0.916. The original paper gives 0.816. Separate cases score the primary observations at one printed width and preserve the historical figure and compilation scores. [Primary tables and source checks](response/angular_exchange/README.md#what-williams-actually-reported)

Near a two-bar boundary a graphical reading should be interpreted at graphical precision. For example the corrected $\lambda$ at 100° reads about 0.590 with a half-bar of 0.034. The finite calculation differs by 2.06 plotted half-bars and the PECS curve by about 2.48. The corrigendum describes the corrected large-angle data as agreeing within two standard deviations. The live record retains both the figure values and that qualification. [Figure extraction with original pixels](digitize.py) · [Signed residuals](results/measured.csv)

The continuation point is the size of the omitted collision contribution at 100 eV, 45° and 60°. The handoff gives the signed targets, the available amplitudes, the missing packet information and the status of both full-suite preparations. [Resume the collision calculation](../../../repo/continuity/README.md#the-two-measurements-to-resolve)

## Run from the project root

The shipped complex scattering columns can be replayed with standard-library Python. The measurement table has 97 rows. Each row gives the experimental value, its error, both predictions and all three signed differences. The simulator returns a nonzero exit code for a registered measurement gap.

```sh
python3 -S -m unittest simulator.test_collision_light
python3 -S -m simulator check --case hydrogen-exchange-ratio --json
python3 -S -m simulator check --case hydrogen-exchange-angle --table
python3 -S -m simulator check --case hydrogen-exchange-lifetime --table
python3 -S -m simulator check --case deuterium-impact-photon-stokes --table
python3 -S -m simulator check --case hydrogen-impact-photon-correlation --table
python3 -S -m quantum.electron_current.collision_light.report --out build/collision-light/replay
```

Run `python3 -S -m quantum.electron_current.collision_light.acceptance > build/collision-light/aperture.csv` for the four angular acceptance scenarios. They reuse the archived nominal amplitudes and integrate separate elastic and excited count rates. The cone geometry and its analytic check use the Python standard library. The published ratio observations and reference point values are identical across the four scenarios. [Numerical comparison](results/aperture.csv)

Regenerating the radial solve requires NumPy and SciPy. One BLAS thread per worker keeps large concurrent solves practical. The following command independently regenerates the numerical input to all five fixtures. The report's `--archive` option scores the newly generated columns. A run uses substantial memory when several exchange matrices are resident together. Reducing the number of workers preserves the calculation.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m quantum.electron_current.collision_light.generate --counts 8,7,5,4 --radius 120 --order 10 --lmax 112 --exchange-through 32 --workers 4 --out build/collision-light/nominal.json
python3 -S -m quantum.electron_current.collision_light.report --archive build/collision-light/nominal.json --out build/collision-light/regenerated
python3 -m unittest quantum.electron_current.collision_light.test_solver
```

The photon transition depends on the independently parameterized isolated-atom Hamiltonian. For collision, positive-energy pseudostates represent ionization, the exact exchange integral is included through $L=32$, and all the retained direct channels are coupled through $L=112$. For the nominal run the largest open-flux defect among the solved spin columns is $3.3\times10^{-10}$. At $L=33$ restoring exchange changes the largest outgoing column entry by $2.84\times10^{-9}$ at 54.4 eV and $3.04\times10^{-6}$ at 200 eV. The corresponding 200 eV changes at $L=40,48$ are $3.34\times10^{-7}$ and $1.48\times10^{-8}$. These are sampled numerical sensitivities. The finite spectral and three-byte bounds have separate analytic proofs. [Stored amplitudes and settings](data/nominal.json) · [Optional radial checks](test_solver.py)

## Reproduce the basis comparison and plot

Use the generator with the settings below and output `build/collision-light/NAME.json`. Counts enumerate the radial orbitals in successive target angular momenta starting at $s$. All runs have element size 2, target taper radius 28 and radial Laguerre scale 1. The energy list defaults to 54, 54.4, 100 and 200 eV. Missing `--exchange-through` means exchange through the listed maximum. The mixed 27-orbital sensitivity replaces only $L\le14$ at three energies and retains the nominal higher waves.

| NAME | `--counts` | `--radius` | `--order` | `--lmax` | Further arguments |
| --- | --- | ---: | ---: | ---: | --- |
| three | 2,1 | 60 | 9 | 28 | |
| nine | 4,3,2 | 60 | 9 | 24 | |
| fifteen | 6,5,4 | 60 | 9 | 20 | |
| eighteen | 6,5,4,3 | 60 | 9 | 30 | |
| twentyfour | 8,7,5,4 | 60 | 9 | 30 | |
| wide18 | 6,5,4,3 | 100 | 9 | 100 | `--exchange-through 32` |
| nominal | 8,7,5,4 | 120 | 10 | 112 | `--exchange-through 32` |
| extra_g | 8,7,5,4,3 | 80 | 9 | 14 | `--energies 54.4,100,200` |

```sh
python3 -S -m quantum.electron_current.collision_light.report --archive build/collision-light/nominal.json --runs build/collision-light --out build/collision-light/regenerated
python3 -m quantum.electron_current.collision_light.figure --out build/collision-light/regenerated/collision_and_light.png
python3 -m quantum.electron_current.collision_light.digitize build/collision-light/circular.pdf build/collision-light/erratum.pdf --out build/collision-light/digitized
```

The figure uses Matplotlib. The last command uses PyMuPDF and the 2004 primary PDF and 2006 corrigendum linked above, saved under the indicated local names. The integer coordinates and plotted axes are explicit in the extraction script. [Basis and cutoff results](results/basis.csv) · [Finite resource bounds](results/bounds.csv)
