# Can one expansion history explain both distance scales?

Nearby galaxies and the microwave background give different estimates of today's expansion rate. The local distance network gives **73.50 ± 0.81 km/s/Mpc**. The temperature, polarization and lensing data from the South Pole Telescope, ACT and Planck give **67.19 ± 0.38 km/s/Mpc** when interpreted with spatially flat ΛCDM. The signed difference, local minus early, is **+6.31 ± 0.89 km/s/Mpc**, or about 7.1 combined standard uncertainties if the two published errors are independent and Gaussian. The Local Distance Network paper used the earlier microwave value of 67.24 ± 0.35. Both comparisons use the same local data. [Local Distance Network](https://doi.org/10.1051/0004-6361/202557993) · [Final microwave analysis, equation 54](https://doi.org/10.1103/7wt3-9v2y)

At fixed low-redshift expansion shape and redshift, distance scales as the inverse of the expansion rate. Assigning the whole discrepancy to the local distances would require them to be **9.39% larger**, a shift of **+0.195 ± 0.027 magnitudes**. This gives a target for any proposed change to light propagation or the behaviour of standard candles. It is also possible to change what connects the microwave observations to today's expansion. A common change in clock units on both sides preserves their ratio.

## What survives a change of distance indicators?

DESI supplies a test based on the preferred separation of matter. Using the local-network rate and the usual microwave ruler puts all 13 central predictions below the measurements. Letting DESI determine the matter fraction and combining its scale with the local rate gives a drag ruler of **138.15 ± 1.82 Mpc**. With the alternative red-giant calibration quoted below, the usual ruler meets the same joint criterion. [Signed distance test, calibrations and early-plasma consequence](acoustic/README.md)

We ran the collaboration's public Python fit on its released data, with its shared distance and photometric calibrations. Its baseline gives χ² = 117.56 for 119 degrees of freedom after the package accounts for the covariance rank. Values below are in km/s/Mpc. The variants reuse galaxies, anchors and calibrations. [Pinned data and fit code](https://github.com/StefCas789/H0DN/tree/cc0a4b9f36e65470d514f254a3c5cffa463fbd94)

| Released fit | Expansion rate |
| --- | ---: |
| Baseline (V00) | 73.50 ± 0.81 |
| Omit Cepheids (V08) | 72.51 ± 1.30 |
| Omit red-giant-tip distances and associated branches (V09) | 73.53 ± 0.88 |
| Omit Type Ia supernovae (V13) | 73.43 ± 1.79 |
| Omit the five Hubble-flow megamasers (V15) | 73.63 ± 0.84 |

Other analyses give a different local central value. For example, the Chicago–Carnegie analysis using Hubble and Webb red-giant-tip distances reports **70.39 ± 1.22 (statistical) ± 1.33 (systematic) ± 0.70 (supernova sample)**. Some of those observations also enter the local network. The choice of calibrators and their covariance belong in any model comparison. [Freedman et al.](https://doi.org/10.3847/1538-4357/adce78)

## Five geometric distances withheld from the fit

Radio observations of water masers orbiting galactic nuclei give geometric angular-diameter distances. The archived table supplies five such galaxies in the Hubble flow and four choices of their recession velocities. The nearby geometric anchor NGC 4258 keeps its calibration role and is excluded from these five. We used the V15 expansion rate and the published microwave rate as two fixed predictions. Both use the local network's low-redshift distance shape for this comparison. [Original distances and velocity treatments](https://doi.org/10.3847/2041-8213/ab75f0) · [Input table](megamaser.dat)

| Velocity correction for the same five galaxies | Five-maser rate (km/s/Mpc) | χ² with V15 rate | χ² with microwave rate |
| --- | ---: | ---: | ---: |
| 2M++ (baseline) | 71.77 ± 2.94 | 1.86 | 4.03 |
| Group | 72.44 ± 2.96 | 1.33 | 4.50 |
| Cosmicflows-3 | 71.86 ± 2.95 | 2.57 | 4.86 |
| Mould et al. (M2000) | 76.73 ± 3.10 | 3.75 | 13.36 |

Each comparison has five degrees of freedom. On the baseline velocity treatment both predictions are compatible with these distances. On M2000 the microwave-rate residual exceeds the 95% threshold of 11.07. These are sensitivity checks on the same galaxies. The other distance indicators retain the V15 calibration. The absolute-scale discrepancy across the full network is much better resolved than the choice between the two rates on these five distances alone.

The calculation follows the archive's low-redshift angular-diameter expansion with deceleration parameter −0.55 and jerk 1. It averages each galaxy's two quoted distance errors, uses the reported velocity error and the network's 240 km/s peculiar-velocity dispersion, and propagates uncertainties in log₁₀ of the inferred rate. Each forecast has one calibration error shared across all five galaxies. The formal scores assume independent per-galaxy errors after the selected velocity correction. Coherent errors in the velocity field could change them. This is a retrospective check of the two published scales. Scoring a new Hajduch law requires fixing its scale, its distance law and its uncertainty independently and reserving fresh measurements. An early calibration must also reproduce the measured microwave peak structure. [Finite calculation and signed residuals](masers.py) · [Released velocity and error conventions](https://github.com/StefCas789/H0DN/blob/cc0a4b9f36e65470d514f254a3c5cffa463fbd94/h0_constrainer/h0_constrainer/data_loader.py)

Run `python3 -S -m cosmology.expansion_rate.masers` from the project root. The input is the released `data/megamaser.dat` at revision `cc0a4b9`, SHA-256 `295ec37e82a7ed850ead33a8d920ea40c5ba02d109071b4c2becc11c04108223`. To reproduce the network fits, use the collaboration's `config.ini` and `variants.ini` in its `h0_constrainer/configs` directory. For the optional H- and J-band variants on a case-sensitive filesystem, the loader needs lowercase aliases pointing to the four supplied uppercase-band filenames. The full 43-configuration replay used the pinned NumPy, SciPy and pandas requirements and single-thread OpenBLAS with the Nehalem kernel on x86. This also resolved a numerical convergence failure in the optional J-band variant on the default kernel. [Collaboration's reproduction instructions](https://github.com/StefCas789/H0DN/blob/cc0a4b9f36e65470d514f254a3c5cffa463fbd94/h0_constrainer/README.md)
