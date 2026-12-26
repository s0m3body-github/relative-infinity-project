# How short would the cosmic sound ruler have to be?

Sound travelled through the hot early universe until ordinary matter decoupled from the light. The distance that sound travelled left a preferred separation in the distribution of matter. DESI measures how large this separation looks across the sky and along the line of sight. Candles can fade without moving that pattern. This gives us a second way to test an explanation of the discrepancy in the local expansion rate. [DESI DR2 measurements](https://doi.org/10.1103/tr6y-kpc6) · [Local distance network and independent maser checks](../README.md)

**Changing only today's expansion rate fails.** With the local-network rate and the usual microwave-calibrated sound ruler, all 13 predicted distances in units of that ruler fall below the DESI measurements. The joint squared residual is **58.41** against the specified 95% threshold of **22.36**. Using the microwave rate gives **20.56**. Hajduch supplies the finite light-path construction in this trial. The trial borrows its expansion history and its early ruler. An independent law that produces both scales remains open. [Protocol set before retrieving the distance vector](protocol.md) · [Signed calculations](records.py)

![DESI distances relative to the microwave prediction. All 13 measurements lie above the prediction using the higher local-network rate and the same early ruler.](desi-distances.png)

The plotted bars show each survey reading's own one-standard-error interval. The test uses the full survey covariance and adds the correlated calibration error once. It treats the local, microwave and DESI likelihoods as independent across experiments. DESI's radial and transverse measurements at the same redshift can be substantially correlated. The plot uses the microwave prediction as its denominator. [Survey vector and covariance](https://github.com/CobayaSampler/bao_data/tree/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2)

## A test the models have yet to see

All the DESI distances discussed here are development evidence. [Acoustic transfer v1](reservation.md) reserves two bins from the first qualifying independent future release. **Pending.** No new survey outcome has been opened. [The example](reserved-example.json) uses invented data equal to one of the forecasts to test the score. It offers no evidence for that forecast.

The [scorer](reservation.py) separates prediction from opening. The [tests](test_reservation.py) use temporary ledgers. An independent custodian must verify eligibility, document exclusions, check shared calibrations and aliases, and keep the original deposit and opening record. The local ledger can prevent accidental reuse within one checkout. A fresh checkout or a false attestation defeats that protection.

For an eligible release, supply only the fields in `example.design` of the synthetic file, with the actual group identifier, source list, two ordered redshifts and four verified attestations. From the project root the preparation command is

```sh
mkdir -p build
python3 -S -m cosmology.expansion_rate.acoustic.reservation prepare metadata.json > build/deposit.json
sha256sum build/deposit.json
```

Publish the deposit, revision, digest and eligibility record before requesting values. At the single authorized opening, the measurement file must repeat `design` and `order` exactly and add `values` (four entries) and `covariance` (the full survey matrix in that order). Use the digest fixed at deposit.

```sh
python3 -S -m cosmology.expansion_rate.acoustic.reservation open build/deposit.json "$DEPOSIT_SHA256" measurements.json
```

The opening consumes the group before reading the outcomes. Preserve `build/acoustic-transfer.v1/opening.jsonl` even on failure. Never reopen the group to validate a revised law.

## What the galaxies require

| How the ruler is inferred | Comoving drag ruler |
| --- | ---: |
| Microwave observations alone, interpreted with flat ΛCDM | 147.00 ± 0.24 Mpc |
| DESI and the local-network rate, with the matter fraction fitted by DESI | **138.15 ± 1.82 Mpc** |
| DESI and the local-network rate, with the microwave matter fraction supplied | 136.06 ± 1.64 Mpc |
| Ruler that would reproduce every central microwave distance exactly at the local-network rate | 134.38 ± 1.76 Mpc |

With the matter fraction free, we recover **0.29746 ± 0.00862** and **h r_d = 101.540 ± 0.736 Mpc**, where h is the expansion rate in units of 100 km/s/Mpc. DESI reports 0.2975 ± 0.0086 and 101.54 ± 0.73 Mpc. The fit has χ² = 10.27 for 11 degrees of freedom. Dividing by the independently calibrated h = 0.7350 gives the 138.15 Mpc target. This inference uses no microwave calibration and assumes the flat matter-plus-Λ shape. The ruler moves to 136.06 Mpc when the shape is fixed at the microwave mean. Its uncertainty then contains 0.38 Mpc from DESI, 0.56 from the matter fraction and 1.50 from the local rate, combined in quadrature. These estimates reuse DESI and the local calibration. [DESI equation 17](https://arxiv.org/html/2503.14738v2) · [Reconstruction and sensitivity checks](sensitivity.py)

The local calibration matters. The Chicago–Carnegie tip-of-the-red-giant-branch result of 70.39 km/s/Mpc, with its three published errors combined in quadrature, gives **χ² = 15.39** with the same microwave ruler and shape. This alternative uses some of the same galaxies as the local network. The acoustic data disfavor the particular combination of a high, tightly calibrated rate and the usual ruler. They leave room both for changes in the distance calibration and for a different early history. [Freedman et al.](https://doi.org/10.3847/1538-4357/adce78)

## The finite light path and its uncertainty

In the flat homogeneous trial, let E²(z) = 1 + Ωₘ[(1+z)³−1]. Each redshift cell of width Δz contributes c Δz/[H₀ E(z_mid)] of transverse comoving distance. The radial distance is c/[H₀ E(z)]. Divide both by the drag ruler r_d. The volume-averaged entry obeys D_V³ = z D_M² D_H. All three distances depend on the absolute scale through **H₀ r_d** at every subdivision. Changing H₀ and shrinking r_d in inverse proportion preserves every reading at fixed shape, including the small residuals of the reference. This accounts for the 134.38 Mpc row above. Fitting the actual DESI distances gives the two different values above it. Using the released Gaussian distances assumes DESI’s extraction and redshift mapping apply to the trial. A law changing that mapping or the shape of the acoustic feature would require a new survey likelihood. The model describes post-drag light propagation. Computing the physical distance travelled by early sound requires additional material and expansion laws. [Finite distance calculation](distances.py)

For each microwave parameter the full-precision input comes from the corrected SPT+ACT+Planck microwave-only posterior. Its means and standard deviations are H₀ = 67.18653 ± 0.38151 km/s/Mpc, Ωₘ = 0.317547 ± 0.005546 and r_d = 147.00370 ± 0.23869 Mpc. The reference keeps their complete 3-by-3 covariance. The finite trial replaces the rate with 73.50 ± 0.81 from the local distance network and keeps the microwave covariance between shape and ruler. The implied late physics is a testable choice. Both forecasts were fixed without DESI measurements. [Final microwave analysis](https://journals.aps.org/prd/abstract/10.1103/7wt3-9v2y) · [Released parameter summaries](cmb_spa/CLASS_MargeStats) · [Local distance network](https://doi.org/10.1051/0004-6361/202557993)

The primary statistic uses the signed prediction minus data vector and the covariance C_DESI + J C_cal Jᵀ, where J is the derivative of the 13 predictions with respect to the three inputs. Propagating all **11,580** retained microwave samples through an independent 24-node integration gives squared residuals **58.21 and 20.61**. This check uses posterior prediction means and covariances, and integrates an independent positive local rate with the reported mean and variance. A separate nonlinear fit that penalizes shifts in the external calibration gives **52.59 and 20.90**. Including an explicit radiation fraction of 0.0001 at fixed H₀ and Ωₘ gives **52.86 and 20.73** in that fit. The largest distance shift over this radiation range is **0.050%**. All results retain the two primary verdicts. The 95% reference is a Gaussian, dimension-13 test. A global goodness-of-fit score and a parameter-specific tension statistic address different questions. [Checks and assumptions](sensitivity.py) · [DESI parameter comparison, equations 17–19](https://arxiv.org/html/2503.14738v2)

At 1,024 redshift cells the widest exact nominal enclosure is 0.000206 in distance/ruler. For f = 1/E, write x = 1+z. The two opposite-signed terms of f″ are (27/4)Ωₘ²x⁴/E⁵ and −3Ωₘx/E³. Since E² ≥ Ωₘx³ and E ≥ 1, their absolute values are bounded by 27/4 and 3. The composite midpoint error of the integral is at most 27z³/(96N²). Integer square-root rounding encloses each term and integer bisection encloses the volume-average cube root. The difference between two midpoint solves is at most the sum of their error bounds. The midpoint term shrinks as 1/N². It controls distance integration at the supplied decimal parameters. Calibration, measurement and model errors enter separately. [Exact calculation](distances.py) · [Analytic checks](../../../simulator/test_acoustic_distances.py)

## Why passive losses have the wrong sign

For identical candles, take each photon's energy and the photon arrival rate to be redshifted by the measured factor 1+z. Keep the angular geometry and inverse-square dilution fixed. If a fraction P of the beam arrives, the flux is P L/(4π D_L²). A nearby independently ranged calibrator then yields an inferred luminosity P_cal L. Applied to the more distant flux this gives D_inferred/D_geometric = √(P_cal/P_flow). At fixed redshift and expansion shape the inferred rate ratio is √(P_flow/P_cal).

To turn 67.19 into 73.50 through this effect alone requires **P_flow/P_cal = 1.19665 ± 0.02965**. A homogeneous sequence of extra passive contacts multiplies the nearer transmission by factors in [0,1] and can only reduce it. The wrong sign holds for every finite number of contacts. Actual anchor and distant sightlines can have different dust columns, selection or focusing. For example, transmissions of 1/2 for the calibrator and 3/4 for the flow beam reverse the sign. A change in intrinsic candle luminosity would also change this inference. The local network also reports a high rate when Type Ia supernovae are omitted. [Transmission counterexample](../../../simulator/test_acoustic_distances.py) · [Distance-indicator variants](../README.md)

## A second reading for an early-plasma law

The follow-up study calibrates an early electron mass with the drag ruler, recomputes ionization and both physical endpoints, then predicts 50 SPT polarization bands. Its finite dipole collision reproduces the shear coefficient 16/15 exactly. The mass trial and a conventional WMAP calibration both pass. COBE/FIRAS rules out returning all the corresponding rest energy to microwave photons through thermal Compton scattering at z = 50. [Polarization and competing material laws](recombination/README.md) · [Energy budget](recombination/energy.md)

**Can one finite update predict both the distance sound travelled and the distance photons diffused?** In each early interval let Δη be conformal duration, c_s its sound speed and K the growth of squared photon diffusion length per unit conformal duration. With independent diffusive increments, sound travel adds as Σ c_s Δη and squared diffusion length adds as Σ K Δη. At last scattering the ratio of diffusion length to sound travel sets a ratio of angular scales in the same microwave sky. The sound ruler used by DESI ends at baryon drag, a distinct epoch. [Origin of the damping-scale test](https://doi.org/10.1103/PhysRevD.87.083008)

Shortening every duration by a factor k with both endpoints, the sound speeds and the opacity history as functions of scale factor held fixed multiplies both acoustic lengths by k and the diffusion length by √k. Taking 138.15/147.00 as an illustrative k therefore increases the angular damping-to-sound ratio by **3.15%**. Shortening the photon mean free path by k as well, at fixed baryon loading, restores the original ratio in these finite sums. Both choices give the same acoustic ruler. The parameter k here is inferred from the discrepancy. A physical Hajduch law would have to derive the time and scattering changes, the visibility history and drag epoch, then predict the microwave temperature and polarization spectra with its inputs fixed. The known scaling between free-fall and scattering rates and primordial abundance constraints give independent controls for that calculation. The microwave spectra used for calibration here must be accounted for if reused. [Finite counterexample](plasma.py) · [Cyr-Racine, Ge and Knox](https://doi.org/10.1103/PhysRevLett.128.201301)

## Data and reproduction

From the project root, run `python3 -S -m cosmology.expansion_rate.acoustic.records`. The output gives all 13 predictions, measurements, survey errors, signed residuals and verdicts, followed by the diagnostic scale fits and finite integration bounds. This calculation uses Python’s standard library.

The two unedited DESI likelihood files come from revision `bb0c1c9009dc76d1391300e169e8df38fd1096db` of the data repository. Their SHA-256 digests are `9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585` for the mean and `252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509` for the covariance. The final two entries are radial followed by transverse. [DESI public release](https://data.desi.lbl.gov/doc/papers/dr2/) · [Pinned likelihood files](https://github.com/CobayaSampler/bao_data/tree/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2)

The three unedited microwave summaries come from `LCDM/S1920lite_MPP_PACT_PR4lens_actdr6lens_No_OLE/` inside NASA LAMBDA's corrected `CMB_SPA_DESI_Fixed.zip`. For the optional nonlinear check, extract that directory and run `python3 -m cosmology.expansion_rate.acoustic.sensitivity PATH_TO_DIRECTORY` with NumPy and SciPy. Dropping the nearest integer to 30% of each of the eight chains' rows and applying multiplicity weights reproduces the supplied mean and population covariance. For the figure, run `python3 -m cosmology.expansion_rate.acoustic.plot build/desi-distances.png` with Matplotlib. [Microwave data release](https://lambda.gsfc.nasa.gov/product/spt/spt3g_d1_bandp_liklyhood_info.html) · [Corrected archive](https://lambda.gsfc.nasa.gov/data/suborbital/SPT/spt_3g_d1/CMB_SPA_DESI_Fixed.zip)
