# How much of hydrogen’s binding energy follows the clock?

Two measured optical steps cover **98.4375% of the ground-state hydrogen ionization energy**. The first is 1S–2S. The second takes the same atom from 2S to 8D. Combining their solar-potential slopes gives **−0.00432 ± 0.00303** for the fractional change of this excitation energy relative to caesium per unit potential change $\Delta\Phi/c^2$. Both the constant-strength Hajduch model and GR predict zero. Under conservative adiabatic transport, the implied excess passive weight of the excitation, relative to equal caesium clock energy, is **(−6.16 ± 4.32) × 10⁻¹¹ of a hydrogen atom’s mass**. This inference uses the two observed intervals and requires no extrapolation of an atomic wavefunction to the continuum. [Earlier optical clock campaigns](../hydrogen_height/README.md) · [Work derivation and assumptions](derivation.md)

The previously constructed interaction which hides from 1S–2S, 2S–6P and the hydrogen maser would change the 2S–8D frequency. The dated measurements now constrain its contribution to the caesium-relative ionization coefficient to **−0.00460 ± 0.00320** when it accompanies a freely varying common gross energy scale. Other signed interactions can still hide. An exact example for the enlarged set of clocks and a bound for profiles of specified size are available with the calculations. [Radial responses and exact counterexample](response.py) · [Results and signed residuals](data/results.json)

## What the seventeen dates measure

Brandt et al. excited a beam of metastable hydrogen with 778 nm light, fitted the loss of surviving metastable atoms and extrapolated the atomic line center to zero laser power. Their journal article supplies 17 daily frequencies in Fig. 2b and 17 stray-field estimates from line distortions in Fig. 3. Brandt’s dissertation supplies the calendar dates, the two vacuum interventions and a second daily analysis of the laser-power dependence. The apparatus used a GPS-disciplined rubidium oscillator. The authors checked its accuracy against a local caesium-referenced signal from WWVB for 17 hours. Interpreting the measured frequencies relative to caesium throughout the campaign assumes stable transfer through that reference. [Primary paper and supplement](https://arxiv.org/abs/2111.08554) · [Dissertation, pp. 129–141](https://api.mountainscholar.org/server/api/core/bitstreams/8032c01c-e33d-4de4-906d-a0f6c015aa91/content) · [Daily data](data/brandt.csv)

| Vacuum setup and 2020 local dates | Days | Zero-field frequency offset, kHz | Measured stray field, V/m | Applied static-field correction, kHz |
| --- | ---: | ---: | ---: | ---: |
| A, July 9–24 | 7 | −15.04 ± 1.90 | 0.369 ± 0.032 | −1.92 ± 0.32 |
| B, September 30–October 2 | 2 | −14.75 ± 3.59 | 0.641 ± 0.035 | −5.45 ± 0.54 |
| C, November 2–December 3 | 8 | −11.09 ± 1.71 | 0.572 ± 0.026 | −4.43 ± 0.37 |

Frequency offsets use the paper’s common Kramida origin. The table gives statistical errors on the centers. The seasonal fit adds each field-correction uncertainty once, shared by every day in its vacuum setup. The corrected frequencies already contain the Stark corrections. The 17-point statistical mean is −13.074 ± 1.200 kHz. We recover a reduced $\chi^2$ of 1.069 from the plotted bars. The supplement reports 1.05. The plots and rounded campaign summaries set the precision of this reconstruction. [Source figures](https://arxiv.org/src/2111.08554) · [Vector extraction](extract.py)

With July as the frequency calibration, B minus A is **+0.30 ± 4.11 kHz** and C minus A is **+3.96 ± 2.61 kHz**. Both predictions are zero. Their signed prediction-minus-observation residuals are −0.30 and −3.96 kHz. The covariance from reusing July is +3.711 kHz². The joint $\chi^2$ is **2.54 for two degrees of freedom** ($p=0.28$). Using A and B to fit a free seasonal slope and withholding C gives a separate forecast residual of −3.44 ± 6.70 kHz. These two comparisons reuse the same spectra. [Executable comparison](records.py) · [Daily Earth–Sun ranges](data/earth_sun.csv)

![Daily zero-field hydrogen frequencies and four estimates of the solar response](data/seasonal.png)

| Analysis of the 17 dates | $\beta_{2S–8D}-\beta_{\rm Cs}$, one standard error |
| --- | ---: |
| Published power extrapolation and batch field corrections | −0.01823 ± 0.01272 |
| Numerical atom–light model on the same scans | −0.02011 ± 0.01563 |
| Include the within-setup daily squared-field diagnostic | −0.01757 ± 0.01274 |
| Allow an independent offset after each vacuum intervention | +0.05036 ± 0.10054 |
| Allow a linear drift across the campaign | −0.04369 ± 0.18775 |
| Allow both independent offsets and a drift | +0.17987 ± 0.30887 |

The alternative power model can move a daily center by 2.02 kHz. The thesis cubic centers and final paper’s centers agree within 0.057 kHz on all dates. Undoing just the published static-field corrections changes the slope to −0.03052. The field controls come from the same spectra. Allowing any correlation of the statistical frequency error with its own setup’s field correction raises the nominal slope’s error to at most 0.01485 when setups are independent. An additional unmodeled offset of up to 1 kHz in *each* setup could move the slope by up to 0.00974. A constant frequency offset cancels. Adding the authors’ daily reference instability independently changes the slope error to 0.01273. [Covariance and timing derivations](derivation.md) · [Published reference and Stark budget](https://arxiv.org/abs/2111.08554)

## How far the inference reaches

The measured solar-potential span is $3.058\times10^{-10}$. A known interaction shape with an extra ionization slope of +0.001 would produce a 2S–8D change of about +1.01 kHz from solar perihelion to aphelion for the earlier signed counterexample. An unrestricted drift or free vacuum offsets substantially weaken the inference. The 8D and earlier 6P observations are also consistent with one another under a short-range perturbation of a single sign. The forecast for 8D calibrated on the earlier optical lines lies 0.35–0.37 combined standard errors below the observed slope over that class. [Earlier counterexample](../hydrogen_height/derivation.md) · [Transfer identities](derivation.md)

For a common gross-scale change plus a same-sign sum of decaying exponentials with ranges up to $a_0/2$, the nominal 95% envelope for the **full ionization coefficient relative to caesium** is **[−0.01040, −0.00035]**. It uses a fixed one-third weight for the 6P slope and two-thirds for 8D when combining the upper lines. Equal weights give [−0.01056, −0.00079]. The same-scan numerical power model gives **[−0.01165, +0.00022]**. Permitting an extra offset in the earlier 6P run B gives **[−0.00943, +0.00202]**. Free 8D setup offsets give **[−0.02835, +0.04203]**. The sign of this inferred threshold response therefore depends on the calibration assumptions. The individual 6P run-B discrepancy remains 2.36 standard errors. [Earlier campaign and its preparation controls](../hydrogen_height/README.md) · [All sensitivity fits](data/results.json)

For an arbitrary signed radial interaction with $|W(r)|\le A e^{-4r/a_0}$, the three-line estimate is **−0.00332 ± 0.00662**, plus a deterministic shape error of at most **$7.975\times10^{-6}A$**. Here $A$ is in reduced Hartrees per unit $\Delta\Phi/c^2$. Adding 8D reduces the corresponding bound on this error by a factor of 30.0. Its size in nature still requires an independent bound on $A$. The six-term counterexample shifts the continuum while giving exactly zero first-order change in the three optical gaps and the Fermi hyperfine frequency. [Constructive proof and exact weights](derivation.md)

## A repeat of the same two lines in Paris and Colorado

The Paris group published direct 2S–8S and 2S–8D centroids in Table 15. We use both direct measurements from the 1996 run. The same table also lists a weighted 8D value inferred using calculated splittings. Using the direct rows preserves an independent test of the angular splitting. The error correlation of the two Paris inputs is 0.4532. The Colorado 8D measurement is the same campaign as the seasonal test. The Colorado 8S result comes from a later experiment with a compensating optical field. [Paris Table 15](https://doi.org/10.1007/s100530070043) · [CODATA input A10/A12 and correlation, Tables XI and XIII](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf) · [Colorado 8D](https://doi.org/10.1103/PhysRevLett.128.023001) · [Colorado 8S, Table I](https://arxiv.org/abs/2604.26401)

| Colorado minus Paris | Measured, kHz | Hajduch minus observed, kHz | GR minus observed, kHz |
| --- | ---: | ---: | ---: |
| 2S–8S | −10.35 ± 8.82 | +10.35 | +10.35 |
| 2S–8D | −13.30 ± 6.71 | +13.30 | +13.30 |
| Difference of the two changes, 8D minus 8S | −2.95 ± 8.53 | +2.95 | +2.95 |

The third row is derived from the first two. Both theories miss the suite’s individual 1.96-error criterion for 8D at **1.984**. The two-line joint $\chi^2$ is **4.07 for two degrees of freedom** ($p=0.13$). Varying the last printed decimal of each 8D centroid and error by half its rounding unit permits pulls from 1.950 to 2.017. The measured upper-level splitting agrees within 0.35 standard errors. Allowing the nonstatistical errors of the two Colorado measurements to be fully correlated with either sign changes its 8.53 kHz error to 8.46–8.61 kHz. The two absolute repeats provide no dated solar slope. [Four absolute centers](data/absolute_lines.csv) · [Both suite verdicts](data/results.json)

Bullis et al. released 21 daily centers for 8S, 13 for 9S and 14 for 10S. Their Figure 4 tables give frequencies and errors in measurement order within each line. They omit the calendar dates. We reproduce the three reported statistical mean errors, 1.90, 1.89 and 2.05 kHz. Our reduced $\chi^2$ around the three weighted means is 1.125, 0.876 and 1.072. The preprint caption gives 1.06, 0.94 and 1.04. The difference in these scatter statistics is unresolved. The 48 records are available for spectroscopy and repeatability checks. Dated line centers and coating settings would allow a solar-potential test on this independent campaign. A dated continuum measurement would directly address the remaining ionization contribution. [Public data release](https://zenodo.org/records/18747148) · [Source article](https://arxiv.org/abs/2604.26401) · [Normalized archive rows](data/bullis.csv) · [Existing $n=20,24$ ionization study](https://doi.org/10.1103/PhysRevLett.132.113001)

The subsequent solar study reaches the separated electron and proton through recombination photons. Two quiet-Sun scans now bracket the response of the full threshold relative to the 1S–6P clock, including the direction to which all three laboratory lines were blind. Its conditional Sun–Earth work interval and the seasonal laboratory slope have different potential baselines. [Solar data and reversible work](../hydrogen_continuum/README.md)

## Reproduction

Run from the project root. The study and simulator use the Python standard library. The source-figure extraction uses PyMuPDF and the optional plot uses Matplotlib.

```sh
study=gravity.material_universality.charged_binding.rydberg_transport
out=build/rydberg-reproduction
python3 -S -m "$study.study" --out "$out"
python3 -S -m unittest simulator.test_rydberg_transport
python3 -S -m simulator check --case hydrogen-8d-seasonal-line --json
python3 -S -m simulator check --case hydrogen-8s-8d-repetition --json
python3 -m "$study.figure" --out "$out/seasonal.png"
```

To re-extract the plotted error bars and the archive tables, download the source editions below and run the extractor. The additional ephemeris option retrieves geometric Earth–Sun ranges at local midnight, noon and the end of each logged Colorado date. Exact figure and archive SHA-256 values are checked during extraction. The absolute-centroid CSV is transcribed from the tables cited above.

```sh
mkdir -p "$out/source"
curl -fLsS https://arxiv.org/src/2111.08554v2 -o "$out/source/brandt.tar"
curl -fLsS https://api.mountainscholar.org/server/api/core/bitstreams/8032c01c-e33d-4de4-906d-a0f6c015aa91/content -o "$out/source/brandt-thesis.pdf"
curl -fLsS https://zenodo.org/api/records/18747148/files/2SnS_DATA.zip/content -o "$out/source/2SnS_DATA.zip"
python3 -m "$study.extract" --source-dir "$out/source" --out "$out" --ephemeris
```
