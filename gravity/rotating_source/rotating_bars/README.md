# What happens when both tungsten bars turn the other way?

Two counterrotating tungsten bars pull on a metre-long bending beam. Reflect the apparatus in its middle and reverse both shafts. To a good approximation gravity predicts the same motion played backward in the source angle. One can predict a measured phase for the reversed setting with just the measured phase at the first setting and a common phase reference. This comparison involves an observable at an optical detector, the surveyed source, the orientation of both shafts, their timing and the dynamics of the beam. [Brack, Fankhauser and colleagues, 2023](https://doi.org/10.1038/s42005-023-01389-5) · [ETH measurement archive](https://doi.org/10.3929/ethz-b-000618524)

At a surveyed beam distance of **296.27 mm**, the second-harmonic result was **−20.750 ± 0.053°** for CCW–CW on 15 December 2021. Using that reading alone, reversal of equal bars predicts **+20.750°** for CW–CCW on 14 December. The measured value was **+16.371 ± 0.056°**. The 4.379° residual is forecast minus observation. The surveyed mass imbalance changes the forecast by **+0.023°**. A fixed detector lag or phase convention cancels on subtraction of the co-rotating control. A direction-dependent encoder offset, mechanical forcing or changing detector response could survive. The collaboration separately flagged possible mechanical or acoustic crosstalk in the phases. [Fig. 4 workbook](data/Source_Data_Fig4.xlsx) · [Supplement, Figs. 2 and 3](https://static-content.springer.com/esm/art%3A10.1038%2Fs42005-023-01389-5/MediaObjects/42005_2023_1389_MOESM1_ESM.pdf)

## Predicting the phases from the surveyed apparatus

The material candidate uses the weak inverse-square limit integrated over the two source rods. Model them as uniform lines 0.49986 m long with masses 0.9708 and 0.9718 kg and centres separated by 0.8 m. The assumed unforced detector is a symmetric, free–free Euler–Bernoulli beam. Its first bending mode on $-0.5\le x\le0.5$ m is proportional to $\cosh(\beta x)/\cosh(\beta/2)+\cos(\beta x)/\cos(\beta/2)$, with $\beta=4.730040745$ per metre. Weight the lateral force per beam length by this mode. Integrate along a uniform rotating bar analytically, then apply Simpson quadrature along the beam and a discrete Fourier sum over the shaft angle. The sign of the harmonic uses the published shaft convention. Reflection across the detector midpoint and shaft reversal complex-conjugate the corresponding individual harmonics. The phase of their mass-weighted sum predicts the relative phase at resonance. The common mechanical phase, optical gain and $G$ cancel. Finite beam width, source cross section and detailed mounts enter the authors' 3D volume and finite-element reference. [Coordinate convention and apparatus](https://doi.org/10.1038/s42005-023-01389-5) · [Finite calculation](field.py)

Use the co-rotating records separately at the second and fourth harmonics to set phase zero. The workbook contains 29 rows. The fourth-harmonic entries labelled 2 March at 330.0 and 330.27 mm reduce the same run. Use the surveyed 330.27 mm for the reference and preserve both rows in the source file. All 24 opposite-direction rows are targets, 14 at twice and ten at four times the shaft rate. Each reported phase refers to the measured beam mode near 42.6 Hz. Both predictions have the correct sign on all 24 targets. Under the uncertainty rule below, **4 of 24** fit each prediction. Halving the integration resolution changes the finite target phases by at most 0.00121°. An independent Gauss–Legendre integration over both rods and 320 shaft angles agrees with the single-rod phase to 0.000073° at both harmonics for 296.27 and 410.27 mm. This numerical agreement tests quadrature in the line model. [Signed observations, both predictions and every allowance](results/phases.json)

| 296.27 mm, second harmonic | Finite material prediction | Published 3D reference | Measured relative phase |
| --- | ---: | ---: | ---: |
| CCW–CW | −21.316° | −21.346° | −20.750° |
| CW–CCW | +21.340° | +21.367° | +16.371° |

For each row use 1.96 times the sum of its experimental standard uncertainty, the largest uncertainty on a co-rotating phase in that harmonic and the authors' geometry prediction uncertainty. This permits adverse correlation and conservatively counts the reference uncertainty even if it is already included. Add $2\arcsin(0.01)$ in angular units for a hypothetical parasitic signal of up to 1% in both the target and its phase control. The authors' rough crosstalk scale motivates testing this allowance. It is an assumption. The largest signed-phase error in absolute value is 8.122° for the finite law and 8.124° for the 3D reference. Interpreted as an extra complex resonant force, the nominal matched reversal requires at least 3.80% in one of the two opposite runs if their common phase zero is exact. Letting both runs and the common origin carry a contaminant lowers the necessary maximum to 1.90%. These are geometric lower bounds under the single-mode hypothesis. For a perturbation of fractional magnitude $p<1$, the phasor direction changes by at most $\arcsin p$. The origin enters the reversal sum with weight two. [Scoring code and reversal calculation](records.py)

## Check the original sweeps

The released XML includes 34 runs. For each of the two reversals and their February co-rotating control use the entire measured sweep. Form the complex beam velocity $z$ from the measured amplitude and phase. A single damped mode with constant additive background has $z=B+C/(1+i u)$ for real detuning $u$. Its circle obeys $\operatorname{Re}[\bar C(z-B)]=|z-B|^2$. Two independent quadratures determine the two components of $C$. Use all the in-band mean points with equal weights, take the distant point near 44.440 Hz as $B$, and repeat with the authors' fitted background. This independent reduction avoids the rounded-frequency sensitivity of a high-Q lineshape fit. The distant tone can contain a small tail, and a background changing over the sweep adds systematic uncertainty. The widths in the original XML accompany the retained means. [Raw measurement XML](https://www.research-collection.ethz.ch/server/api/core/bitstreams/84f71215-e272-4450-8b6c-297807abc69f/content) · [Extracted sweeps](data/sweeps.csv) · [Published fit parameters and shaft jitter](data/shaft_controls.csv)

| Run | Points, including off-tone | Circle phase with measured background | With published background | Authors' fitted phase |
| --- | ---: | ---: | ---: | ---: |
| 14 Dec, CW–CCW | 23 | +51.414° | +51.067° | +50.977° |
| 15 Dec, CCW–CW | 20 | +13.070° | +13.859° | +13.856° |
| 4 Feb, CW–CW | 25 | +34.131° | +34.606° | +34.606° |
| Sum of opposite runs minus twice the control | | **−3.777°** | **−4.286°** | **−4.380°** |

Largest leave-one-point change in an individual phase is 0.088°. The in-band radial RMS residuals are 0.306, 0.287 and 0.112 nm/s. Maximum reported mean shaft jitter among these runs is 0.0194°. Jitter describes short-term variability. A fixed orientation-dependent shaft reference bias remains possible. All three reductions use the same physical runs. A force entering through the beam's resonant mode changes $C$ just as gravitation does. Fitting the nonresonant background cannot identify its origin. [Circle reconstruction and sensitivity checks](circle.py)

## How well must the chamber be isolated?

Supplementary Fig. 1 provides independently instrumented velocity amplitudes at the drive tone. The XML provides the beam sweeps. A single mechanical transfer of magnitude $g$ from chamber velocity $A$ to resonant beam velocity adds at most $gA$ to the observed phasor of modulus $V$. At the nominal amplitudes, the measured reversal requires
$$
 \arcsin(g A_+/V_+)+\arcsin(g A_-/V_-)+2\arcsin(g A_0/V_0)
 \ \ge\ 3.801^\circ .
$$
This uses the off-tone circle reduction and the +0.023° origin correction. Each scan is allowed the most favourable parasitic phase. Solve for each single channel separately using calibrated velocities in the same units. [Chamber data, including all reported standard deviations](data/Source_Data_SuppFig1.xlsx) · [All three runs and gains](results/phases.json)

| Single chamber channel | Speed on 14 Dec / 15 Dec / 4 Feb, nm/s | Minimum beam/chamber velocity gain | Using chamber means plus two reported SDs |
| --- | ---: | ---: | ---: |
| Detector lateral | 3.35 / 2.74 / 1.64 | 0.589 | 0.517 |
| Detector vertical | 1.64 / 1.39 / 0.96 | 1.112 | 0.872 |
| Transmitter lateral | 944 / 1903 / 1020 | **0.001120** | **0.001030** |

These are necessary gains if one specified channel accounts for the complete mismatch. They are conditional on the beam amplitudes and background reduction. Increasing chamber amplitudes by two reported standard deviations is a sensitivity check. Several channels can contribute together. Neither the workbook of chamber amplitudes nor the raw sweep XML identifies the complex mechanical transfer from chamber to beam. An independently driven support calibration at 42.6 Hz with the shaft phase reference would test both its magnitude and phase. A gain safely below 0.00103 for the transmitter channel alone would exclude that single-channel account over the displayed sensitivity range. [Authors' isolation measurements](https://static-content.springer.com/esm/art%3A10.1038%2Fs42005-023-01389-5/MediaObjects/42005_2023_1389_MOESM1_ESM.pdf)

## Reproduction

```sh
python3 -S -m simulator check --case rotating-bars-directional-phase --json
python3 -S -m gravity.rotating_source.rotating_bars.circle
curl -fL https://www.research-collection.ethz.ch/server/api/core/bitstreams/84f71215-e272-4450-8b6c-297807abc69f/content -o build/redirector/Source_Data.xml
python3 -S -m gravity.rotating_source.rotating_bars.extract_sweeps --xml build/redirector/Source_Data.xml --out build/redirector/eth-sweeps
```

The Fig. 4 workbook SHA-256 starts with `2db795058b2e87e8`, the chamber workbook with `de5bfa9ff35efdd4`. The extractor checks the full XML digest before selecting any data. The ETH record lists both workbooks under “In Copyright – Non-Commercial Use Permitted.” The original data carry the authors’ terms. The calculations, comparisons and extracted CSVs are project reductions. [ETH data release and attribution](https://doi.org/10.3929/ethz-b-000618524) · [ETH rights statement](https://rightsstatements.org/page/InC-NC/1.0/)
