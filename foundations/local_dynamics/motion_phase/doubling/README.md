# What a second pulse duration can predict

Imaging traps individually reveals differences that averaging their populations hides. In a 23-site rubidium record, the spatial variance measured at the first duration lowers two doubled-pulse forecasts by **0.302 and 0.189** in detected loss fraction. The late readings were withheld. After an early readout calibration, both forecasts are consistent with the measured late mean on the stated error criterion. A constant loss of 0.5 predicts the broader late record at comparable accuracy. The experiment establishes the importance of resolving the sites more strongly than it distinguishes the time dependence of the remaining signal. [Camera and calibration archive](https://doi.org/10.6084/m9.figshare.23828004)

A diamond spin experiment measures bright and dark references alongside every pulse. Across 25 exact doubles, the late transition fractions span 0.153 to 0.966. A single measured population predicts them poorly. Keeping the electron's two exit paths and the nitrogen orientation restores most of the time dependence. A real five-variable description per orientation gives a finite prediction with a remaining discrepancy at photon-counting precision. [Referenced diamond returns](../diamond/README.md)

## Exactly what closes

Let X be the probability for an initially prepared atom to change state under one resonant square pulse. At twice the duration the probability is 4X(1−X). For a stable distribution of pulse strengths observed with the same weights, two numbers, E[X] and E[X²], give the ensemble result exactly. Both can in principle be measured before the doubled pulse. If a trap still contains unresolved variation between preparations, measuring its average X removes only the variation **between** traps. The prediction using the trap means exceeds the true resonant prediction by four times the mean within-trap variance. With finite shots, the observed discrepancy also includes estimation error.

The upper bound survives a wider class of pulses. Remove the overall phase of the two-state evolution and write its first column as (a,b), so the second column is (−b*,a*). The transition amplitude after applying exactly the same evolution twice is b(a+a*). With X=|b|²,

    P₂ = 4 X (1−X) − 4 X (Im a)².

After averaging, the deficit from 4 E[X] × (1−E[X]) is four times **Var(X) + E[X (Im a)²]**. The second term vanishes for a resonant rotation around an equatorial axis. Detuning can make it nonzero even at one perfectly resolved site. The bound assumes repetition of the same unitary within a realization, the same initial state and ensemble sampling, and a calibrated population readout. Neither a changed pulse axis in the second half nor state-selective loss is covered by that identity. Both the finite model and ordinary two-state quantum dynamics share it. [Exact rational example](../../../../simulator/test_pulse_doubling.py)

## Camera shots at 23 resolved traps

Kim et al. isolated atoms at least 17 µm apart for their Rabi calibration. They used a before image to identify occupied traps and an after image to detect recapture. An absent atom can be excited or lost for another reason. The article describes 25 calibration sites. The released MATLAB array has **23** site coordinates, **21** durations and **26** sweeps. We used all released sites with equal weights, including those with fewer loaded repetitions. We reproduced every one of the 23 × 1,095 fluorescence values from the native TIFF using the supplied coordinates and a 5 × 5 mean. The published thresholds reproduce all 25,116 binary site readings in the 1,092 paired frames, as well as every published loading count and recapture fraction. Three trailing frames lie outside the released shot tensor. [Paper, Fig. 4 and technical validation](https://doi.org/10.1038/s41597-024-02926-9) · [Raw camera frames](https://doi.org/10.25452/figshare.plus.24540988) · [Processed records](https://doi.org/10.6084/m9.figshare.23828004)

At each site, k losses in n initially loaded shots estimate the first moment by k/n and its square by k(k−1)/[n(n−1)]. The latter counts two **different** repetitions. The resolved doubling forecast with unit readout is the equally weighted mean of 4k(n−k)/[n(n−1)]. For the pooled control, each pair of sites also uses different repetitions in its product. This allows correlations between sites on the same exposure. These estimates assume independent sweeps with stable per-site probabilities conditional on loading. We estimate statistical errors by deleting one entire sweep at a time across every site, duration and fitted calibration. Slow drift across sweeps could add uncertainty. [Shot masks](kim.csv) · [Moment calculation and sweep jackknife](shots.py)

The durations in the file are irregular. For each target later than 1 µs we identified the earlier reading nearest half its duration, using times alone. No pair is an exact doubling. Two target times fall within 5 ns of one. The independently estimated between-site variances on the raw loss scale are **0.0755 ± 0.0199** and **0.0472 ± 0.0153**. The displayed uncertainties here and below are one sweep-jackknife standard error unless indicated.

| First duration (µs) | Measured target duration (µs) | Measured loss | Unit readout, pooled | Unit readout, resolved | Resolved with one early calibration pair |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.640287 | 1.278161 | 0.5180 | 0.9996 | 0.6978 | 0.5502 |
| 0.935250 | 1.866794 | 0.5907 | 0.9631 | 0.7741 | 0.6629 |

The primary criterion compares the mean signed residual to 1.96 sweep-jackknife standard errors plus the mean timing allowance. For an assumed maximum local Rabi frequency of 2 MHz, |dp/dt| ≤ π × 2 per µs. The reported row-average frequencies span 0.856–1.41 MHz. Their range motivates this sensitivity and cannot certify a cap on each realization. The two nominal timing allowances are 0.0152 and 0.0233. Under unit readout the mean signed residual is **+0.1816 ± 0.0565**, which exceeds the criterion. Using the directly measured zero-pulse loss of 0.0282 alone gives +0.1658 ± 0.0605. [Paired measurement fixture](fixture.py) · [Published row frequencies, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10805775/)

### Calibration without late measurements

Let recorded loss be y = a + gX. The zero-pulse control estimates a. With one common effective contrast g, the doubled loss is

    E[y₂] = 4 E[y] − 3a − (4/g) E[(y−a)²].

The released scan has exactly one qualifying pair within its earlier half, 0.321033 and 0.640287 µs, a mismatch of 1.78 ns. The two earlier moments and that pair's second reading determine g. The inferred upper readout a+g is **0.8955 ± 0.0203**. Both later target populations remain outside this calculation. The 0.640287 µs reading also supplies the first moments for one later forecast. Resampling includes this reuse. At the assumed 2 MHz cap and a physical gain at most one, the early timing mismatch alone can shift the ideal second loss by at most 0.0112. Allowing that shift in the calibration equation gives upper endpoints 0.8915–0.8995 at the central shot counts. The statistical errors condition on the nominal times. The resulting late mean residual is **+0.0522 ± 0.0779** with a mean late timing allowance of 0.0167. The test passes its signed-mean criterion. The effective contrast can absorb within-site dynamics as well as detection loss.

A second early calibration interpolates the early moment coefficients to four observed durations, 0.5466, 0.6403, 0.7463 and 0.8609 µs, and fits one inverse gain by unweighted least squares. No late point sets the fit or its weights. Its upper readout is **0.8817 ± 0.0161**. The authors independently measured a Rydberg lifetime of 49 ± 18 µs and inferred about 12% missed excited atoms for their **6.5 µs trap-off sequence**. Transferring the resulting upper readout of 0.88 to the Rabi scan gives close-pair RMS 0.0405. The reported missed-atom range corresponds to upper readouts 0.82–0.91. Using its endpoints gives mean residuals of −0.0485 and +0.0696. Equality of the detection conditions in the two sequences remains an assumption. [Early calibration and controls](early.py) · [Published lifetime and timing](https://doi.org/10.1038/s41597-024-02926-9)

| Readout and spatial assumption | Closest two targets, RMS loss | Nine late targets, RMS loss |
| --- | ---: | ---: |
| Unit readout, pooled | 0.431 | 0.371 |
| Unit readout, resolved | 0.182 | 0.186 |
| One early calibration pair, resolved | 0.0559 | 0.0654 |
| Four early calibration readings, resolved | 0.0421 | 0.0601 |
| Four early calibration readings, pooled with its own gain | 0.307 | 0.260 |
| Fixed loss of 0.5 | 0.0654 | 0.0542 |

For the nine-target column we interpolate earlier **forecasts** to the actual late observation times. The 2 µs observation lies beyond their range. The full report preserves it with its nearest-duration prediction. Conditional on the frequency cap, the bound for linearly interpolating the ideal probability on [L,R] is π² fmax² (T−L)(R−T), multiplied by the readout gain. At unit gain this bound ranges from 0.018 to 0.504 across the nine targets. The two closest targets accordingly carry the clean timing test. The four-reading fit’s late RMS difference from 0.5 is **+0.0059 ± 0.0290** on the nine targets. Its improvement over pooling with its own early gain is **0.199 ± 0.017**. These controls answer different questions about the measured time dependence and the effect of spatial averaging.

![Camera losses at nine late durations and cross-run forecasts when either of two atoms is driven](forecasts.png)

The camera panel uses the four-reading early calibration and shows sweep-jackknife measurement errors. The two right panels show all available exact positive pairs. Their measured-mean error bars assume independent site errors. The lines connect discrete forecasts.

## When only one of two atoms is driven

Li et al. published survival for **both** atoms in each of two runs. One Rydberg beam drives either atom 5 or atom 6. The initially occupied neighbor supplies a measured idle-site control. We convert survival to loss before taking the equal-site mean. Both runs provide a 0 µs control and go to 2.4 µs. The simultaneous blockade experiment describes a different two-atom interaction and has its own worksheet. [Li et al., Fig. 5b–d](https://doi.org/10.1038/s41467-025-64738-8) · [Source workbook](https://doi.org/10.6084/m9.figshare.28193546)

For each drive direction, the six exact pairs with targets beyond 1.2 µs were held out. With unit readout, resolving the sites lowers RMS from 0.306 to 0.204 for drive 5 and from 0.405 to 0.215 for drive 6. The forecasts still run high. Even giving every site twice its plotted error allowance in the most favorable direction leaves 3/6 and 4/6 late means below the site prediction interval. Using each site's own zero-pulse offset and unit upper endpoint gives resolved RMS 0.156 and 0.157. Single-shot joint counts and per-time covariance are unavailable for these records. [Original readings](li.csv) · [Site forecasts and interval checks](analysis.py)

This geometry permits a simpler variable. If a known fraction α of the equally weighted sites participates with a common local excitation X and the rest remain idle, m=αX and the doubled mean is **4m(1−m/α)**. For one driven atom out of two, α=1/2 by design. With baseline loss a and active-site contrast g, the measured mean minus a is αgX. Only the product αg enters the forecast. This reduction requires negligible spectator excitation and a repeatable active-site rotation. For two generally driven sites these measurements supply no fixed participating fraction.

We estimated both endpoints using only the zero pulse and five early pairs from one drive direction. Then we used the other run’s first-duration means and transferred both calibration values without refitting. Training on drive 5 yields an effective active-site contrast of 0.784. Training on drive 6 gives 0.808. The mean signed residuals on the six late targets are +0.053 and +0.054 for target drives 5 and 6 respectively. A random active-site phase gives a constant benchmark a+αg/2, fixed entirely by the training run.

| Target run | Late transfer RMS | Late random-phase RMS | All 11 exact pairs, transfer RMS | All 11, random-phase RMS |
| --- | ---: | ---: | ---: | ---: |
| Drive atom 5 | 0.100 | 0.102 | 0.092 | 0.113 |
| Drive atom 6 | 0.068 | 0.089 | 0.061 | 0.116 |

The all-pair check includes earlier high-contrast oscillations and reuses several durations as inputs and targets in different pairs. Each target-run calibration comes exclusively from the opposite run. For drive 6 the all-pair RMS advantage over the random-phase reading is **0.0555** with a linearized standard error of **0.0188** assuming independent site and time readings. Allowing arbitrary correlations between the two site readings at each duration raises that error bound to **0.0243**. The corresponding drive-5 advantage is **0.0209** with errors 0.0182 and 0.0248. Common systematic changes between durations remain unmeasured. The cross-run agreement is strongest on one drive direction. [Propagation through reused readings](switch_errors.py)

## Independent arrays under a common drive

Schreiber’s rubidium-85 thesis retains the plotted observation markers and asymmetric error bars at every site. We extracted 3,190 readings from four scans. The 5 × 5 arrays use two intermediate-state detunings, −8 and −17 GHz, and were measured four months apart. The nine-site arrays compare local and global driving at −38 GHz. These detunings refer to the intermediate optical level. The doubled-pulse law concerns the effective two-photon resonance. For each scan all nominal pairs with first duration in (Tmax/4,Tmax/2] and an actual doubled-duration reading were used. The pulse times are read from the plotted grid. The fitted frequencies, titles and oscillation curves set no forecast. [Schreiber thesis, Figs. 5.2–5.6](https://www.iap.tu-darmstadt.de/media/iap_apq/doctoral_theses/Schreiber_Tobias_Dissertation_compressed.pdf#page=82) · [Readings by physical site](schreiber.csv)

| Array | Sites | Late pairs | Unit pooled RMS | Unit resolved RMS | Resolved RMS after early calibration | Constant 0.5 RMS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Global −8 GHz | 25 | 14 | 0.234 | 0.176 | 0.185 | 0.170 |
| Global −17 GHz | 25 | 10 | 0.465 | 0.283 | 0.181 | 0.035 |
| Local −38 GHz | 9 | 6 | 0.425 | 0.325 | 0.161 | 0.063 |
| Global −38 GHz | 9 | 15 | 0.325 | 0.287 | 0.163 | 0.129 |

The early calibration uses the scan’s measured zero-pulse mean and all exact pairs with targets in the first half, fitting one inverse gain per scan. In the −8 GHz run the fit gives an upper readout of **1.031**, outside the physical probability range. The other three give 0.933, 0.898 and 0.917. A separate sensitivity uses the author's approximate 8% baseline loss and 2% detection error as common endpoints 0.08 and 0.98. Its four RMS errors are 0.161, 0.243, 0.271 and 0.255. The plotted probabilities come from reduced data. We did not infer shot numbers or subtract a binomial noise variance for these arrays. The one-site-frequency forecasts lose accuracy as damping accumulates, and the half-population forecast beats the early-calibrated result on every late array. This limits what the cross-apparatus evidence supports. [Readout control, thesis Fig. 3.15](https://www.iap.tu-darmstadt.de/media/iap_apq/doctoral_theses/Schreiber_Tobias_Dissertation_compressed.pdf#page=43)

## Original microwave traces

Thiele et al. reported nine-trap average survival at 4 µs intervals. There are 63 exact pairs per transition with t=252,…,500 µs and 2t=504,…,1000 µs. We checked the one-sided upper envelope from the first population alone. With unit detection and excitation taken as one minus survival, 18 π and 19 σ− central pairs exceed the envelope. Using each reading's ±1.96 plotted-error interval leaves 2 π and 6 σ− excesses. Allowing simultaneous intervals for the 252 individual readings using a Bonferroni normal approximation leaves **zero**. The latter result also holds with the independently motivated approximate 17% loss allowance and when using the paper’s full-trace fitted endpoints as a sensitivity. The table counts a physically empty readout interval separately from an exceeded bound. None of these averaged traces measures the first-duration variance independently. [Archived trace](../polarization/traces.csv) · [Thiele et al., supplement](https://arxiv.org/pdf/1807.03619)

## Reproduction and data provenance

The small bundled CSVs suffice to replay every comparison. The camera CSV uses one bit per site in the order of the MATLAB file. A set bit indicates a detected atom. The Li and Schreiber CSVs give measured fractions with lower and upper error-bar lengths. The original source documents the detection procedure for each apparatus. Kim et al. and Li et al. released their archives under CC BY 4.0. The CSVs are derived from those archives and from the measurements in Schreiber’s thesis. [Kim archive](https://doi.org/10.6084/m9.figshare.23828004) · [Li archive](https://doi.org/10.6084/m9.figshare.28193546) · [License](https://creativecommons.org/licenses/by/4.0/)

Run from the project root. The camera summary and early fit require NumPy. The optional plot uses Matplotlib. The first simulator command reproduces the gap and exits 1. The transfer case reuses the same two target readings.

```sh
python3 -S -m foundations.local_dynamics.motion_phase.doubling.analysis
python3 -m foundations.local_dynamics.motion_phase.doubling.shots
python3 -m foundations.local_dynamics.motion_phase.doubling.early
python3 -S -m foundations.local_dynamics.motion_phase.doubling.switch_errors
python3 -m foundations.local_dynamics.motion_phase.doubling.figure
python3 -S -m unittest simulator.test_pulse_doubling
python3 -S -m simulator check --case rubidium-doubled-pulse --table
python3 -S -m simulator check --case rubidium-doubled-pulse-transfer --table
```

To rebuild the three CSVs, use SciPy and Pillow for the camera, openpyxl for the workbook, and PyMuPDF for the thesis. The extractor verifies the source hash for each input and compares the camera values against the authors' fluorescence if the TIFF is supplied. The authors’ MATLAB processing code specifies the 5 × 5 pixel windows and the before/after indexing. [Extraction](extract.py) · [Authors’ processing code](https://doi.org/10.6084/m9.figshare.23911368)

```sh
mkdir -p build/pulse-doubling
cd build/pulse-doubling
curl -fL https://ndownloader.figshare.com/files/42976309 -o RabiFrequencyCalibration.mat
curl -fL https://ndownloader.figshare.com/files/43118968 -o RabiFrequencyCalibration.tif
curl -fL https://ndownloader.figshare.com/files/56322875 -o Figure5_data.xlsx
curl -fL https://www.iap.tu-darmstadt.de/media/iap_apq/doctoral_theses/Schreiber_Tobias_Dissertation_compressed.pdf -o schreiber.pdf
cd ../..
python3 -m foundations.local_dynamics.motion_phase.doubling.extract kim build/pulse-doubling/RabiFrequencyCalibration.mat --camera build/pulse-doubling/RabiFrequencyCalibration.tif --out build/pulse-doubling/kim.csv
python3 -m foundations.local_dynamics.motion_phase.doubling.extract li build/pulse-doubling/Figure5_data.xlsx --out build/pulse-doubling/li.csv
python3 -m foundations.local_dynamics.motion_phase.doubling.extract schreiber build/pulse-doubling/schreiber.pdf --out build/pulse-doubling/schreiber.csv
```
