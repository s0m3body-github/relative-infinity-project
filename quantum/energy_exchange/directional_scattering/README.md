# What electrical contacts can emit and detect

Two independent superconducting circuits probe the electrical contacts used as a model for matter in the collapse study. The law adds the field amplitudes at the electrodes of a transition before computing a detection probability. In a **passive** device, calibrating the coupling on 15 spectroscopic splittings predicts 87 relaxation rates with an RMS error of **0.04584 µs⁻¹**. A constant decay rate gives 0.34946 µs⁻¹ even when chosen on those same 87 values. In a separate **driven** device, coherent addition and repeated scattering predict the change in output power as the relative drive phase is varied. The published waveguide-QED calculation gives a slightly smaller error on the selected frequency slice. These experiments test emission into a microwave line. The spacings, mode signs and linewidths of matter coupled to a proposed gravitational vacuum remain unknown. [Kannan et al., Nature 2020](https://arxiv.org/abs/1912.12233) · [Redchenko et al., Nature Communications 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10209079/) · [Application to the collapse calculation](../../../gravity/spherical_collapse/material_mirror/README.md)

![Measured passive decay and directional Stokes scattering compared with their predictions](results/circuit_tests.png)

## One passive qubit with two contacts

Kannan et al. coupled a superconducting qubit to a transmission line at two separated positions. They prepared an excitation, switched off the drive and measured the decay of its excited population. Device A has a dark-frequency lifetime of $T_1=31.5$ µs at $f_0=4.645$ GHz. This rate and frequency set the floor and phase origin. On a separate spectroscopic sweep of two qubits on the device, the splitting of the hybridized lines measures the interaction strength. We read all 89 decay markers in Fig. 2b and 15 interaction markers and their vertical bars in Fig. 3a from the dated vector PDF. The figure-level precision and missing per-point errors limit the statistical interpretation. [Paper, Figs. 2 and 3](https://arxiv.org/pdf/1912.12233v3) · [Calibrated marker coordinates](data/kannan_markers.csv)

Write $\phi=\pi f/(2f_0)$. For the interleaved contacts of the two excited circuits, the three nearest separation paths and the one three-spacing path give

$$g(f)/(2\pi)=a(f/f_0)^2[3\sin\phi+\sin(3\phi)]/2,\qquad a=\gamma_0/(2\pi).$$

The 15 measured interaction strengths give $a=2.05636$ MHz by unweighted projection. The authors report about 2 MHz. We transfer that scale to the single-qubit relaxation experiment. For the two contacts of this qubit the predicted rate is

$$\Gamma_1(f)=T_1^{-1}+2\pi a(f/f_0)^2\left|1+\exp(2i\phi)\right|^2.$$

The local calculation forms the complex amplitude from a finite rational rotation. The independent conventional calculation uses the paper's $2[1+\cos(2\phi)]$ power law with the same inputs. Excluding two points within 10 MHz of the dark calibration leaves 87 decay rates. The mean signed residual (prediction minus measured) is **+0.00747 µs⁻¹** for both. The largest numerical difference between the two predictions is $2.44\times10^{-11}$ µs⁻¹. Their agreement follows from the same spatial interference law. It provides no independent evidence for a gravitational effect. [Signed residuals and model differences](results/passive_measurement.json) · [Extraction and prediction](passive.py)

Weighting the 15 splittings by the inverse square of their plotted half-error heights gives $a=2.11570$ MHz and a decay RMS error of 0.05425 µs⁻¹. A second ambiguity affects the intrinsic floor. The text quotes $\gamma_{\rm nr}/(2\pi)\simeq0.03$ MHz. A literal conversion gives 0.18850 µs⁻¹, while the directly measured 31.5 µs lifetime implies 0.03175 µs⁻¹. Using the literal value raises the primary RMS error to 0.17033 µs⁻¹. We use the measured lifetime. The covariance of the two scans and individual decay-rate errors are unavailable. [Four calibration choices](results/passive_sensitivity.json)

## Two modulated qubits and four measured microwave ports

Redchenko et al. placed two qubits 5 mm apart, a quarter wavelength at their nominal 6.129 GHz working point. They modulated their transition frequencies at 20 MHz with 30 MHz amplitude and varied the relative phase. Their archived Fig. 4 scan contains digitizer quadratures $I,Q$ for four reflection/transmission paths at 61 hardware phase settings and 401 source frequencies. The measured observable is the lower sideband's coherent power $I^2+Q^2$. The published reduction scales the powers to the predicted level. For this shape comparison we calibrate independent port gains using only hardware angles $0,90,180,270$ degrees and take their mean as the power unit. The reported modulation phase is hardware angle minus 180 degrees. The 360-degree repeat estimates repeatability. This leaves 56 reserved phases per port or 224 scored powers at a single frequency. [Authors' data and analysis notebooks](https://zenodo.org/records/7858567) · [Reduced I/Q, reference and split](data/phase_scan.csv)

The archive's plotting notebook selects the source-frequency bin nearest $6.127-0.002$ GHz, or **6.1249 GHz**, and reads the zero-detuning row of the theory table. The output being measured is one modulation frequency below the probe. We follow the explicit source selection and archive alternative frequency slices in the full-spectrum check. The two displayed paths are S12 and S22. We also evaluate S11 and S21 with reversed incidence. Gains, input phases and frequency settings are shared within each sweep. No pointwise standard errors accompany the four quadrature files. [Full extraction](data.py) · [Digitizer archive](https://zenodo.org/records/7858567)

For just two equal single-scattering amplitudes the forward and reflected powers scale as $1+\cos\alpha$ and $1-\cos\alpha$. The physical circuit also has two finite coherence widths and radiates back onto the other qubit. In a two-site harmonic-index calculation, harmonic $n$ has diagonal entries $\delta_i+n\Omega-\omega-i\Gamma_{2i}$ and mutual coupling $-i\sqrt{\gamma_{r1}\gamma_{r2}}e^{i\pi/2}$. The Fourier coefficients of each real sinusoidal modulation are complex conjugates. The outgoing travelling fields sum the two qubit amplitudes with the direction-appropriate quarter-wave phases. We solve harmonics $-8$ through $8$ with nominal centres $(0,0)$, half-radiative widths $(2.2,2.2)$ MHz and coherence widths $(3.9,4.3)$ MHz, from the paper's single-qubit measurements. These circuit dynamics are shared with conventional waveguide theory. [Local harmonic equations](floquet.py) · [Published apparatus and model](https://arxiv.org/abs/2205.03293)

The standard reference comes directly from the authors' independently archived R and T grids, interpolated in phase and, for the full sweep, frequency. The grid used in their plotting notebook has centre shifts −0.6 and −0.8 MHz. The authors had access to the full sweep when selecting the reference. The four-phase calibration split applies to this reanalysis. Solving with their shifts, truncation and native grid recovers the tabulated powers to $5.23\times10^{-6}$ before gain normalization. This check also fixes the sideband and incidence conventions. All signed model-minus-measurement residuals and their direct differences are retained. [Reference extraction](data.py) · [Paired measurement results](results/phase_measurement.json)

| Model on 224 reserved powers | RMS residual | Mean signed residual |
| --- | ---: | ---: |
| Phase-blind port mean | 0.71841 | — |
| Two equal paths | 0.40150 | — |
| Two coupled transitions, nominal centres | 0.25697 | +0.01000 |
| Authors' tabulated Floquet calculation | 0.24327 | +0.01171 |

Both resolved models improve on a phase-blind forecast in each of the four ports. Local residual RMS is 0.18134, 0.29646, 0.24510 and 0.28860 for S11, S12, S21 and S22. The published calculation gives 0.22282, 0.25398, 0.21320 and 0.27771. The two predictions differ by 5.56% of the RMS measured level. The driven circuit demonstrates controlled directional scattering. Its modulation supplies energy, whereas the exterior model uses a passive elastic mirror. [All 224 records](results/phase_measurement.json)

## Check across the frequency sweep

Interpolate the reference only over the common measured and calculated frequency range. There are 394 source bins from −57.9 to +60.0 MHz relative to 6.1249 GHz. Apply the same four calibration phases across this sweep and score 4 ports × 56 reserved phases × 394 bins, giving **88,256** powers. Their normalization uses the same four values at the central bin as the single-slice test.

| Prediction on the common frequency range | RMS residual | Mean signed residual |
| --- | ---: | ---: |
| Independent qubits with travelling-wave phase | 0.25094 | −0.09126 |
| Coupled qubits, published nominal widths | 0.20893 | −0.07261 |
| Authors' tabulated calculation | 0.22326 | −0.04456 |
| Coupled qubits with calibration on four phases | 0.17563 | −0.00014 |
| Phase-blind, separate control mean at each frequency | 0.32931 | −0.00046 |

For the fourth row we independently fitted the weakest −60 dBm Fig. 1 single-qubit transmissions after dividing by the released background. These give half-radiative widths 2.180 and 2.251 MHz, and coherence widths 3.906 and 4.314 MHz. We then used only the four Fig. 4 control angles to fit two frequency offsets, one relative phase offset, and a gain and nonnegative pedestal per port. These additional controls yield frequency offsets +1.288 and +1.088 MHz and a phase offset +0.658°. The offsets have meaning relative to this particular frequency registration. The absolute gains of the two experiments are independent. Changing the harmonic cutoff from 8 to 12 changes the nominal normalized power by at most $3.13\times10^{-8}$ over the whole sweep. [Calibrations, frequency-slice controls and per-port scores](results/spectral_scores.json)

The choice of frequency affects which description performs best. At 6.1048 GHz, the nearest bin to one modulation frequency below the notebook input, the nominal local, published and phase-blind RMS errors are 0.418, 0.575 and 0.485. Fitting across the frequency range improves the pooled score while worsening the central-slice error from 0.257 to 0.350. The RMS difference of the two endpoint phase sweeps divided by $\sqrt2$ ranges from 0.0109 to 0.0563 depending on port. This is a repeatability diagnostic at one phase. Individual uncertainties and inter-frequency covariances are unavailable, and the ports have shared gain calibrations. The held-out RMS comparisons therefore describe predictive error in these sweeps. [Compressed signed spectral residuals](results/spectral_residuals.csv.gz) · [Spectral analysis](spectra.py)

## Reproduce

The two live measurement cases use the reduced coordinates and the standard library. The frequency sweep and figure use the [pinned numerical environment](../../../gravity/spherical_collapse/falling_exchange/README.md#reproduce). Re-extracting the vector markers also needs Poppler's `pdftocairo`. Both extractors verify the archived input digest.

~~~sh
python3 -S -m simulator check --case giant-atom-port-lifetime --json
python3 -S -m simulator check --case microwave-mirror-phase --json
mkdir -p build/material-mirror/lab
curl -fL 'https://zenodo.org/records/7858567/files/all_data.zip?download=1' -o build/material-mirror/redchenko.zip
curl -fL https://arxiv.org/pdf/1912.12233v3 -o build/material-mirror/kannan.pdf
python3 -S -m quantum.energy_exchange.directional_scattering.data build/material-mirror/redchenko.zip build/material-mirror/lab
python3 -S -m quantum.energy_exchange.directional_scattering.passive build/material-mirror/kannan.pdf build/material-mirror/lab/kannan_markers.csv --sensitivity build/material-mirror/lab/passive_sensitivity.json
cmp build/material-mirror/lab/kannan_markers.csv quantum/energy_exchange/directional_scattering/data/kannan_markers.csv
cmp build/material-mirror/lab/phase_scan.csv quantum/energy_exchange/directional_scattering/data/phase_scan.csv
py=build/falling-exchange/env/bin/python
OPENBLAS_NUM_THREADS=1 "$py" -m quantum.energy_exchange.directional_scattering.spectra build/material-mirror/redchenko.zip --out build/material-mirror/lab
"$py" -m quantum.energy_exchange.directional_scattering.figure build/material-mirror/lab/circuit_tests.png
~~~
