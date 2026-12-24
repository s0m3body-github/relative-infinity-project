# Does Virgo’s mirror respond late to a timed rotor?

In March 2020 Virgo alternately pulled a North End mirror with rotating masses and pushed it with a laser. An optical pickup recorded the shafts' phase. The measured quantity here is reconstructed minus injected phase in milliradians (mrad). Both forces act on the same mirror, so its suspension and the calibrated readout enter both measurements. The frequency dependence can test an extra delay in the gravitational coupling. The experiment is sensitive to near-field mirror motion. [Estevez, Mours and Pradier, Figs. 6 and 9 and Tables 5–6](https://arxiv.org/abs/2011.03728) · [Virgo calibration and timing](https://arxiv.org/abs/2107.03294)

## One calibration, five predictions

In the common weak material law the moving surveyed masses exert an inverse-square force. At harmonic frequency $f$ a rigid rotation has a fixed force phase relative to the encoder. Fixed altitude, electronics phase zero, beam position and torque geometry contribute a constant over the fitted band under the rigid free-mass response used here. Calibrate that single phase from the near rotor at 30, 32, 33, 34 and 36 Hz after subtracting the independently measured photon-force phase. Interpolate the photon settings linearly to each rotor setting. Above 60 Hz all five near-rotor settings fall within the optical range. For each, the nominal forecast is the optical phase there plus the calibrated constant of −5.739 mrad. The conventional rigid mass calculation uses the same law here. The phase differences cancel the overall force normalization and $G$. No target phase sets the nominal prediction. This retrospective protocol measures frequency dependence after one phase origin is removed. [Calibration split and scoring rule](protocol.md) · [Data and statistical error bounds](data/phase.csv)

As a distinct physical hypothesis, suppose the previously studied passive return also delays the force from the rotor on this mirror. Let photon pressure bypass that path. The transfer is $(r+e^{-i2\pi fT})/(1+r e^{-i2\pi fT})$, with independently specified $r=-3/5$ and $T=3000\ {\rm m}/c$. Its steady gain is one. At low frequency its group delay is $T(1-r)/(1+r)=4T$. Subtract its own mean phase on exactly the same controls. Its predicted extra lag over the target frequencies is 40.025 µs. A return acting solely on outgoing radiation has no predicted effect in this test. [Material apparatus and the two candidate paths](../../../foundations/local_dynamics/contact_clock/waves/redirector/README.md)

| Target frequency, Hz | Measured phase ± statistical error cap, mrad | Prompt mass law and reference, mrad | Extra gravity-path return, mrad |
| ---: | ---: | ---: | ---: |
| 67.007 | 21.029 ± 2.063 | 18.601 | 10.052 |
| 78.964 | 20.710 ± 1.302 | 20.372 | 8.816 |
| 90.935 | 17.070 ± 1.585 | 21.136 | 6.569 |
| 104.919 | 23.328 ± 2.408 | 20.757 | 2.674 |
| 119.769 | 10.047 ± 2.518 | 17.471 | −4.346 |

The shared slope is **5.423 ± 3.770 µs statistically**, positive for a lag of gravity relative to the photon prediction. There is also a shared **±16.8 µs timing allowance**. We add the 10 µs rotor timing, 3 µs photon timing, the 2.8 µs O3b change and the 1 µs detector photodiode timing allowance linearly. Common parts can cancel. These allowances do not form independent Gaussian errors. Each optical point and each low rotor phase contributes its uncertainty once to the covariance of all five targets. If individual phase uncertainties have arbitrary correlations the slope standard deviation can be as large as 14.07 µs. [Calibration, sections 5.2.1 and 8.1](https://arxiv.org/pdf/2107.03294) · [Signed residuals and covariance](results/phases.json)

| Added rotor delay | Nominal joint squared residual | Minimum with one allowed common timing offset | Threshold |
| --- | ---: | ---: | ---: |
| Prompt, material and reference | 12.71 | 10.64 | 11.07 |
| Stored return | 94.88 | 32.94 | 11.07 |

The threshold encloses 95% of a five-component Gaussian residual with the stated covariance. Acceptance allows any one common timing offset in range. The nominal prompt prediction falls outside the region before this allowance. The delayed force still falls outside after it. Under a bound $|B''(f)|\le M$ on the unmeasured curvature of optical calibration phase in mrad/Hz², interpolation adds at most $34.28M$ µs to the inferred slope. This follows by applying $M(f-f_1)(f_2-f)/2$ on each optical interval to the fitted slope weights, including the control origin. The largest measured optical second divided difference is 0.1364 mrad/Hz². Its value describes the sampled data and supplies no universal upper bound. With arbitrary smooth interpolation a bump between optical settings can fit any one unmatched rotor tone. The experiment discriminates these delay laws conditional on the independent phase calibration between settings. [Reduction](records.py)

## The 30 Hz sign and the rotor height

At 30 Hz Fig. 6 shows **−2.997 mrad**, while Table 5 prints **+3.0 mrad**. The other eight near/far entries in that table agree with the vector figure to its printed precision. Repeating the entire reduction with the printed sign gives an inferred lag of 8.391 µs. The profiled scores become 9.60 for prompt and 25.08 for the stored return. Both reductions are retained. For a check independent of the slope, use the near readings bracketing each far rotor setting. Infer a common rotor height from the 31 and 35 Hz differences and predict the far-rotor phase at 55 Hz. In the authors' opposite-spin geometry the far-minus-near coefficient in mrad/mm is $(8/3)(1-0.0081)(1/1.2666+1/1.9466)$. The figure gives height 6.479 mm and a forecast of 38.634 against 33.124 mrad. The printed table gives 6.041 mm and 37.125 against 33.1 mrad. Same-frequency subtraction cancels a delay shared by both rotors. The authors fitted all three settings and quoted 5.6 ± 1.3 mm. [Printed table](data/table5.csv) · [Original experiment, pp. 10–13](https://arxiv.org/pdf/2011.03728#page=11)

## Reproduction

The offline simulator uses the 22 near-rotor and three far-rotor points in Fig. 6 and 16 photon points in Fig. 9. To extract them again, download the paper’s source tarball and run the vector extraction. It checks both original figure hashes and measures coordinates against the calibrated axes. The quoted statistical widths for points with hidden bars use the marker half-height plus a small digitization allowance. Some plotted frequencies differ slightly from the nominal drive settings. Use the nominal integers only to select the control settings. [Authors' source figures](https://arxiv.org/src/2011.03728v2) · [Extractor](extract.py)

```sh
python3 -S -m simulator check --case virgo-rotor-phase --json
curl -fL https://arxiv.org/src/2011.03728v2 -o build/redirector/virgo.tar
uv run --with pymupdf==2.2 python -m gravity.rotating_source.virgo_phase.extract --archive build/redirector/virgo.tar --out build/redirector/phase.csv
```
