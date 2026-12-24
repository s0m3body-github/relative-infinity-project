# Does a star store stress before radiating it?

A single response time fixed by stellar structure now passes the two original eclipse protocols at permitted stellar inputs. The J0651 fixed quarter still fails at the Brown masses. For J1539 the mass-ratio share reaches the spectral gravity for any positive mixture of stellar returns at the central shape. [Eclipse clocks, Keck spectra and model error bounds](structure/overlap/eclipse/README.md)

**A stellar-load junction now gives a joint J0651 and J0348 example.** It sends a smaller share into storage when the two bodies have similar loads. The J0651 one-error stellar range and the independent radio and optical calibrations still constrain the result. [GR comparison, new pulsar and primary-mass test](impedance.md)

**The later eclipses of J0651 rule out two seemingly promising repairs to Hajduch’s radiation law.** We let each star send some of its changing stress directly into a gravitational wave and return the rest after one cycle set by its mass and radius. Delaying half the amplitude improves the original J0348 pulsar comparison. Reducing the share to about one quarter also fits the earlier binary comparisons on stated stellar inputs. The 2018–2025 survey light curve was still available to test that second choice. It shows the orbit shrinking faster than either rule permits. [Independent archive and analysis](observations.md#the-reserved-eclipse-clock) · [Frozen choices](protocol.md)

| J0651 period change | Value in $10^{-12}$ s/s |
| --- | ---: |
| 1,340 ZTF detections, tied to four early eclipses | −8.987, with a night-bootstrap 95% interval of −9.179 to −8.799 |
| Same reading with the largest filter, era and timing sensitivity added | −9.523 to −8.456 |
| One quarter delayed, central stellar inputs | −4.010 |
| One quarter delayed, full two-error stellar and spin allowance | −7.654 to −2.031 |
| Prompt directional Hajduch and GR, central stellar inputs | −8.189 |
| Prompt emission at 0.277 and 0.520 solar masses | −8.931 |

The measured rate uses both the early and survey clocks. Letting the survey determine its own phase and linear period gives −7.45 on the local solution branch. The timing of the 2011 eclipses matters at the precision claimed here. The eleven older journal targets retain their adverse result. [Time conventions, calibration and uncertainties](observations.md)

![J0651 survey magnitudes folded at the frozen and measured clock rates, with the orbital decay intervals underneath.](results/ztf-orbital-clock.png)

**The tighter published stellar calibrations close the smaller-share escape as well.** With the original J0348 white-dwarf mass and its quoted radius of 0.065 ± 0.005 solar radii, the pulsar requires **more than 6% delayed**. With the spectroscopic and orbital masses published by Brown et al., J0651 requires **less than 6%**, even after widening the survey errors. These bounds cover every fraction between zero and one under the stated two-error stellar boxes. The two cuts nearly touch. J0348 has a broader published three-error radius range and an alternative spectral mass that admits prompt emission. The comparison tests those stellar assumptions as well as the radiation law. [Full-share bound and radius sensitivity](observations.md#two-published-stellar-calibrations-test-every-fraction) · [J0651 optical masses](https://arxiv.org/abs/1604.04269) · [J0348 original radius](https://arxiv.org/abs/1304.6875)

The earlier, wider J0651 mass calibration permits a common 11.5–12.5% fraction on the selected readings of all seven binaries. Its J0651 masses are 0.335 and 0.558 Suns, outside the later two-error optical mass box. The eleven older J0651 eclipse targets still miss. This deliberately retained fit shows the cost of choosing a fraction and stellar inputs after seeing the survey. [All inputs and predictions](results/study.json)

Two other measurements show where the simple ideas fail.

- A common propagation delay, independent of the stellar material, needs a span of at least **16.21 hours** even for a general positive distribution, if the original J0348 mass is retained. The first equal-contact delay matching the J0348 central value and the Double Pulsar interval is **3.066 days**. It predicts about half the measured decay of both B1913+16 and J1757−1854. No equal-contact delay from zero to 30 days meets all four calibration intervals. [Proof and finite search](method.md#two-almost-equal-frequencies)
- The seven-minute binary J1539 gives a mass-independent check on the material delay. Eclipse shape and orbital decay predict the hot star’s surface gravity. Half delayed requires **$\log g\ge7.9166$** against **$7.75\pm0.06$** from its spectrum, including a ten-percent tidal allowance. Prompt emission gives 7.824 at the central shape. [Optical test and original sources](observations.md#three-other-comparisons)

A finite simplification survives these failures. For a delay equal to the light-crossing round trip, one weighted harmonic moment suffices for the two eccentric binaries. Its calculated rate differs from the full harmonic prediction by less than **0.00017 fs/s** at the central inputs. This is a certified saving for a stated reading and precision. The short delay does not repair the original J0348 discrepancy. [Storage, assumptions and error bound](method.md#how-much-information-a-short-delay-needs)

## Reproduction

The eight registered measurements and their unit tests run offline with standard-library Python. The survey scorer reads the measured eclipse rate and its uncertainty from the archived photometry reduction and calculates both forecasts from the stellar inputs. [Independent calculation and zero-delay control](observations.md#where-the-quarter-delay-forecast-fails)

```sh
python3 -S -m unittest simulator.test_binary_delay
python3 -S -m gravity.compact_binary.strong_fall.moving_shell.stress.delay.study --out build/binary-delay
python3 -S -m simulator check --case j0651-ztf-frozen-delay --json
python3 -S -m simulator check --case j1539-material-surface-gravity --json
```

The other cases are `b1913-crossing-delay`, `b1913-calibrated-delay`, `j1757-crossing-delay`, `j1757-calibrated-delay`, `j0348-material-delay` and `j0651-material-delay`. The two preparations replay 171 paired cases. All 163 previous case reports reproduce exactly, including the two favorable molecular comparisons and the favorable high-expansion-rate SPT comparison. A WMAP-calibrated conventional prediction also passes SPT. These three old scores supply no measurement of gravitational stress storage. [Complete replay](results/verification.json) · [SPT controls](../../../../../../cosmology/expansion_rate/acoustic/recombination/README.md)

To regenerate the empirical inputs, use NumPy, SciPy, Astropy, Poppler, Git, Make, a C++ compiler and Matplotlib. The archive command verifies the 29 public B1913 files, extracts both J1757 potential bands from the authors’ vector figure and evaluates two Galactic potentials. The survey command uses the packaged ZTF snapshot and the published discovery PDF. Use the journal PDF linked below, with SHA-256 `ff4ebd4c36c60e6e80323862b5d1bce0e5967e0926127b11852a31612d78babc`. Its phase curve is on PDF page four. [2011 discovery paper](https://doi.org/10.1088/2041-8205/737/1/L23) · [B1913 archive manifest](results/b1913-manifest.csv) · [Input origins and cases](observations.md)

```sh
python3 -m gravity.compact_binary.strong_fall.moving_shell.stress.delay.archive --out build/binary-delay
OPENBLAS_NUM_THREADS=1 python3 -m gravity.compact_binary.strong_fall.moving_shell.stress.delay.survey --out build/binary-delay --discovery build/driven-echo/discovery.pdf
python3 -m gravity.compact_binary.strong_fall.moving_shell.stress.delay.plot --out build/binary-delay
```
