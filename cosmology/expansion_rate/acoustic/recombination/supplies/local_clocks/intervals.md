# A month of clock readings can connect two calibrations

From 29 July to 28 August 2021, NMIJ in Japan reported one 30-day ytterbium evaluation. A five-day strontium evaluation at SYRTE in France and a 25-day ytterbium evaluation at KRISS in Korea covered precisely that month. Five days plus 25 days accumulate the same reference-clock phase as the full 30 days. This comparison connects six instruments across their 2017 and 2021 frequency recommendations. Its precision still allows either of the two proposed electron-field histories. [BIPM retrospective data](https://webtai.bipm.org/ftp/pub/tai/ttbipm/TT_PSFS.25) · [Dated Circular T reports](https://webtai.bipm.org/ftp/pub/tai/Circular-T/cirt/) · [Calibration and scan protocol](../../../../../../quantum/electron_current/radiation/beam_test/protocol.md)

## Which changes can be measured?

For an optical instrument and recommendation era g, call its unknown fractional offset cᵍ. Write θₐ for an arbitrary common reference phase at date a. In the first-order fractional-frequency model a reading over dates a to b satisfies

$$
(b-a)y_{ab}=(b-a)c_g-(\theta_b-\theta_a)+\text{measurement error}.
$$

Any common optical drift, of either sign, can also be absorbed into θ in this optical-only calculation. The archive supplies the mean EAL-minus-standard rate and the nominal-frequency correction. We negate the rate and subtract the correction as in the earlier reduction. A permanent bias in the original frequency assigned to a particular era can be absorbed in cᵍ. This analysis permits a separate physical instrument offset for every such era. A changed nominal frequency by itself supplies no evidence of a hardware change. [BIPM fields and units](https://webtai.bipm.org/ftp/pub/tai/ttbipm/readme_TT.pdf) · [Calibration convention and controls](methods.md#what-the-clock-calibrations-permit)

Give each reported interval an edge between its dated endpoints with weight b−a in the column for its instrument era. Choose a tree for each connected group of dates and propagate the unknown phase difference along its edges. Every additional edge closes a cycle and imposes one linear equation on the offsets. Conversely, if all these equations hold, the tree phases satisfy every observation. An offset difference is identifiable exactly when its vector is in the row space of the cycle equations. All rank and membership checks use rational arithmetic and only the dates and instrument labels. Thus an arbitrary common rate for each day, including gaps in coverage, cancels for every comparison used. [Executable proof and inputs](intervals.py)

There are **186 optical evaluations**, **159 distinct intervals**, 191 endpoint dates, 34 connected groups of dates and 29 independent cycles in the graph with repeated edges. Among 18 instrument eras, same-window comparisons constrain 14 independent offset combinations. Adding all the time partitions raises the rank to 15. The earlier 21 coincidences connected three groups among the participating instruments. The expanded archive also contains an isolated SYRTE-Sr2 era. In July 2021 SYRTE-Sr2 still used its 2017 reference and also appears alongside instruments using their later references. Removing the French five days brings the rank back to 14 and all six cross-era steps again become unmeasurable. A second partition in March–April 2025 is redundant for this rank. The two SYRTE-Sr2 changes and the 2015–2017 SYRTE-SrB change remain undetermined. [Previously used optical coincidences](additional-optical.csv) · [Newly used BIPM records](remaining-windows.csv)

| Optical instrument | 2021 minus 2017 calibration offset, 10⁻¹⁶ | One standard error, 10⁻¹⁶ |
| --- | ---: | ---: |
| IT-Yb1 | +5.13 | 33.00 |
| KRISS-Yb1 | +0.96 | 33.54 |
| NICT-Sr1 | +3.38 | 32.22 |
| NIST-Yb1 | −0.25 | 33.53 |
| NMIJ-Yb1 | +9.27 | 30.54 |
| SYRTE-SrB | +2.68 | 33.91 |

These estimates share the short French interval. Its five days have only one-sixth of the weight of the full month. The optical-only errors of 3.05–3.39 × 10⁻¹⁵ are much larger than the earlier **2.14 × 10⁻¹⁶** per-change uncertainty that affected the red-giant drift verdict. This is a measurement of a connection that was previously missing. Its noise is consequential. [Fit and calibration estimates](interval-fits.json)

## What the fountains add

Using every eligible non-PTB neutral Sr, neutral Yb and primary Cs evaluation with a documented window gives **877 evaluations from 25 instruments over 443 windows**. Of these, 510 had appeared in neither earlier input table. They include 77 optical and 433 caesium evaluations. Each physical instrument contributes disjoint intervals. We fit a common optical-to-caesium drift and a seasonal term, a free reference phase at each endpoint and instrument offsets. The seasonal average uses the existing Earth–Sun ephemeris calculation. Optical contributions are weighted by their actual observing intervals. We retain the earlier shared link errors at common laboratory endpoints, type B errors correlated within each instrument, and printed rounding. Per-era fits give each optical instrument a separate zero in each recommendation era. All signed differences below are forecast minus measurement. [Earlier coextensive fit](README.md) · [Joint covariance and reproducible fit](interval_fit.py)

| Calibration and records | Measured drift ± SE, 10⁻¹⁷/year | +2.724 forecast, SE | −6.333 forecast, SE | Zero forecast, SE |
| --- | ---: | ---: | ---: | ---: |
| All 877, one zero per instrument | +1.61 ± 2.06 | +0.54 | −3.86 | −0.78 |
| All 877, one zero per instrument and era | +0.33 ± 2.94 | +0.81 | −2.27 | −0.11 |
| Same model, systematic errors grouped by cited evaluation and era | −1.33 ± 3.12 | +1.30 | −1.60 | +0.43 |
| 510 additional evaluations alone, one zero per instrument and era | −34.99 ± 91.04 | +0.41 | +0.31 | +0.38 |

The 510 rows alone supply little long-term leverage. Their precision improves when their endpoints connect to earlier evaluations. The disjoint-row check still shares laboratories and instrument calibrations. In the 877-row era fit the residual χ² is 539.90 on 440 degrees of freedom. Allowing independent timing links gives +1.64 ± 3.28. Treating every type B error as independent gives −0.51 ± 3.49. Omitting one laboratory at a time moves the negative forecast from 0.91 to 3.06 standard errors away. Accumulating true elapsed SI seconds across the two UTC leap seconds gives the same reported drift. The older data, hypotheses, and donor measurement remain available alongside this extension. A more precise independent cross-era frequency transfer or an independently measured covariance of the instrument biases would decide how much weight to put on the marginal rejection. [All fits, laboratory omissions and signed calibration steps](interval-fits.json) · [Original field histories](boundaries.json)

## Reproduction

The BIPM extractor verifies the 2025 release digest and matches instrument and midpoint to the actual intervals in Circular T issues 323–458. The sole unmatched dated fountain entry overlaps the start-of-2015 cut. The first command uses the standard library. The fit also uses NumPy, SciPy, Astropy and ERFA as in the original reduction.

```sh
mkdir -p build/interval-clocks
python3 -S -m cosmology.expansion_rate.acoustic.recombination.supplies.local_clocks.bipm build/interval-clocks build/interval-clocks/bipm-windows.csv --remaining build/interval-clocks/remaining-windows.csv
python3 -S -m cosmology.expansion_rate.acoustic.recombination.supplies.local_clocks.intervals
OPENBLAS_NUM_THREADS=1 python3 -m cosmology.expansion_rate.acoustic.recombination.supplies.local_clocks.interval_fit build/interval-clocks/interval-fits.json
python3 -S -m unittest simulator.test_clock_intervals
```
