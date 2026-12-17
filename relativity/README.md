# Why does one pulsar give three clock estimates?

**PSR J1757−1854 · 17 December 2026 · Conditional result**

A radio telescope records pulses from a neutron star in a tight binary. Astronomers infer a periodic timing delay from how those pulses arrive. Two analyses of the same nine-year observations gave different estimates of this delay. One held orbital deformation at zero. The other let the data determine it.

Keeping the same binary history, our reconstruction shifts the fitted delay by about **8 microseconds** when we change the fitting procedure. Changing the orbital advance law moves it by about **0.003 microseconds**. The first effect is large enough to matter to the interpretation of the measurements.

## What stays fixed?

The masses, initial orbit, motion and stellar spin specify the emission history. Viewing geometry, propagation, receiver and timing analysis determine the reported estimates. The example uses a previously examined 12 km stellar model, shape parameter $\zeta=0.905$, polarization solution 4 and distance 13.85 kpc. The distance was selected using timing data. The six-year calibration uses 23,627 arrival times from [the earlier timing archive](https://doi.org/10.26185/647e84c9b6a9b).

We keep the same fitted controls across the three estimates for each law. The candidate uses an alternating arrangement of local interactions. The comparison replaces the orbital advance prescription with the general relativity (GR) result and repeats the calibration. The two calculations share assumptions about propagation and spin precession.

| Quantity | Published | Candidate | GR advance |
| --- | ---: | ---: | ---: |
| Six-year delay, deformation fixed, µs | 3587.2 ± 1.5 | 3587.771 | 3587.774 |
| Nine-year delay, deformation fixed, µs | 3586.0 ± 0.9 | 3586.275 | 3586.278 |
| Nine-year delay, deformation free, µs | 3593.1 ± 3.3 | 3594.348 | 3594.351 |
| Nine-year fitted deformation, parts per million | 5.0 ± 2.3 | 6.240 | 6.240 |

Sources include [Cameron et al., Tables 3 and 4](https://arxiv.org/pdf/2305.14733#page=13), [Singha et al., Table 2](https://arxiv.org/pdf/2606.23926#page=5) and [their initial fit and Figure 4](https://arxiv.org/pdf/2606.23926#page=7). The three estimates share observations. We keep them separate because the procedures differ. Counting them as independent confirmations would overstate the evidence.

## What still fails?

The later reconstruction uses points and uncertainties from [Figure 2](https://arxiv.org/pdf/2606.23926#page=6). We recover uncertainties of 1.03 µs, 4.39 µs and 3.30 parts per million for the last three rows. All exceed the published uncertainties. We use the published errors for scoring.

A second check uses 5,581 distinct additional points across 30 observing visits. We compare the moving binary with a free fit of eleven constant binary parameters. The score is the excess weighted sum of squared residuals. The working cutoff is 19.675. Its statistical calibration is uncertain because the points come from a plot of fitted residuals.

| Drift removed within each visit | Candidate | GR advance | Result for both |
| --- | ---: | ---: | --- |
| Constant | 24.699 | 24.745 | Miss |
| Constant and linear | 19.767 | 19.797 | Miss |
| Through quadratic | 16.679 | 16.692 | Pass |

A decision about drift can change both verdicts. Independent receiver calibration and the time- and frequency-resolved arrival records would help settle which treatment is appropriate.

## Check the comparison

Run from the repository root with Python 3.12 and the standard library.

~~~sh
python3 -S -m relativity.compare
~~~

[The script](compare.py) recomputes signed discrepancies in units of the quoted errors from [derived clock estimates](clock-fits.json) and checks the cutoff against [saved visit scores](visit-scores.json). Reconstructing the nine-year timing analysis from individual arrivals remains open. This release contains derived results only.

[Refit S2 from the published measurements](../gravity/orbits/s2_redshift/README.md) · [Research notes and next steps](../repo/publication/README.md)
