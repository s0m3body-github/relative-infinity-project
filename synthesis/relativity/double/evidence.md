# Which Double Pulsar measurements enter the test?

[Result and reproduction](README.md) · [Frozen values and units](orbit.py) · [Earlier experiment with both orbits](../../../gravity/compact_binary/strong_fall/moving_shell/stress/observations.md#double-pulsar-without-radiation-derived-masses)

## What is measured

Radio telescopes timestamp pulses of A, sometimes through the magnetosphere of B. The timing analyses fit a model to those arrivals. Here a single binary state predicts several **fitted quantities**. We do not have a new fit to the original arrivals. Use Solar System barycentric dynamical time (TDB), a Julian year, and the timing eccentricity. Keep the masses in the apparent timing convention. An unknown constant radial Doppler factor limits interpretation in the rest frame of the system.

The inputs below come from [Kramer et al. 2021, Table IV and Eqs. 9–24, 42–47](https://arxiv.org/pdf/2112.06795#page=20) and [Hu et al. 2022, Table 2 and §4.1](https://arxiv.org/pdf/2209.11798#page=6). Parentheses give the quoted errors on the last digits.

| Quantity | Long timing series | MeerKAT | Role |
|---|---:|---:|---|
| Period in days | 0.1022515592973(10) | 0.1022515592972(29) | Common ephemeris |
| Eccentricity | 0.087777023(61) | 0.087777036(48) | Common ephemeris |
| Projected axis of A in seconds | 1.415028603(92) | 1.415028299(88) | Projection |
| Periastron advance in degrees/year | 16.899323(13) | 16.899321(37) | Dynamical scale |
| Logarithmic Shapiro shape | 9.65(15) | 9.669(77) | Viewing angle when used |
| Shapiro range in μs | 6.162(21) | 6.163(16) | Signal delay target |
| Einstein delay in μs | 384.045(94) | Held fixed | Clock target, scored once |
| Apparent period derivative in 10⁻¹² | −1.247920(78) | Held fixed | One intrinsic target after external corrections |

Use the published **intrinsic** derivative −1.247752(79) from Eq. 42. The prediction includes pulsar A's spin energy loss. The radiation-only −1.247782(79) of Eq. 44 has already removed an assumed loss and is used only in the [original experiment](../../../gravity/compact_binary/strong_fall/moving_shell/stress/observations.md). We do not subtract it twice. The direct spins and orbital parameters are shared inputs. The published masses, GR radiation rate and GR spin prediction are reproduction controls. The long timing fit itself uses an orbital deformation correction and a higher-order propagation model. Its clock estimate depends on that treatment.

**The two reductions have important dependencies.** Hu et al. held the Einstein delay and period derivative fixed at the long-series values. They identify a correlation between the projected axis of A and the Einstein delay. Neither campaign's central axis is inside the other's two-error interval. Their intervals overlap by 56 ns, from 1.415028419 to 1.415028475 s. Use the midpoint as an existence example. The other midpoint choices are 16.899323 degrees/year and log shape 9.669. Keep the long-series period and eccentricity in both central projections. The corner experiment varies them over the long-series errors, including the small eccentricity region outside the MeerKAT two-error band. They are ephemeris inputs throughout. The data do not give a full joint covariance for these tests.

**Unresolved full MeerKAT series.** [Hu et al. §4.1, Fig. 4 and footnote 8](https://arxiv.org/pdf/2209.11798#page=5) report that the full-data range disagrees, that six epochs affect it substantially, and that folding choices move the Shapiro estimates by about three quoted errors. Their reported table uses a reduced series. I could not locate a numerical full-series range and error in that paper. The result remains open. There is no defensible numerical merged range for those six epochs yet. The hundredths of a microsecond in Table 2 only support a conditional comparison. Treat the two campaigns as separate checks and never multiply their likelihoods.

For B use **1.5161(16) light seconds** from [Kramer et al. 2006, Table 1](https://arxiv.org/abs/astro-ph/0609417). B's pulses were timed with a common ephemeris from A. The apparent orbit can shift with aberration and beam changes. [Noutsos et al., §§4–6](https://arxiv.org/abs/2011.02357) use a GR orbit for B in the beam treatment, so the projected improvement in precision cannot replace this test. B is compared at the precision of the old measurement assuming negligible secular change there. Retain the old A calibration and the older orbital elements together in the original two-axis test. The small-error A projections in this study use the more recent timing model.

## Why keep more than one inclination interval?

Let $\delta=|90^\circ-i|$. The Shapiro delay determines $\cos\delta$ at this order. A scalar result gives **both** $i=90^\circ\pm\delta$. The signed results below retain the original interpretations. Comparisons of the sense require a common line-of-sight convention.

| Source | Reported geometry | Two quoted errors in absolute tilt, degrees | Dependency or limitation |
|---|---|---:|---|
| [Coles et al.](https://arxiv.org/abs/astro-ph/0409204) | 0.29 ± 0.14° from edge-on | 0.01–0.57 | Cross-correlation near eclipse. Refraction and lensing affect the conversion |
| [Rickett et al., §3.3](https://arxiv.org/pdf/1404.1120#page=11) | 88.1 ± 0.5° | 0.90–2.90 | Scattering anisotropy has an additional unquantified uncertainty |
| [Kramer et al., polarimetry](https://arxiv.org/abs/2102.05160) | 91.6 ± 0.1° | 1.40–1.80 | Assumes spin alignment. Errors are statistical |
| [Kramer et al., timing](https://arxiv.org/pdf/2112.06795#page=20) | 89.35 or 90.65 ± 0.05° | 0.55–0.75 | Rounded transformation of the log shape |
| [Hu et al., timing](https://arxiv.org/pdf/2209.11798#page=6) | 89.36 or 90.64 ± 0.03° | 0.58–0.70 | Rounded, trimmed and conditional as above |
| [Lower et al., Table 2 and §5](https://arxiv.org/pdf/2311.06445#page=10) | 90.501 ± 0.001° | 0.499–0.503 | Geometry fit with GR spin held fixed. Authors discuss underestimated errors |

[Askew et al.](https://academic.oup.com/mnras/article/545/4/staf2185/8379520) favour the greater-than-90° branch in their convention. They adopt a magnitude from timing. [Montalvo et al.](https://arxiv.org/abs/2611.28236) also assume inclination in the scintillation-arc analysis. Neither supplies a new independent precision determination of the magnitude.

**Decision.** For the original conflict the closest edges 0.75° and 0.90° are separated by 0.15°. The central difference is about 2.49 combined quoted errors under independent Gaussian errors. There is insufficient evidence to delete either measurement. Preserve both and use the inclusive **0.55–2.90°** interval when asking for their merged geometry. Extending the same policy to all six estimates gives **0.01–2.90°**. The gaps inside a hull receive no positive evidential weight. The inverse calculation searches this wider domain. The common timing calculation explicitly conditions on the measured log shapes. It demonstrates compatibility with the merged interval and fails several original reductions. There is no literal simultaneous fit of all geometry estimates. In numerical comparisons use the exact transformation $2\arcsin(e^{-z_s/2}/\sqrt{2})$, which gives 0.59649–0.69580° for the common log-shape box. Using the rounded angles can change an endpoint.

## Spin measurements and the eclipse conflict

[Breton et al.](https://arxiv.org/abs/0807.2644) measured B's spin precession at $4.77^{+0.66}_{-0.65}$ degrees/year. [Lower et al., §4.1](https://arxiv.org/pdf/2311.06445#page=6) find $5.16^{+0.32}_{-0.34}$ with their hierarchical fit, $5.31^{+0.42}_{-0.41}$ in its subband control and $5.27^{+0.07}_{-0.08}$ with their iterative fit. Use the hierarchical result for the main test following their stated concern about modelling the changing spin longitude. Keep all three residuals. The same eclipses enter the three fits. Their two-error intervals overlap each other. The adverse iterative comparison is shared by the GR reference. A two-error edge here literally doubles a quoted 68% half-width, without asserting a 95% joint posterior.

**Is the changing separation alone large enough?** As a restricted model take straight rays, conjunction and a rigid radius $R$ for the absorbing region. Let $r_j$ be the orbital separation at epoch $j$. The normalized impact and angular scale in radians then obey $|z_j|=r_j\sin\delta/R$ and $\xi_j=R/r_j$. Test the hypothesis that the reported parameters behave like positive normalized epoch averages. It is an assumption about the reduction. Actual nonlinear eclipse fits can violate it.

The larger two-error product of the Table 2 input bounds is $0.5426\times0.931^\circ$. With common weights, $\langle r\rangle\langle1/r\rangle\ge1$ forces $\delta\le0.50517^\circ$. Even with separate weights the correction is bounded by $r_{\max}/r_{\min}$. Cover all of 2019–2023. From MJD 55700.233017540, $\omega_0=204.753686^\circ$ and the measured advance, the apsides run from 333.55° to 418.04°. Round out to 331–421° to allow two more degrees near conjunction. For $r/a=(1-e^2)/(1+e\sin\omega)$ and $e<0.088$, the separation ratio is at most 1.12497. This gives **0.56830°**. The long timing series alone allows 0.55979°. The trimmed MeerKAT series requires at least 0.59649°. If only the radius is additionally allowed to change, even the most favourable separate weights need $R_{\max}/R_{\min}\ge1.0496$ to reach that edge. This is a conditional requirement, not a measured radius variation.

Figure 2 of Lower et al. notes light bending at a scale up to about 600 km. The actual observer model would need to follow the rays, changing plasma distribution, eclipse cuts and beam orientation jointly. A free correction of the angular scale against timing would spend the measurement being tested. The next data to recover are the epoch-level normalized light curves, the untrimmed timing reduction and the joint uncertainties.
