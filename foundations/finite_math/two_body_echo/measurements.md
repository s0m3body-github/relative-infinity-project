# Experiments that expose the cost of dropping detail

Two experiments supply the observations for these three simulator cases. The eclipse calculation reuses the established star records. In each calculation the finite representation evaluates a specified weak Hajduch branch. Newtonian gravity or weak-field GR also admits the same reduction. These cases test the accuracy of the representation on data, with no new universal length or matter coefficient fitted.

## Eclipse starlight

Let $b$ be the closest distance of the unperturbed ray to the Sun and $m=GM_\odot/c^2$. The transverse gradient of the weak optical index gives an angle proportional to $\int b(b^2+z^2)^{-3/2}\,dz$. On the finite interval $[-ub,vb]$ its fraction of the full angle $2(1+k)m/b$ is

$$
f(u,v)=\tfrac12\left(\frac{u}{\sqrt{1+u^2}}+\frac{v}{\sqrt{1+v^2}}\right).
$$

Choose a relative bending tolerance of 0.5%, below the 2017 limb uncertainty. For a symmetric path the smallest integer extent obeys $N^2\ge (1-\delta)^2/[\delta(2-\delta)]$. At $\delta=1/200$ this gives **10 impact parameters on each side**. At the limb the finite contribution is 1.74250″, with 0.00869″ omitted. At a real finite observer or source the omitted contributions are smaller when both endpoints lie beyond the window. The calculation bounds the monopole bending contribution in the specified solar and incoming-ray geometry. Other masses along the line of sight can affect the incoming direction. [Finite endpoints and integer criterion](optics.py) · [Solar constants, finite Earth distance and observing conventions](../../../gravity/solar_deflection/README.md)

| RMS error on the 20 Wyoming stars | Finite ray, $k=1$ | Full weak GR | Full ray, fixed spatial rulers ($k=0$) |
| --- | ---: | ---: | ---: |
| MaxIm DL centroids | 0.06531″ | 0.06500″ | 0.31791″ |
| Astrometrica centroids | 0.08479″ | 0.08466″ | 0.31952″ |

The two reductions use the same photographs. No star contributes more than 0.00575″ to the finite-minus-full angular change. In the 1919 Sobral 4-inch reduction the full, windowed, and half-bending limb predictions are 1.7512″, 1.7425″, and 0.8756″ against 1.98″ ± 0.12″ *probable* error (0.178″ Gaussian-equivalent). Comparisons at the published limb use the original inverse-impact fit. The focus-sensitive Sobral astrograph alternate reductions and Príncipe’s common scale error are preserved in the original study. [1919 report](https://doi.org/10.1098/rsta.1920.0009) · [Bruns, Tables 5 and 6](https://arxiv.org/abs/1802.00343) · [All residuals on the same stars](results/comparison.json)

A different proposal sets the physical solar force to zero outside one fixed solar-centred radius $R_c$. Use $U=m(1/r-1/R_c)$ inside and constant zero outside, with the same linear optical response on both sides. The predicted fraction at $b<R_c$ is $\sqrt{1-(b/R_c)^2}$ and is zero for a ray wholly outside. For $R_c=10R_\odot$ the same stars change by as much as 0.04496″. The leading lost shift is $Cb/(2R_c^2)$ with $C=4m$ in radian-length units. This grows linearly with angular distance, exactly the pattern of a change in plate scale. Subtracting that analytic component leaves at most 0.00278″ on these stars. Bruns independently used calibration fields roughly 28 solar radii away and fitted pointing with an assumed deflection pattern. The two published sets of reduced positions lack their full covariance. These numbers measure sensitivity to the scale assumption. A physical range inference would require re-reducing the calibration fields, and a common solar force cutoff would also have to reproduce the outer planetary accelerations. [Original scale and pointing procedure, pp. 11–14](https://arxiv.org/pdf/1802.00343) · [Independent Mercury tracking](../../../gravity/orbits/mercury/README.md)

## Two gold spheres

Westphal and colleagues moved a 92.1 ± 0.1 mg gold source past a 90.7 ± 0.1 mg torsion-balance test mass. The drive was approximately sinusoidal, with nominal centre separation $d=4.2$ mm, amplitude $a=1.6$ mm and frequency 12.7 mHz. Figure 3b gives the weighted AC force in 64 distance bins for one 13.5-hour trace. Figure 4 gives Newtonian strengths and statistical errors from 29 segments in six runs. The authors make the underlying data available on request. The public source archive contains both plotted measurements. [Paper](https://doi.org/10.1038/s41586-021-03250-7) · [Authors’ source archive](https://arxiv.org/src/2009.09546v2)

For $F=K/(d+a\cos\theta)^2$ put $D=\sqrt{d^2-a^2}$ and $q=a/(d+D)$. The cosine coefficient at $n\ge1$ is $2K(-q)^n(d+nD)/D^3$, with mean $Kd/D^3$. Differentiate the convergent geometric expansion of $1/(d+a\cos\theta)$ with respect to $d$ to obtain these coefficients. The exact maximum error from dropping all harmonics above $N$ occurs at closest approach, where their signs agree. It is

$$
\frac{2Kq^{N+1}}{D^3}\left(\frac{d+(N+1)D}{1-q}+\frac{Dq}{(1-q)^2}\right).
$$

Use the independent HUST value of $G$ and the weighed masses. The discussion’s $3\times10^{-12}$ m/s² long-run statistical precision corresponds to 0.2721 fN. Three harmonics leave 0.7540 fN, four leave 0.1773 fN. Four also suffice at the arXiv abstract’s rounded $4\times10^{-12}$ m/s². This is a uniform calculation error for the ideal force and drive at the nominal inputs. The 350-hour precision sets a meaningful design tolerance. It is a different quantity from the errors on a single 13.5-hour segment. Direct evaluation of $K/r^2$ is already short. [Rational waveform bound](harmonics.py) · [Independent G](https://doi.org/10.1103/PhysRevD.82.022001)

For the distance test, calibrate one AC offset and one force strength per candidate on the first and last eight bins. Score three disjoint means covering the other 48 bins. Every candidate uses the same measured centres. Across these means the four-harmonic, full inverse-square, and affine-in-distance forces have RMS errors of **1.85, 1.80 and 7.64 fN**. The first held-out band remains underpredicted by both gravitational calculations. The harmonic approximation alone cannot account for this residual. The paper’s Table II includes distance/shape systematics and different transfer errors at the first two drive harmonics. Its published time-series fit uses noise weights, the actual driven trajectory and an arbitrary offset. [Data and signed predictions](results/comparison.json) · [Force and apparatus details](https://arxiv.org/pdf/2009.09546)

| Centre distance | Measured mean (fN) | Four harmonics minus measured (fN) | Full minus measured (fN) | Four harmonics minus full (fN) |
| --- | ---: | ---: | ---: | ---: |
| 3.05–3.80 mm | +10.535 | −2.921 | −2.817 | −0.104 |
| 3.85–4.60 mm | −5.747 | −1.307 | −1.334 | +0.026 |
| 4.65–5.40 mm | −15.385 | +0.098 | +0.053 | +0.044 |

The red band in Fig. 3b is the authors’ bootstrap standard deviation. The figure gives no covariance for means over ranges of distance. The extraction records each dot’s centre and its digitization allowance (0.33–0.56 fN for a conservative 7-pixel marker radius plus axis registration), and the visible band width at 58 of 63 between-dot positions. Overprinting obscures parts of that band. The shape score compares held-out errors descriptively and assigns no Gaussian significance to them. [Extracted bins](data/gold_force.csv)

For the separate strength transfer, withhold the black-outlined segment in Fig. 4 (run 1, segment 4, also used in Fig. 3). The other 28 inverse-variance weighted strengths predict $6.061\pm0.065$ against $5.885\pm0.197$ in units of $10^{-11}$ m³ kg⁻¹ s⁻². The signed difference is +0.176, or +0.85 combined statistical errors. The figure gives segment counts of 6, 6, 4, 1, 7 and 5, and recovers the published all-segment $6.04\pm0.06$. That strength is 9.44% below the independent HUST value. The authors’ systematic envelope for the force is −11.8% to +15.9%. The segments share the apparatus, and each archived strength was itself fitted under inverse-square gravity. [Extracted segment fits](data/gold_traces.csv) · [Authors’ calibration and systematic budget](https://arxiv.org/pdf/2009.09546)

## The gravity gradient of a moving pendulum

Moody and Paik swung a 1,498 ± 3 kg lead-filled pendulum near a superconducting gravity gradiometer. The detector was rotated through three cyclic orientations each night. At a point in vacuum, summing the three orthogonal directional gravity gradients gives zero for any additive inverse-square source. The accelerometers had a measured baseline $2s=0.1905\pm0.0003$ m. We score the in-phase RMS signal at the pendulum frequency *before* removing the Newtonian finite-baseline contribution. The source geometry, independently measured G, proof-mass spacing, orientation and maximum swing angle determine both calculations. No signal amplitude is fitted. [Authors’ paper, pp. 1196–1198](https://physics.umd.edu/studinfo/courses/Phys798g/Paik07/Paik_PRL93.pdf) · [Geometry, readings and error budget](data/lead_pendulum.json)

For source direction $\hat r$, $u_j=\hat r\!\cdot n_j$ along the three orthogonal detector axes. Expand the point-source potential at the two ends of each axis in Legendre polynomials. Differencing the accelerations at $\pm s$ and dividing by $2s$ leaves terms $kGM s^{k-2}P_k(u_j)/r^{k+1}$ for even $k\ge2$. The $k=2$ sum vanishes since $\sum_j u_j^2=1$. The first surviving term is $4GM s^2\sum_jP_4(u_j)/r^5$. Thus a finite detector can respond strongly where the point trace vanishes. For the surveyed pivot and arm set $r_{\min}=\sqrt{x_p^2+z_p^2}-\ell$ and $q=s/r_{\min}$. Using $|P_k|\le1$, the spatial error at every phase is at most

$$
\frac{3GM}{r_{\min}^3}q^4\left[\frac{6}{1-q^2}+\frac{2q^2}{(1-q^2)^2}\right].
$$

This also bounds the in-phase RMS Fourier coefficient by Cauchy–Schwarz. The rational upper bound is **0.07810 mE** at nominal geometry. It applies for any source history respecting that minimum distance. For the actual prediction we assumed a planar simple pendulum with the surveyed 34.06° turning angle and a spherical source. With $\sin(\theta/2)=\sin(\theta_{\max}/2)\cos v$, the integration weight is proportional to $[1-\sin^2(\theta_{\max}/2)\cos^2 v]^{-1/2}$. The 512- and 1,024-node numerical time integrations differ by less than $5\times10^{-10}$ E. The spatial bound is analytic and the numerical refinement check applies only to the nominal trajectory. [Calculation](gradiometer.py)

The experimenters corrected for torsion of the floor with a ring laser gyro. The stable axes 1 and 3 gave −3.87 and −4.10 mE. They excluded axis 2 after its current balance drifted. The equal-weight mean of the printed stable-axis readings is **−3.985 mE**, with a total two-sigma budget of 0.310 mE including source metrology and shared motion. The compact and full predictions are **−4.1633 and −4.1619 mE**, with signed residuals −0.1783 and −0.1769 mE. The authors’ own nominal apparatus model gives −4.04 ± 0.11 mE, 0.122 mE above our full reconstruction. Their corrected final divergence is +0.058 ± 0.310 mE (two sigma). The unrounded trajectory and complete apparatus transfer would be needed to resolve that reconstruction difference. The authors’ related Yukawa result at 1.5 m, $\alpha=(0.9\pm4.6)\times10^{-4}$ at two sigma, uses the same experiment. [Primary result and Table I](https://doi.org/10.1103/PhysRevLett.70.1195)

## Public figure extraction

The gold source tarball has SHA-256 `e279ad1a9f51407dc647b55835ec05d5d3ad945bd8bfa3f84a144df71b8e31a7`. The extractor checks both member hashes. In the original 2160×1500 figure, 3.0 and 5.5 mm are at x = 462 and 1883, zero force at y = 1120, and 10 fN spans 90 pixels. Each table row gives the digitized centre, its allowance, and the visible width of the band to its right if recoverable. In the original vector Figure 4, the error rectangles, independently drawn centre lines, the two axis ticks and the highlight rectangle determine each row. Re-extraction reproduces both CSVs. The lead readings are transcribed from the authors’ printed stable-axis values and Table I. The eclipse tables are shared with the existing study. [Extractor](extract.py) · [Original eclipse records](../../../gravity/solar_deflection/data/bruns_2017_stars.csv)

```sh
mkdir -p build/two-body-echo
curl -fsSL https://arxiv.org/src/2009.09546v2 -o build/two-body-echo/westphal.tar
python3 -m foundations.finite_math.two_body_echo.extract --archive build/two-body-echo/westphal.tar --out build/two-body-echo/extracted
cmp build/two-body-echo/extracted/gold_force.csv foundations/finite_math/two_body_echo/data/gold_force.csv
cmp build/two-body-echo/extracted/gold_traces.csv foundations/finite_math/two_body_echo/data/gold_traces.csv
```
