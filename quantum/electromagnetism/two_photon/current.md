# Which light leaves an argon ion?

An excited one-electron ion can give up its energy in a pair of electric-dipole photons or in one magnetic-dipole photon. Either route empties the same excited state. A lifetime measures their combined rate. Counting the fraction that takes the magnetic route supplies a second test of the mechanism.

Gould and Marrus measured the unquenched argon lifetime as **3.487 ± 0.036 ns**, including estimates of beam-speed, cascade, dead-time and contamination errors. The earlier finite electric-pair calculation gives **3.57272 ns**, 2.38 quoted errors high. The revised calculation gives **3.49930 ns**, 0.34 quoted errors high. The paper's relativistic reference gives **3.497 ns**, 0.28 errors high. The revised calculation uses the recoil measurement of the fine-structure constant, the electron mass, and a point Coulomb source of charge \(Z\). Each ion uses the same emission law and the same externally calculated electric correction. [Argon lifetime and systematics, §§II B–C and Table I](https://escholarship.org/content/qt2v2712wh/qt2v2712wh.pdf) · [Earlier calculation and experimental inputs](README.md)

| Observable | Measured | Finite current | Published reference | Finite minus measured | Reference minus measured |
| --- | ---: | ---: | ---: | ---: | ---: |
| Helium, rate (s⁻¹) | 525 ± 5 | 526.607 | 526.675 | +1.607 | +1.675 |
| Oxygen, lifetime (ns) | 453 ± 43 | 464.019 | 464 | +11.019 | +11 |
| Fluorine, lifetime (ns) | 237 ± 17 | 228.852 | 228 | −8.148 | −9 |
| Sulfur, lifetime (ns) | 7.3 ± 0.7 | 7.1633 | 7.23 | −0.1367 | −0.070 |
| Argon, lifetime (ns) | 3.487 ± 0.036 | 3.49930 | 3.497 | +0.01230 | +0.010 |
| Nickel, lifetime (ps) | 217.1 ± 1.8 | 216.018 | 215.45 | −1.082 | −1.65 |
| Krypton, lifetime (ps) | 36.8 ± 1.4 | 37.127 | 37.008 | +0.327 | +0.208 |
| Krypton, magnetic fraction | 0.356 ± 0.015 | 0.36539 | 0.3643 | +0.00939 | +0.0083 |

The nickel experiment required a two-photon coincidence. The slope of that signal measures the disappearance of the parent population by either route. Using the magnetic current with the *uncorrected* electric pair gives 211.010 ps, 3.38 quoted errors low. Applying only the electric correction gives 259.351 ps. In krypton the electric-only law assigns zero to a fraction directly measured at 0.356. The krypton lifetime and fraction come from one publication. Its two inferred partial rates reuse those observations. These are retrospective comparisons with published measurements, and no ion result sets a coupling. The criterion remains two quoted errors for each reported observable. [Nickel coincidence measurement](https://doi.org/10.1103/PhysRevLett.62.2809) · [Krypton lifetime and magnetic fraction](https://doi.org/10.1103/PhysRevA.47.903) · [Heavy-ion inputs](heavy_ions.csv) · [Earlier ion inputs and references](ion_measurements.csv)

## The finite current calculation

The physical inputs are the Dirac current of one bound electron, a stationary point nucleus and the two transverse vacuum photon polarizations. The two-photon rate starts with the project's finite Coulomb resolvent and includes the calculated relative correction \(-0.6636 (Z\alpha)^2\). The coefficient comes from perturbative atomic theory. The result establishes conditional agreement when Hajduch adopts these atomic dynamics. Deriving them from a common finite matter and field law remains open. [Coulomb resolvent](ions.py) · [Wundt and Jentschura, Eqs. 53 and 59](https://arxiv.org/pdf/0909.4836#page=8)

In units \(m_e=c=\hbar=1\), put \(s=Z\alpha\), \(g=\sqrt{1-s^2}\), \(E_1=g\), \(E_2=\sqrt{(1+g)/2}\), and \(k=E_2-E_1\). With \(x=sr\), the two normalized radial spinors have large and small components

\[
 (P_j,Q_j)=N_j x^g e^{-L_j x}(1+b_jx,\ C+d_jx),\qquad \int (P_j^2+Q_j^2)\,dx=1.
\]

Both have \(C=-s/(1+g)\). For \(1s\), \(L_1=1\) and \(b_1=d_1=0\). For \(2s\), substitution into the two radial Dirac equations gives

\[
 L_2=(2E_2)^{-1},\qquad b_2=\frac{L_2-(1+E_2)/(1+g)}{g+s^2 L_2/(1+E_2)},\qquad
 d_2=-s L_2 b_2/(1+E_2).
\]

The angular integral of the transverse current between the two \(s_{1/2}\) spinors leaves the spherical Bessel function \(j_1\). Summing the two photon polarizations and averaging the initial spin gives \(2|J|^2\) in each emission direction. Integrating over directions and restoring seconds gives

\[
 J=\int_0^\infty j_1(kx/s)(P_1Q_2+Q_1P_2)\,dx,\qquad
 \Gamma_{M1}=4\alpha k |J|^2 m_ec^2/\hbar.
\]

The weak-charge limit is \(\alpha (Z\alpha)^{10}m_ec^2/(972\hbar)\). The calculation gives \(2.49592\times10^{-6}\ {\rm s}^{-1}\) at \(Z=1\) and \(9.07785\times10^6\ {\rm s}^{-1}\) at \(Z=18\). The argon measurements paper quotes \(9.08\times10^6\ {\rm s}^{-1}\) from independent magnetic-current calculations. [Analytic weak-charge limit, Eq. 15 and Table I](https://arxiv.org/pdf/0904.1503) · [Argon calculated rates](https://doi.org/10.1103/PhysRevA.28.2001)

## What the finite bound covers

The program evaluates polynomial moments with \(D=L_1+L_2\). The ratio of the \(p\)-th radial moment to the zeroth is \((2g+1)_p/D^p\), where the numerator is a product of \(p\) successive factors. The common gamma function cancels through normalization. From \(j_1(y)=\tfrac12\int_{-1}^1 t\sin(yt)\,dt\), truncating after \(K\) odd powers gives an absolute remainder at each radius of at most

\[
 \frac{|y|^{2K+1}}{(2K+1)!(2K+3)} .
\]

Integrating this bound against the sum of the absolute radial polynomial terms covers the entire spatial tail. Nine signed terms, outward dyadic arithmetic and rational bounds for the normalizing power suffice for the ions in the table. The two electric-pair endpoints and the magnetic endpoints propagate separately through the sum, reciprocal and branching fraction. The resulting argon lifetime lies in **[3.4992856, 3.4993067] ns** for the specified law. Higher orders in the electric rate, radiative corrections, nuclear size and finite nuclear mass are physical approximations outside this numerical enclosure. The published full-reference values give a separate scale comparison. [Current and interval calculation](magnetic.py) · [Electric-pair quadrature bound](README.md#a-finite-bound-for-the-electric-pair-rate)

~~~sh
python3 -S -m unittest simulator.test_ion_current
python3 -S -m simulator check --case hydrogenic-2s-ion-lifetimes --json
python3 -S -m simulator check --case hydrogenic-current-ion-lifetimes --json
python3 -S -m simulator check --case hydrogenic-current-helium-rate --json
python3 -S -m simulator check --case hydrogenic-current-heavy-lifetimes --json
python3 -S -m simulator check --case krypton-magnetic-branch --json
~~~
