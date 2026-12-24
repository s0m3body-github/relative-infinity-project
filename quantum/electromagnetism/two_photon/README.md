# What does a metastable atom emit?

In a one-electron atom the first-order electric-dipole amplitude for $2s$ to $1s$ is zero. Two applications of the same interaction permit emission of a photon pair through intermediate $p$ states. This gives two independent ways to test a finite calculation. The disappearance of metastable ions measures a total decay rate. Two photon detectors viewing neutral deuterium measure how that pair responds to relative polarizer angle. Neither observable sets the interaction strength in the calculation. [Earlier hydrogen current and independent constants](../../../gravity/quantum_exchange/hydrogen_source/README.md) · [Deuterium coincidence experiment](https://doi.org/10.1103/PhysRevLett.54.1790)

The argon lifetime now has a passing successor. A finite retarded magnetic current and the independently calculated leading correction to the electric pair give 3.49930 ns against 3.487 ± 0.036 ns. The same rule gives 0.36539 for the magnetic fraction measured as 0.356 ± 0.015 in krypton. The original five-measurement comparison below records the electric-only law. [Derivation, signed residuals and numerical bound](current.md)

## Five measurements of the metastable level

The atomic model uses Coulomb eigenstates, electric-dipole coupling to the radiation field in vacuum, and a fixed point nucleus. Increasing charge $Z$ multiplies transition energies by $Z^2$ and divides atomic lengths by $Z$. The two dipole vertices and the intermediate energy denominator give a two-photon amplitude proportional to $Z^{-4}$. The two radiation factors and photon-energy integration give $Z^{14}$, hence the total pair rate scales as $Z^6$. The independent inputs are $\alpha$, $m_e$, $c$ and $h$ from the existing atomic study. No measured ion rate or lifetime fixes the exponent or normalization.

| Ion | Measured | Finite electric-pair prediction | Published reference | Finite minus measured | Reference minus measured |
| --- | ---: | ---: | ---: | ---: | ---: |
| He⁺, rate in s⁻¹ | 525 ± 5 | 526.679 | 526.675 | +1.679 | +1.675 |
| O⁷⁺, lifetime in ns | 453 ± 43 | 463.548 | 464 | +10.548 | +11 |
| F⁸⁺, lifetime in ns | 237 ± 17 | 228.654 | 228 | −8.346 | −9 |
| S¹⁵⁺, lifetime in ns | 7.3 ± 0.7 | 7.243 | 7.23 | −0.057 | −0.070 |
| Ar¹⁷⁺, lifetime in ns | 3.487 ± 0.036 | 3.573 | 3.497 | +0.086 | +0.010 |

The helium reference scales the independently tabulated 8.2293 s⁻¹ by $2^6$. For oxygen and fluorine the beam-foil paper gives both measured lifetimes and its computed comparisons. For sulfur the authors report 6.9 ± 0.5 ns before correcting the heliumlike contribution and adopt 7.3 ± 0.7 ns in their discussion of sulfur. These two reductions use the same measurement. The fixture uses the corrected result. The JSON output retains the original units, uncertainties, source per row, numerical enclosure and all three signed differences. [Helium measurement](https://doi.org/10.1103/PhysRevA.17.670) · [Helium reference from Table 1](https://wwwmpa.mpa-garching.mpg.de/mpa/publications/preprints/pp2008/MPA2248.pdf) · [Oxygen and fluorine](https://doi.org/10.1103/PhysRevA.9.2242) · [Sulfur, §IV](https://escholarship.org/content/qt2xs1z3h8/qt2xs1z3h8.pdf) · [Input records](ion_measurements.csv)

Argon exposes a missing physical channel. The nonrelativistic electric-pair lifetime exceeds the unquenched measurement by 2.38 quoted errors. Gould and Marrus give a relativistic pair rate of $2.768\times10^8$ s⁻¹ and a single-photon magnetic-dipole rate of $9.08\times10^6$ s⁻¹. Their sum gives 3.497 ns, within 0.28 quoted errors. The measured fit includes backgrounds and contamination from heliumlike argon. The finite calculation keeps its original assumptions and the failed two-error test live. The numerical enclosure below covers discretization, while recoil, relativity and magnetic emission change the physical model. [Argon measurement and channel rates, §II](https://escholarship.org/content/qt2v2712wh/qt2v2712wh.pdf)

## A finite bound for the electric-pair rate

In Coulomb atomic units let $\Delta=3/8$ and $D=H_{\ell=1}-E_{2s}\ge0$. Use unnormalized reduced radial wave functions $u_1=r e^{-r}$ and $u_2=r(2-r)e^{-r/2}$, whose squared normalizing factors are $N_1=4$, $N_2=1/8$. For photon share $x$ define

$$
B(w)=w\langle r u_1,(D+w)^{-1} r u_2\rangle,\qquad
J(x)=(1-x)B(\Delta x)+x B(\Delta(1-x)).
$$

The two terms add the amplitudes for opposite emission orderings. The isotropic $s$-state dipole and indistinguishable-pair phase space give

$$
\Gamma_1=\frac{8}{27}\frac{\alpha^8 m_e c^2}{h}\Delta^5 N_1N_2
\int_0^1 x(1-x)J(x)^2\,dx .
$$

The finite solve uses $\phi_n=r^2e^{-r/2}L_n^{(3)}(r)$ with $n=0,\ldots,K-1$. In this basis the driven radial equation has diagonal $n/2+(2n+4)w$ and adjacent coefficients $-nw$ and $-(n+4)w$. Its right hand side is $w(-12,8,-2,0,\ldots)$. Dividing the first row by $w$ gives its finite endpoint limit $4c_0-4c_1=-12$. This retains the degenerate $2p$ contribution at zero photon energy. With $d_n=(n+1)(n+2)(n+3)$ the ground-state overlaps are $64(2-n)d_n/(243\,3^n)$. [Rational radial solver](ions.py)

The residual lies wholly in $\phi_K/r$ with coefficient of magnitude $Kw|c_{K-1}|$. Its norm, $\|\phi_K/r\|^2=d_K/3$, together with $\|r u_1\|^2=3/4$ and $\|(D+w)^{-1}\|\le1/w$, bounds the scalar amplitude error by $K|c_{K-1}|\sqrt{d_K}/2$. This uses the full radial operator, including continuum intermediate states. For the quadrature, separate the zero eigenvalue. On its complement the next gap is $5/72$, so the $k$th derivative in $x$ of $\Delta x(D+\Delta x)^{-1}$ has norm at most $k!(\Delta/(5/72))^k$ for $k\ge1$. The product rule then supplies a bound $M_4$ for the fourth derivative of the integrand. Composite Simpson error is at most $M_4/(180P^4)$. The code rounds every integrand interval outward and uses positive weights.

With $K=20$ and $P=256$, the resulting **$Z=1$ rate is between 8.22932665 and 8.22937764 s⁻¹** for the specified input constants. These displayed endpoints round outward. The tests retain the single-photon selection rule, the emitted photons' interchange symmetry, the zero-energy pole, the interval width and the $Z^6$ dependence. [Regression checks](../../../simulator/test_two_photon_atom.py)

## Two detectors in the deuterium experiment

Perrie prepared a beam of metastable neutral deuterium by charge exchange and counted coincidences between two ultraviolet detectors. Alternating between quenched and unquenched atoms gave a background estimate. The archive transcribes all 52 runs in Appendix III, including the negative background-subtracted reading in run 210. Eight runs with both polarizers removed determine a common brightness of **672.10 ± 9.78 normalized coincidences per hour**, using the inverse of each reported variance as its weight. The 44 readings at nine relative angles are held out of that calibration. The polarizer transmissions measured at 254 nm are $t=0.908\pm0.013$, $\ell=0.0299\pm0.0020$. The apparatus geometry gives $F=0.996$. [Thesis, §§III–IV and Appendix III](https://storre.stir.ac.uk/bitstream/1893/32373/1/Perrie-thesis.pdf) · [Individual runs](perrie_runs.csv)

The isotropic dipole tensor gives an amplitude proportional to the scalar product of the two polarizations. For opposed, narrow viewing directions it prepares $(|xx\rangle+|yy\rangle)/\sqrt2$. The finite calculation rotates both analyzer axes and sums the four transmitted outcomes with the measured extinction and aperture. The independent reference uses Perrie's Eq. 4.6, $R(\phi)/R_0=[(t+\ell)^2+F(t-\ell)^2\cos(2\phi)]/4$. Both predict signed per-run residuals without fitting a brightness or visibility to the angular data. [Projection and reference](polarization.py)

The mean squared residual in units of the quoted per-run variance is **1.416** for the pair prediction, **10.428** for a rotationally averaged pair of aligned product polarizations (half the modulation), and **36.217** for the best constant. The retrospective regression criterion is at most 2 and better than the constant. It applies at the central calibration. Moving the common brightness and both transmissions by one quoted error in all eight combinations gives **1.293 to 2.033** across the corners. Since all runs share the optics and brightness, the corner range is an apparatus sensitivity check. These data test the detected angular correlation under stated assumptions. [Original polarization experiment](https://doi.org/10.1103/PhysRevLett.54.1790)

## Reproduction

Run from the project root. The ion-lifetime measurement check reports the argon gap.

~~~sh
python3 -S -m unittest simulator.test_two_photon_atom
python3 -S -m simulator check --case hydrogenic-2s-helium-rate --json
python3 -S -m simulator check --case hydrogenic-2s-ion-lifetimes --json
python3 -S -m simulator check --case deuterium-pair-polarization --json
~~~
