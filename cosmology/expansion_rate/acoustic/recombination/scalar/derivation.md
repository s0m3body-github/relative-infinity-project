# Finite exchange, cosmological transport and two measured readings

## What one density can select

Let \(n_h>n_l\) count electrons per unit volume. Each admissible local state \(s\) has energy density \(U_s(n)=V_s+n m_sc^2\). Choose any minimizing states \(h,l\) at the two densities. Optimality gives \(U_h(n_h)\le U_l(n_h)\) and \(U_l(n_l)\le U_h(n_l)\). Adding and cancelling gives

\[
   (n_h-n_l)(m_h-m_l)c^2\le 0.
\]

This holds across jumps and ties with arbitrarily many internal coordinates. It assumes the same accessible states, density-independent \(V_s,m_s\), and equilibrium at both readings. A common density energy cancels. An evolving second supply, an explicitly state-dependent pressure energy or a trapped excited state changes the assumptions. In the two-state example the energies are (2, 4) and (24, 18) at the two inverse lengths. All four entries and the ordering are exact. [Executable checks](bounds.py)

## An electron that drives a field

Use units \(c=\hbar=1\) and reduced Planck mass \(M^2=(8\pi G)^{-1}\). The field has canonical kinetic density \(\dot\phi^2/2\), zero potential, and \(m_e=m_{e,0}\exp[\beta(\phi-\phi_0)/M]\). The proton mass, electric coupling and conserved electron number are fixed. The same electron term in the local energy gives the force on \(\phi\) and the response of the electron mass. In a homogeneous cell,

\[
 \ddot\phi+3H\dot\phi=-\beta\rho_e/M,\qquad
 \dot\rho_e+3H\rho_e=(\beta/M)\dot\phi\,\rho_e .
\]

Here \(\rho_e\) counts every electron, including those in neutral atoms. Cosmological H/He binding makes eV-scale corrections to the per-electron energy. The model adopts a flat Friedmann background, pressureless fixed matter, standard radiation and a cosmological constant. The present electron contribution \(\Omega_{e,0}=0.000020033\) is subtracted from the ordinary matter density before the varying term is added. For \(N=\ln a,\ u=d(\phi/M)/dN,\ q=m_e/m_{e,0}\), the integration uses

\[
 H^2/H_0^2=
 \frac{\Omega_r/a^4+[\Omega_m-\Omega_{e,0}+\Omega_{e,0}q]/a^3+\Omega_\Lambda}{1-u^2/6},
 \qquad
 u'=-(3+H'/H)u-3\beta\,\rho_e/\rho_{\rm crit}(a).
\]

The independent boundary data are today's electron mass, expansion inputs, and a field at rest at \(T_\gamma=10^7\) K. Shooting fixes \(q(0\ {\rm redshift})=1\) and \(H(0\ {\rm redshift})=H_0\). The initial displacement and coupling are quantities inferred with the ruler. Before the finite preparation the numerical sound integral uses a fixed incoming mass ratio and a radiation-dominated plasma. Moving the preparation to \(10^6\) or \(10^8\) K changes the fitted absorber slope by at most \(2.2\times10^{-9}\). A nonzero incoming field momentum would be a different preparation. [Dynamics](dynamics.py) · [Barrow and Magueijo](https://arxiv.org/abs/astro-ph/0503222)

### A contact with exact work balance

At fixed cell volume \(V\), choose units so that the field coordinate \(y\) has conjugate momentum \(p\) and comoving energy \(p^2/(2V)\). With count \(C\) and mass energy \(m(y)\), take one local step of duration \(h\) by

\[
 \frac{y_1-y_0}{h}=\frac{p_1+p_0}{2V},\qquad
 \frac{p_1-p_0}{h}=-C\frac{m(y_1)-m(y_0)}{y_1-y_0}.
\]

Multiplying the two differences gives \(\Delta[p^2/(2V)]=-C\Delta m\) exactly. At a repeated coordinate use the derivative. Expansion at fixed momentum then gives exact pressure work \(p^2(1/V_0-1/V_1)/2\). Three electrons with \(m_0=2,\ m_1=11/6,\ V=1,\ p_0=0,\ p_1=-1\) release exactly \(1/2\). Doubling the volume leaves \(1/4\) in the field and the cell does \(1/4\) of work. The exponential mass can interpolate those two mass levels.

The independent finite calculation splits each volume change around a fixed-volume contact and obtains the elapsed time from the midpoint density. For \(y=\phi/(\sqrt3 M)\) the logarithmic mass increment \(l\) obeys \(l+A(\exp(l)-1)/l=D\), with \(A\ge0\), \(D\le0\). The left side increases, and \([D-A,D]\) brackets the unique root, including the zero-coupling limit. Forty-four bisections bound its width by \(A/2^{44}\). For the fitted law, 256, 1,024 and 4,096 steps give absorber-slope differences of \(1.05\times10^{-6},6.39\times10^{-8},3.99\times10^{-9}\) from an independent 2,048-step smooth integration, with identical initial data. Maximum energy imbalances at the three resolutions are below \(2\times10^{-15}m_{e,0}c^2\) per electron. Refinement is a numerical comparison. The exact local balance alone gives no all-refinements accuracy bound on a spectrum. [Finite contacts and reproduction](contact.py)

### Calibrating the strength

The high-rate controls are H₀ = 73.50 ± 0.81 km/s/Mpc and the DESI-only flat fit \((\Omega_m,h r_d)=(0.2975,101.54\,{\rm Mpc})\) with errors (0.0086, 0.73 Mpc) and correlation −0.92. Transfer the earlier WMAP baryon and reionization calibration and H/He mixture. The independent sound calibration requires \(r_d=138.14966\) Mpc. A private modification to CLASS v3.4.4 interpolates \(q(a)\) for HyRec, adds the electron mass difference to the baryon inertia and includes the field density, pressure and pressure derivative in the expansion. Conserved nuclei fix the hydrogen number density. At zero coupling it recovers the original high-input sound ruler. This is a background drag-ruler test. The perturbations of the new field and a new polarization likelihood remain open. [Original external controls](../evolve.py) · [CLASS source revision](https://github.com/lesgourg/class_public/tree/3ad9caf3f9425cc7d6e17298e82c5b7b61f7bee3) · [Source modification](class-history.patch)

The result is \(\beta=7.4474\pm0.8918\), \(q_{\rm initial}=1.06016\), \(q_{\rm vis}=1.05002\pm0.01139\) at \(z=1145.12\), and baryon drag release at \(z=1111.69\). Errors propagate each joint input direction through a new ruler fit. Doubling the 512-interval mass table changes the absorber slope by \(4.8\times10^{-9}\), below one twentieth of its observational standard error. The fixed-mass ruler residual and its shared input uncertainty are +4.155 ± 0.903 Mpc for the high rate and +1.322 ± 1.989 Mpc for the red-giant rate. Profiling the nonlinear equality \(h r_d(\mathrm{controls})=(h r_d)_{\rm galaxy}\) gives minimum external penalties 19.56 and 0.42 respectively. The two strength forecasts consume the same galaxy measurement. [Reproduction and input displacements](calibrate.py) · [Machine-readable results](forecast.json)

## How much could still be present?

Let \(\mu=m_p/m_e\). The frequency sensitivity \(K_i=d\ln\nu_i/d\ln\mu\) applies to differences between lines, with any common frequency factor absorbed by the redshift intercept. In a remote absorber \(\ln(\mu_z/\mu_0)=-\ln q(z)\). Positive apparent velocity is a redshift, so the coefficient of \(K_i\) in \(v_i/c\) is \(S=-\ln(\mu_z/\mu_0)=+\ln q(z)\) to first order. Scoring the measured coefficient in equation 4 keeps the sign explicit. Extending the laboratory sensitivities as constant logarithmic slopes gives this relation exactly for log redshifts. For the measured few-km/s velocities the log conversion is negligible. The percent-scale trial extrapolates the molecular response, whose coefficients the authors estimate to within 5% near today's mass. The independent satellite failure requires no molecular extrapolation. Spatial environmental variation in the absorber relative to the laboratory is assumed negligible. [ALMA equations 1 and 4, Tables 2–3 and Appendix D](https://arxiv.org/pdf/2105.08015)

The primary statistic uses the quoted regression uncertainty, already enlarged by residual scatter. Its signed prediction minus measurement is \(+0.00303246\), against combined uncertainty \(0.00064826\) from the measurement and the external cosmological fit. The constant reference residual is \(+1.8\times10^{-7}\). The 22-line reconstruction uses quoted velocity and rest-frequency errors, an intercept, observing day and lower-level energy. Repeating the six B4 laboratory frequency offsets coherently gives the shared-frequency sensitivity in the study. The background source changed during the 38-day span. The fitted drift is −8.05 m/s per day. [Published observations and fits](https://doi.org/10.1051/0004-6361/202140531) · [Transcription and reconstruction](records.py)

For a bound independent of the detailed return path, allow \(|S|\le (1.8+1.96\times1.2)10^{-7}\) in the direction of a residual high mass. Use the less restrictive sign of the central measurement. For \(0\le x<1\), \(\exp(x)-1\le x/(1-x)\). Divide this upper bound on the remaining excess by the earlier step trial’s lower excess \(1.04982455-1.96(0.01133376)-1\). This gives \(1.504\times10^{-5}\) of the original excess. Two one-sided 97.5% Gaussian allowances give at least 95% joint coverage within the assumed likelihoods. This bounds the net excess at the observed epoch. Interpreting it as completed return requires a monotone history, fixed proton mass and conserved electron count. [Rational calculation](records.py)

## What an Earth satellite adds

For neutral matter write \(f_A=\partial\ln M_A/\partial\ln m_e\). With fixed nuclear masses, fixed electric coupling and electronic binding \(B_A\) proportional to \(m_e\), \(f_A=(Z m_e-B_A)/M_A\) in energy units. The flight alloys have 0.46061 and 0.40357 electrons per u. Their measured atomic shell sums increase the charge difference to 0.0000334012. The nominal Earth source uses 0.4870 electrons per u. The static scalar Green function gives an attractive force \(2\beta^2 f_E f_A\) times the Newtonian force in the reduced Planck normalization. For an unscreened scalar with range large compared with Earth's radius and the satellite orbit,

\[
 \eta_{\rm Ti,Pt}=\frac{2\beta^2 f_E(f_{\rm Ti}-f_{\rm Pt})}
 {1+\beta^2 f_E(f_{\rm Ti}+f_{\rm Pt})}.
\]

The published satellite value gives a positive upper endpoint \(3.882\times10^{-15}\) after combining statistical and systematic errors in quadrature. This gives \(|\beta|\le0.0004664\) at the nominal charges. The ruler-calibrated value predicts positive Ti-minus-Pt acceleration. Opposite choices for the sign of \(\beta\) give the same reading. The workspace reuses its flight result and published ionization sums. The same experiment has one entry in the measurement census. [Mission result](https://arxiv.org/abs/2209.15487) · [Earth and flight composition](https://arxiv.org/pdf/1712.00856#page=6) · [Electronic shell sums](../../../../../gravity/material_universality/charged_binding/README.md) · [Scalar charge formalism](https://arxiv.org/abs/1007.2792)

There is a wider constraint even for a scalar with an arbitrary nonnegative potential and arbitrary initial velocity. For a flat expanding background with positive remaining densities, kinetic energy \(\dot\phi^2/2\le3M^2 H^2\) implies \(|\Delta\ln m_e|\le\sqrt6|\beta|\ln(1+z)\). It also follows by summing that local excursion allowance on any finite partition. For a mass at least 2.76% higher by \(z\le1500\), the exact rational log enclosures imply \(\eta_{\rm Ti,Pt}>3.64\times10^{-14}\). This uses a lower effective Earth charge of \(0.46\,m_e/{\rm u}\) and drops the alloy binding correction in the conservative direction. This lower prediction already exceeds the flight allowance ninefold. The premises include homogeneous cosmological evolution, constant logarithmic coupling, electron-only charges and unscreened terrestrial range. A field whose sensitivity vanishes today, a screened force or other varying masses requires a new calculation. [Finite enclosure](bounds.py) · [Quadratic field alternatives](https://arxiv.org/abs/2405.10358)

## Reproduce the ruler fit

From the project root, prepare a separate checkout with a C/C++ toolchain, NumPy and SciPy. The patch specializes that executable for background and thermodynamics runs with an electron-history table. Use the unmodified solver for the earlier step and polarization experiments.

~~~sh
git clone https://github.com/lesgourg/class_public.git build/scalar-class
git -C build/scalar-class checkout --detach 3ad9caf3f9425cc7d6e17298e82c5b7b61f7bee3
git -C build/scalar-class apply ../../cosmology/expansion_rate/acoustic/recombination/scalar/class-history.patch
make -C build/scalar-class -j4 class
python3 -m cosmology.expansion_rate.acoustic.recombination.scalar.calibrate build/scalar-class/class build/scalar-runs build/scalar-forecast.json
python3 -S -m cosmology.expansion_rate.acoustic.recombination.scalar.contact
python3 -m cosmology.expansion_rate.acoustic.recombination.scalar.plot build/scalar-history.png
~~~
