# Separation work, the field calibration and a local clock

## What the observer measures

Prepare a neutral hydrogen atom in a terrestrial lab, interrogate a transition and register the surviving atom or ion. The probe cycles between preparation and detection can be compared with the local frequency reference. In the static weak-field reduction the coordinate energy of a Coulomb state is \(N(T+V)\), where \(N=d\tau/dt\). Evaluating kinetic and electric work on the rescaled orbital gives this same common factor for each level. The local reference accumulates \(N\nu_{\rm ref}\,dt\) cycles. Thus a change in the common lapse cancels from local ratios. The alternative studied here adds \(uW(r)\) to the local Hamiltonian, with \(u=\Delta\Phi_\odot/c^2\), \(r\) in reduced Bohr radii, and \(W(\infty)=0\). The observer and both clocks move with the lab. Ordinary motion, line shifts and field calibrations enter the experimental reduction. [Local action and binding study](../README.md) · [Solar-potential convention](../hydrogen_height/README.md)

Let \(J\) be the ionization frequency from \(2S(F=1)\), \(H_2\) the upper-minus-lower hyperfine splitting of 2S, and \(A,B\) the 1S–2S and 2S–6P centroid frequencies. Degeneracies 1 and 3 place \(2S(F=1)\) at \(+H_2/4\) relative to the 2S centroid. In frequency units, the ground-centroid separation is \(I=A+J+H_2/4\), the 1S–6P clock is \(C=A+B\), and \(r=I/C\). All four inputs at each epoch must share a unit. Common multiplicative calibration cancels exactly. A measured hyperfine centroid can also be formed from both 2S preparations. A constant borrowed hyperfine interval is an additional physical assumption if the interaction changes hyperfine structure. [Measured 2S hyperfine splitting](https://doi.org/10.1103/PhysRevLett.130.203001) · [Zürich level conventions](https://doi.org/10.1103/PhysRevLett.132.113001)

For two small changes the clock-referenced frequency signal is

$$
C\,\delta r=\delta J+(1-r)\delta A-r\,\delta B+\delta H_2/4 .
$$

A common external frequency reference drops out of this combination, including an unknown reference slope if measured simultaneously. When the old caesium-relative clock slopes are carried forward across disjoint experiments, their coefficients in \(\delta\ln r\) are \(A/I-A/C=-0.02143\) and \(-B/C=-0.22857\). Combining their earlier one-standard-error values under independent transfer gives 0.003052 from these two optical terms alone. With \(A\) as the denominator, the weight of the measured 1S–2S slope is \(A/I-1\), giving 0.00000548. Transfer of the probe's clock scale and of \(H_2\) is additional. The value of \(I\) assembled from the project's nominal centroid frequencies differs from its earlier 1S hyperfine-based laboratory anchor by −76.46 Hz. Each clock cancellation uses internally consistent inputs. [Historical frequency fits](../hydrogen_height/data/results.json) · [Clock transfer calculation](records.py)

For conservative adiabatic transport with stable constituents, a change in \(I/\nu_{\rm ref}\) corresponds to different separation work at the two sites after matching the clock energy transported between them. The coefficient 0.001 would represent about \(1.45\times10^{-11}\) of one H atom's mass in excess binding weight at that slope, with the opposite sign for the bound atom relative to the separated constituents. This is a target conditional on the work law. Direct trajectories of general materials and their active gravity require further input. [Finite endpoint work identity](../hydrogen_continuum/derivation.md)

## Which states respond to the surviving interaction

Write \(w_{n\ell}=\langle n\ell|W|n\ell\rangle\). Use precisely the earlier six signed exponentials, including their ranges and normalized weights. Their rational null conditions give \(w_{1S}=w_{2S}=w_{6P}=w_{8D}\) and preserve the two tested pieces of the 1S hyperfine response. The change in the ground separation work per unit \(u\) is \(-w_{1S}\). The change in the photon energy of \(2S\to n\ell\), divided by this work, is

$$
g_{n\ell}=\frac{w_{n\ell}-w_{2S}}{-w_{1S}} .
$$

The numerator and denominator here are *energy changes*. For a circular interval we instead report its fractional response divided by the fractional ground-threshold response, as in the actual comparison of clock rates. With \(E_n=-1/(2n^2)\), this gain is \((w_{n+1,n}-w_{n,n-1})/[(E_{n+1}-E_n)(-2w_{1S})]\). For each exponential the circular radial expectation is \((1+nb/2)^{-(2n+1)}\). These identities explain how two adjacent circular states can be almost insensitive to a perturbation with a measurable optical response from 2S. All reported orbital gains use finite rational integrals before conversion for display. [Exact signed interaction](../rydberg_transport/response.py) · [Radial integrals](../dynamics.py) · [New response calculation](response.py)

For a central \(W\) confined to one \(n\) manifold its angular matrix is diagonal. The response in an arbitrary normalized state is a convex sum of the \(g_{n\ell}\), including for an incoherent mixture. The minima and maxima over \(\ell\ge1\) give the intervals in the study. Including the \(\ell=0\) entry covers every angular mixture in that shell. This result is independent of the detailed same-\(n\) level mixing, provided the measured transition remains in that manifold and the lower energy is the orbital 2S energy. [All-shell and selected-state gains](data/results.json)

For resolved parabolic states, at fixed \(n\) and \(m=|m_\ell|\), the linear Stark matrix for \(z/(3n/2)\) is tridiagonal with zero diagonal and squared off-diagonal link

$$
a_\ell^2=\frac{(n^2-\ell^2)(\ell^2-m^2)}{4\ell^2-1}
$$

between \(\ell-1\) and \(\ell\). This follows by multiplying the radial dipole integral by the \(\cos\theta\) matrix element. Signs of individual links can be fixed with basis phases. Set \(P_{m-1}=0,\ P_m=1\), and advance \(P_{\ell+1}=kP_\ell-a_\ell^2P_{\ell-1}\). The probabilities are proportional to \(P_\ell^2/\prod_{j=m+1}^{\ell}a_j^2\). The terminal equation gives \(P_n=0\) for the allowed \(k\). The mean dipole computed from adjacent amplitudes gives \(k\). The recursion implies \(P_\ell(-k)=(-1)^{\ell-m}P_\ell(k)\). **A central perturbation therefore shifts the positive and negative outer components equally at first order in this fixed-manifold linear Stark model.** Their separation calibrates the field and retains no first-order contribution from that perturbation. Their mean retains the material shift. The central line at \(k=0\) independently has zero linear dipole. Finite tests compare the link formula with the existing full radial integrals and verify both eigenvalues and probabilities. [Checks](../../../../simulator/test_seasonal_ionization.py) · [Experimental Stark Hamiltonian and field regime](https://doi.org/10.1103/PhysRevA.108.042803)

The measured spectrum also has fine and hyperfine splittings, quadratic Stark shifts, Doppler structure and finite linewidth. For two identifiable experimental branches let their local derivatives with the field be \(s_-<0<s_+\). Choosing

$$
w_-=\frac{s_+}{s_+-s_-},\qquad w_+=\frac{-s_-}{s_+-s_-}
$$

gives \(w_-+w_+=1\) and \(w_-s_-+w_+s_+=0\). The combination thus rejects a small common field error and retains a common frequency change. If the two material gains differ within known limits their weighted response also lies in those limits. The three measured finite-field secants establish the expected signs and weights on the scale sampled. An inter-epoch change in a common clock, a common lower-state shift or a branch-specific lineshape error can still mimic or modify a material signal. The fitted Gaussian doublets use separate peaks, widths and amplitudes within \(\pm14\) MHz of each branch seed. Their midpoints describe the gross spectral motion. The three scored kHz-scale differences instead use the authors' corrected centres and retain the shared low-field origin. [Recovered spectral points](data/stark_spectra.csv) · [Doublet fits](peaks.py) · [Published corrections](https://arxiv.org/abs/2309.12721)

## Eliminating the unknown Coulomb-tail amplitude

At each epoch suppose the corrected Bohr transition obeys \(\nu_n=J-R_{\rm H}/n^2+e_n\). The two measured \(F=1\) transitions at 20 and 24 give

$$
\widehat J=-\frac{25}{11}\nu_{20}+\frac{36}{11}\nu_{24}.
$$

The coefficients sum to one and cancel \(R_{\rm H}\) exactly even when it changes between epochs. A residual \(e_n=C_3/n^3\) contributes \(-C_3/21120\). An unrestricted simultaneous change of all \(e_n\) is degenerate with a shift of \(J\). Applied to the six-term interaction with arbitrary \(|m|=1\) mixtures, the combined energy gain lies between 0.87286 and 1.15218. Allowing a different \(R_{\rm H}\) at each epoch therefore need not erase the signal in this specific model. The uncertainty of the combination for covariance \(V\) is \(a^TVa\). With the two quoted dispersion errors of 3.5 and 3.6 kHz the error is 14.22 kHz assuming independent group dispersion. A common absolute frequency error is carried once, while an anticorrelated error can be amplified. [Two-colour calculation](records.py) · [Measured centres](https://doi.org/10.1103/PhysRevLett.132.113001)

## Precision when the dates become available

Suppose \(y_i=\alpha+\beta\nu_I u_i+\epsilon_i\), with independent errors of variance \(1/w_i\). Fit a free intercept. Define \(W=\sum w_i,\ \bar u=\sum w_i u_i/W\), and let \(m\) be the midpoint of the allowed potential interval of width \(\Delta u\). Then

$$
\frac{\mathcal I_\beta}{\nu_I^2}
=\sum_i w_i(u_i-\bar u)^2
=\sum_i w_i(u_i-m)^2-W(\bar u-m)^2
\le W(\Delta u)^2/4 .
$$

Balanced weight at the two endpoints attains the upper information bound. Free offsets by preparation use within-preparation sums. Allowing extra offsets, drifts or field slopes projects out additional information. If all records of a given setting come from one potential, that setting supplies zero information after fitting its own origin. With no dates, reflecting the unknown potential labels about \(m\) and reversing the sign of \(\beta\) leaves every predicted \(y_i\) invariant after adjusting the intercept. Assigning a common date removes the sensitivity altogether. Neither the order of the plotted dots nor their frequency scatter determines the seasonal coefficient. [Exact information check](response.py)

The nominal 2018 apsidal geometric ranges give \(\Delta u=3.29894\times10^{-10}\), used as a representative experimental design span. The formal per-scan errors give \(1/\sqrt W=1.645\) kHz. Adopting the published 2.4 kHz dispersion as the effective pooled standard error of a repeat campaign gives \(2\times2.4/(\nu_I\Delta u)=0.00443\) on the ground-state coefficient. The signal has been normalized to the *ground* frequency because the optical reference is fixed for this perturbation. Interpreted as a fraction of the smaller 2S ionization energy the corresponding error is 0.0177. The scan-count projections assume constant gain, balanced seasonal weight, stable reference and apparatus, and independent noise decreasing as \(N^{-1/2}\). The 1.96-error count specifies expected signal over standard error. Detection power additionally depends on the decision rule and sampling distribution. [Archived apsides](../../../../clocks/solar_potential/earth_sun.csv) · [Frequency error budget](https://doi.org/10.1103/PhysRevLett.132.113001)
