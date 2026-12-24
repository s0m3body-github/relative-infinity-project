# A hydrogen transition that separates two local energy responses

## Energy sign and reference

Use the proper time read by the laboratory clock. Write the solar-potential difference from 1 AU as \(u=(GM_\odot/\mathrm{AU}c^2)(1-\mathrm{AU}/r)\). A universal clock factor multiplies the hydrogen energy gap and the local reference frequency equally. At fixed local atomic strengths their ratio therefore has zero potential slope. For a test of additional material response, take the dimensionless radial Hamiltonian \(H_0+\lambda W\) in reduced Hartrees, \(W=\sum_j c_j e^{-b_jr}\), with \(r\) in reduced Bohr radii. Let \(w_{n\ell}=\langle n\ell|W|n\ell\rangle\) and \(T=-2w_{10}\). The perturbation vanishes at infinite separation. To first order the fractional ground-state ionization change is \(T\lambda\). We set \(\lambda=\beta u/T\), so β parametrizes a ground-ionization derivative at 1 AU. The experiment directly measures an RF frequency ratio. Converting its slope into β requires a specified \(W\) and a stable frequency reference. [Earlier finite radial integrals and six coefficients](../rydberg_transport/response.py)

For York, the radiated energy is positive from 2S(F=0) down to 2P₁/₂(F=1). Let \(H_S,H_P\) be the positive F=1 minus F=0 hyperfine splittings in frequency units. Spin degeneracies 1 and 3 give
\[
\nu_Y=(E_{2S,\mathrm{cent}}-E_{2P_{1/2},\mathrm{cent}})/h-(3H_S+H_P)/4.
\]
The observed line has frequency 909.8717 MHz. With fixed spin structure the absolute shift is \(\Delta\nu_Y=G\nu_I\beta\Delta u\), where
\[
G=\frac{2(w_{20}-w_{21})}{T}=130.0744009446\ldots.
\]
Here \(\nu_I\) is the same ground-centroid frequency used to normalize the earlier ionization study. The unperturbed Schrödinger 2S–2P degeneracy is lifted by the measured atomic structure. A central perturbation preserves angular momentum, so the two first derivatives are diagonal within that degeneracy. This calculation predicts a change of the pre-existing gap. [York measurement](https://doi.org/10.1126/science.aau7807) · [Radial response and normalization](response.py)

For a conservative adiabatic work law, take a locally matched reference energy \(h\nu_R=h\nu_Y\) at the chosen epoch. If the measured relative logarithmic slope is \(K=d\ln(\nu_Y/\nu_R)/du\), the anomalous passive mass difference is \(h\nu_Y K/c^2\). The common metric contribution cancels between matched energies. We divide by the ground-state hydrogen mass, computed from the proton and electron masses and ground binding. The same relation can be applied directly to the fitted frequency slope without choosing an orbital profile. The 2P state is unstable. This energy derivative is a conditional inference for a prepared excitation and a local frequency reference. [Numerical conversion](records.py) · [Conservative work for the earlier optical excitation](../rydberg_transport/derivation.md)

## Two orientations, one line centre

Let \(f_i\) be an applied frequency and \(\phi_0,\phi_\pi\) the two orientation phases. A common instrumental phase \(C(f_i)\) drops out of \(y_i=(\phi_0-\phi_\pi)/2\). With independent archived errors in the two spectra, \(w_i=4/(\sigma_{0i}^2+\sigma_{\pi i}^2)\). For \(y_i=S(f_i-f_z)\), weighted regression gives
\[
S=\frac{\sum w_i(f_i-\bar f)(y_i-\bar y)}{\sum w_i(f_i-\bar f)^2},\quad
f_z=\bar f-\bar y/S,\quad
\sigma_{f_z}^2=\frac{1/\sum w_i+(f_z-\bar f)^2/\sum w_i(f_i-\bar f)^2}{S^2}.
\]
This reproduces the published conditional statistical errors. A reversal-odd change of phase displaces the fitted centre. In the 18 V/cm setting the mean slope is about 0.098 mrad/kHz, so the March-to-May discrepancy from zero corresponds to roughly 0.65 mrad. The positive target would require a change of about 6.6 mrad between those two epochs to reconcile it with the measured centre. The experiment monitored phase and modelled crosstalk. Its archive permits an independent repeatability check but does not publish an epoch-by-epoch residual reversal-odd phase. [York thesis, §§3.8 and 4.1](https://yorkspace.library.yorku.ca/items/82896308-be61-4d62-a56e-3759e22575d5) · [Reconstruction](spectra.py)

For each pair define \(x_i=G\nu_Iu_i\) in kHz per unit β. With a free origin for hardware group \(g\), subtract its weighted means from \(x_i\) and \(f_{z,i}\), then fit the common slope. Information on β is \(\sum_i w_i(x_i-\bar x_g)^2\). Fitting a second predictor uses the same weighted projection on both columns. A separate constant per installation makes the short intervals within a single installation carry the fit. Two preselected field settings span more than one month. Their March calibrations and later measurements supply the three direct differences. No potential or theoretical residual is used to pair scans or decide membership. Their two-field difference additionally removes a common return offset in kHz. A field-dependent residual phase or change in light shift can alter that difference. [Full fits and covariance](data/results.json)

## The change in hyperfine structure

At leading nonrelativistic magnetic order and fixed magnetic moments, the S-state splitting is proportional to the contact density. In 2P the orbital and spin-dipole terms have the same radial factor \(\langle r^{-3}\rangle\). Both change when a central potential deforms the orbit. We compute their derivatives before transferring the York measurement to ionization. The inputs are \(H_S=177.55683887\) MHz measured by Colorado and \(H_P=59.22(14)\) MHz measured by Lundeen and colleagues. [2S splitting](https://doi.org/10.1103/PhysRevLett.130.203001) · [2P splitting](https://doi.org/10.1103/PhysRevLett.34.377)

A fixed-energy Coulomb Sturmian basis gives an explicit solution of the first-order radial equation. Put \(a=2\ell+1,\ p=n-\ell-1,\ x=2r/n\), and \(v_k=x^{\ell+1}e^{-x/2}L_k^a(x)\). Direct substitution into the radial Schrödinger equation yields
\[
(H_0-E_n)v_k=(k-p)v_k/(nr),\qquad
\int v_kv_j\,dr/r=N_k\delta_{kj},\quad N_k=(k+a)!/k!.
\]
The radial norm of \(v_p\) in \(dr\) is \(I=n^2 N_p\). Let \(J_k(b)=\int v_k v_p e^{-br}\,dr/N_k\) and \(w=J_p(b)/n^2\). The correction to the normalized radial state is \(I^{-1/2}\sum d_kv_k\), where
\[
d_k=-n[J_k(b)-wJ_k(0)]/(k-p)\quad(k\ne p),\qquad
d_p=-\sum_{k\ne p}d_kN_k J_k(0)/I.
\]
The Laguerre recurrence makes \(J_k(0)=n[(2p+a+1)\delta_{kp}-(p+1)\delta_{k,p+1}-(p+a)\delta_{k,p-1}]/2\), so the normalization correction has at most two nonzero terms. For S states \(v_k/r\) at zero is proportional to \(k+1\). For 2P the normalized cross integral with \(r^{-3}\) is also proportional to \(k+1\), because \(\int x e^{-x}L_k^3(x)\,dx=k+1\) over the positive half-line. The fractional magnetic derivative in each covered state is therefore \(D=2\sum (k+1)d_k/(p+1)\). [Finite implementation](spin.py)

For \(s=1+bn/2\) and \(q=(s-1)/s\), the Laplace transform of \(x^ae^{-sx}L_k^a(x)\) integrated over positive \(x\) is \(N_k q^k/s^{a+1}\). Differentiating once gives the radial overlap for \(p=0\). For \(p=1\) use \(L_1^a=a+1-x\) and the first two derivatives. In each case \(J_k(b)=q^k M(k)\) with a polynomial of degree at most two. Divide \((k+1)M(k)\) by \(k-p\). The quotient sums through three geometric moments. The remaining series is
\[
\sum_{k\ne p}\frac{q^k}{k-p}=\sum_{k=0}^{p-1}\frac{q^k}{k-p}+q^p\log s.
\]
For each rational rate the only nonrational expression is this logarithm. The code encloses it to width below \(10^{-28}\) by finite range reduction and an outward-bounded series. The independent 1S contact formula agrees on single exponentials, and the original six-term perturbation cancels the 1S contact derivative exactly. [Logarithm certificate](../../../../foundations/finite_math/relative_infinity_toolkit_v02.py) · [Independent 1S calculation](../hydrogen_height/derivation.md)

For the six-term potential, \(D_{2S}=+9.1250140\times10^{-7}\) and \(D_{2P}=-5.4888400\times10^{-7}\) per unit \(\lambda\). The total first-order gain is
\[
G_Y=G-\frac{3H_SD_{2S}+H_PD_{2P}}{4\nu_I T}=130.07473253\ldots.
\]
Moving the independently measured 2P splitting through one standard error changes the gain by \(5.7\times10^{-8}\). The statistical fits use the orbital convention to preserve the earlier definition. Including this explicit magnetic response rescales β by 0.99999745. Relativistic and radiative responses of a specific microscopic interaction, changes in magnetic coupling constants and nuclear structure could give additional terms. [Magnetic and orbital results](data/results.json)

## Finite strength and ground-state binding

The small number \(T=-1.0400085\times10^{-10}\) arises from cancellations among six radial terms. A small β alone does not ensure a linear approximation at experimental strength. Fix \(\lambda=0\) at 1 AU. With \(|u|\le1.7\times10^{-10}\) and \(|\beta|\le0.001\), the specified model has \(|\lambda|\le0.001635\). The interval covers the 2018 terrestrial apsides. The reduced radial Hamiltonian in each fixed angular momentum sector has an isolated eigenvalue and \(\|W\|\le M=\sum|c_j|=1\). Write \(P=|n\ell\rangle\langle n\ell|,\ Q=1-P,\ A=Q(H_0-E_n)Q,\ b=QW|n\ell\rangle\). If the eigenvalue changes by \(\delta\), the scalar Schur complement gives
\[
\delta=\lambda w-\lambda^2\langle b,(A+\lambda QWQ-\delta)^{-1}b\rangle.
\]
The eigenvalue displacement obeys \(|\delta|\le|\lambda|M\). The distance to the next level of hydrogen in this radial sector is \(g=[n^{-2}-(n+1)^{-2}]/2\), smaller than the distance to any lower level or to the continuum. For \(2|\lambda|M<g\), the error from dropping the second term is bounded by
\[
|\delta-\lambda w|\le\lambda^2\frac{\langle W^2\rangle-w^2}{g-2|\lambda|M}.
\]
The variance is an exact finite double sum at rates \(b_i+b_j\). Summing the two level bounds and the two epoch bounds gives **4.3171 kHz** as a rounded-up allowance for the York orbital frequency change. Earth’s distance and the RF apparatus enter separately. [Rational variance and gap checks](finite.py)

For the ground state, \(A\ge(3/8)Q\) allows a much tighter bound. Use the trial functions \(\psi_{1s}(1+tr)e^{-tr}\) at \(t=1/2,1\), the six original rates and the five adjacent midpoints. The action of \(H_0-E_1\) on each trial is \(\psi_{1s} e^{-tr}[3t^2/2-t^2(1+t/2)r]\). The source is \(\psi_{1s}(W-w)\). Minimize \(\|b-A\chi\|^2\) on this finite span using rational matrix elimination. The ground projection of \(\chi\) drops out. With \(L=2\langle b,\chi\rangle-\langle\chi,A\chi\rangle\), completion of the square yields
\[
L\le B=\langle b,A^{-1}b\rangle\le L+\|b-A\chi\|^2/(3/8).
\]
The resulting enclosure is \(2.77048168\times10^{-10}<B<2.77048453\times10^{-10}\). Quadratic-form order bounds the perturbed resolvent contribution by \(\lambda^2 B/[1-2|\lambda|M/(3/8)]\). This gives a two-epoch ground ionization allowance below **9.83 Hz** on the project's frequency scale. No infinite-basis truncation or measured line centre is used for this bound. A different physical zero for the perturbing strength changes the allowed interval of \(\lambda\). [Finite certificate and reproducible trial functions](finite.py)

## An interaction that survives York

Use seven rates \(b_j=2(3/2)^j-2\), \(j=2,\ldots,8\). The differences for the three optical intervals, the rational and logarithmic parts of the 1S contact derivative, and \(w_{20}-w_{21}\) form six rational rows. The last row is new. The signed cofactors, normalized to unit sum of absolute weights, null all six rows. Call the resulting potential \(V\) and the original six-term potential \(W\). We find \(T_V=-5.06467593\times10^{-13}\ne0\). The orbital York gain of \(V\) is zero, while its leading magnetic contribution gives \(G_{Y,V}=-0.00563418\). [Exact weights](data/results.json) · [Null calculation](response.py)

Let \(L(V)\) and \(L(W)\) be their full first-order York frequency changes per unit strength at the fixed spin couplings above. Then \(V_*=V-[L(V)/L(W)]W\) cancels York as well as the earlier optical and maser rows. Its threshold response is \(T_V[1-G_{Y,V}/G_{Y,W}]=1.000043315\,T_V\ne0\). Its 1S–3S orbital gain is **60.08019**. This construction establishes an infinitesimal ambiguity. The finite-strength certificate in this study covers the original six-term model. Establishing a comparable finite-amplitude domain for \(V_*\), and including the 3S spin response for resolved optical data, are separate problems. [Spin-corrected null and complementary optical transition](optical.py)
