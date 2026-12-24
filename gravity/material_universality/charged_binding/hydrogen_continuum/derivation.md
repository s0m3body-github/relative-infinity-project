# From a detected photon to the work of separating hydrogen

## Energy thresholds and local clocks

Prepare ground-state H, separated \(p+e^-\) at zero relative kinetic energy, or hydrogen excited by a 1S–6P photon. Let \(I\) be the energy of the second preparation relative to the first, and \(C_6=h\nu_{16}\) the energy of the third. Define \(r=I/C_6\) in the material rest frame. The actual event records here are many detected photons in solar spectral windows and laboratory transmitted intensities. A reversible transport of a tagged atom between the two sites is an inference from energy conservation.

For an isolated bound upper level of excitation \(B\), emission to 1S obeys \(h\nu_b+E_{\rm rec}=B<I\). For capture of a free electron into 1S in the incoming centre-of-momentum frame, \(h\nu_c+E_{\rm rec}=I+K\), \(K\ge0\). Vacuum photon momentum is \(h\nu/c\). At 13.6 eV the recoil \(E_{\rm rec}\simeq(h\nu)^2/(2m_Hc^2)\) is about \(10^{-7}\) eV. Ignoring recoil to this order and measuring wavelengths through a common multiplicative transfer gives the closed enclosure

\[
 \frac{\lambda_6}{\lambda_b}\ \le\ r_\odot\
 \le\ \frac{\lambda_6}{\lambda_{\rm blue,min}}.
\]

For the upper limit take the largest energy a genuine hydrogen recombination photon could have in the assigned band. Picking the band's red edge would require evidence of a recombination photon there. The reference transition also has recoil and unresolved structure. A conservative fractional allowance of \(2\times10^{-8}\) covers the recoil of a reference and signal photon at these energies. Spin structure, atmospheric line formation and detector redistribution require their own allowances. [Observed continuum band](https://doi.org/10.1086/313151) · [Solar continuum formation analysis](https://doi.org/10.1051/0004-6361:20053431)

Let \(p\) bound the wavelength assignment error of each of the three features. Let \(d\) bound the relative multiplicative energy correction to either photon/reference ratio, and \(e\) a further fractional recoil allowance. In the lower expression use \((\lambda_6-p)/(\lambda_b+p)\,(1-d)(1-e)\). In the upper expression use \((\lambda_6+p)/(\lambda_{\rm blue,min}-p)\,(1+d)(1+e)\). A bounded net plasma correction in energy units then subtracts or adds its equivalent in clock units. For a relative speed bounded by \(\beta c\), \(d=\beta/(1-\beta)\) encloses both longitudinal Doppler factors. One can instead supply a directly calibrated differential energy-transfer bound. An interval from a numerical enclosure is conditional on the supplied experimental allowances. [Exact rational calculation](transport.py)

Different formation layers require care. If the reference calibration bounds the *local* clock at both emitting sites and the corrected material ratio is a continuous function of potential through the sampled layer, the inequalities still constrain the ratio **somewhere in that layer**. One site has \(r\ge L\), another has \(r\le H\), with \(L\le H\). Either an endpoint already lies in the interval or continuity supplies a crossing. Specifying a particular height requires a common emitting region or a bound on variation across it. Arbitrary plasma-dependent clocks at unrelated sites remove this conclusion.

Intensity by itself also has a degeneracy. On a window strictly above threshold, a thermal free–bound continuum can contain a factor \(A\exp[-(h\nu-I)/(kT)]\). Raising \(I\) by \(\delta\) while reducing \(A\) by \(\exp[-\delta/(kT)]\) preserves the whole curve if the remaining spectral factor is held fixed and the window stays above threshold. Bound lines and the independently designated continuum band make the reported inequalities meaningful. An untagged continuum mixed with arbitrary foreground allows all registered blue counts to be assigned to that foreground. In that case the upper bound on \(I\) disappears. The absence of a hard step at 911.75 Å supplies no precise threshold measurement. [Spectra and background controls](README.md#what-the-two-solar-spectra-measure)

## What the material law predicts

For the project's static charged-matter Hamiltonian in optical coordinates, subtract isolated rest energies and write \(H_N=T/N+\zeta V\), where \(V\) is Coulomb, \(N\) is the local lapse relative to the time coordinate, and \(\zeta\) is the electromagnetic strength in these coordinates. Dilation of relative coordinates by \(1/(N\zeta)\) gives \(T\mapsto(N\zeta)^2T\), \(V\mapsto N\zeta V\). The complete dilated operator scales by \(N\zeta^2\). The minimum relative kinetic energy for infinitely separated charges is zero. Consequently both the separation work and the excitation gap scale by \(N\zeta^2\). Their gross ratio is \(36/35\). This result assumes the same physical masses, charges and zero threshold in the three preparations, with negligible radiation back-reaction. [Charged-matter action and dilation](../derivation.md)

The executable calculation evaluates kinetic and potential expectation values separately for the 1S and 6P orbitals, once at the laboratory lapse and once at the solar lapse. The suite uses \(\zeta=1\). Both calculations use the measured terrestrial ratio to calibrate fine structure and assume common transport for the small corrections. Conventional local atomic physics in GR gives the same transported ratio. The pure Coulomb ratio would also survive an arbitrary common strength scaling \(\zeta(N)\) at this order, even while the absolute separation work changed. A comparison with a clock of independently known material response is essential for constraining that direction. [Finite level calculation](transport.py) · [Terrestrial optical and caesium comparison](../hydrogen_height/README.md)

A different freedom was exhibited by the six-term signed radial potential in the dated 8D study. Its 1S, 2S, 6P and 8D first-order diagonal energy shifts coincide. Its hyperfine change vanishes and its potential tends to zero at separation. Then \(\delta C_6=0\) while \(\delta I\ne0\), so \(\delta r/r=\delta I/I\). The exact existing rational weights give a gain of one in the reproduction. The data bound the *finite observable*. Extending first-order sensitivity to a finite change of the perturbation amplitude requires control of higher-order level shifts and continued bound-state identification. [Original signed interaction](../rydberg_transport/derivation.md) · [Gain calculation](records.py)

## Reversible work and passive gravitational mass

Assume slow transport, a conservative time-independent external field, the same receiver time for both preparations and no uncontrolled material or radiation exchange. Their coordinate energies at rest are \(NI\) and \(NC_6\). Compare separation with an ensemble carrying \(q=r_\oplus\) reference excitations per separated atom, matched in energy at the laboratory. The difference in externally supplied reversible work, for transport from Earth to the solar site, is exactly

\[
 W_{\rm sep}-q W_6=N_\odot C_{6,\odot}(r_\odot-r_\oplus).
\]

This identity permits arbitrary variation between the endpoints. Expressing the answer in terrestrial-clock eV removes the factor \(N_\odot C_{6,\odot}/C_{6,\oplus}\). With terrestrial clock normalization \(N_\oplus=1\), the 1999 interval is −0.03338 to +0.03408 eV in those units. An actual transported atom, or the gravitational field created by the ionized products, has a different experimental record.

Write \(u=(\Phi-\Phi_\oplus)/c^2\), \(g(u)=r(u)/r_\oplus\), \(g(0)=1\), and \(\Delta u<0\). The measured finite coefficient is \(S=[g(\Delta u)-1]/\Delta u\). For a potential-dependent law under the conservative assumptions, mean excess passive mass is reversible excess work divided by \(\Delta\Phi\). Its value in H-atom masses **after division by the endpoint coordinate-clock factor** is \(S\,I_\oplus/(m_Hc^2)\). For 1999 this gives **−1.72 to +1.68 × \(10^{-5}\)** H-atom masses. The terrestrial mass-energy fraction of the binding is \(1.45\times10^{-8}\). The local force difference at the terrestrial matching point instead contains \(g'(0)\). This conversion uses external solar potential and a common time coordinate. For a law that couples to total Newtonian potential, the Earth's surface potential also enters the comparison at about \(7\times10^{-10}c^2\). Dependence on plasma density or composition can mimic potential dependence.

To see precisely what remains free, take any allowed \(S,\ d=\Delta u\) and arbitrary real \(a\). Put \(t=a u(1-u/d)\) and

\[
 g_a(u)=(1+Su)(1+t+t^2).
\]

The ratio stays positive between the endpoints whenever \(1+Sd>0\). Every member has the same two endpoint values and \(g'_a(0)=S+a\). If independent physics establishes \(\lvert g''\rvert\le K\) throughout the interval, integration gives \(\lvert g'(0)-S\rvert\le K\lvert d\rvert/2\), sharp for quadratics. A numerical \(K\) requires independent physics or measurements. This separates a finite material-work measurement from the local acceleration problem. [Endpoint family and curvature enclosure](transport.py)

A unit differential coefficient at the solar baseline would shift the edge relative to the clock by **0.00193 Å**, equivalent to about **28.7 μeV**. The cleanly assigned solar bound and continuum features are separated by several ångströms. A terrestrial test can instead compare an independently energy-calibrated H ionization threshold against the same optical transition near perihelion and aphelion, including the photon or electron energy distribution, Stark fields, recoil, frequency reference and dates. Over the Earth's annual \(\Delta u\simeq3.3\times10^{-10}\), a coefficient of \(10^{-3}\) would shift the 3.288 PHz threshold by about **1.1 kHz** relative to the matched reference. A pooled high-Rydberg frequency without acquisition potentials has no such baseline. [Previous dated laboratory analysis and available calibration records](../hydrogen_height/README.md)

## Finite calculation of the absolute photoionization strength

Use the reduced Bohr radius \(a_\mu=\hbar/(\mu c\alpha)\) and reduced atomic units. Let \(s=k^2=\lambda_{\rm limit}/\lambda-1\). The electric dipole couples the ground reduced radial function \(u_{1s}=2r e^{-r}\) to a continuum \(p\) wave. For energy normalization \(u_{E1}=\sqrt{2/(\pi k)}F_1(-1/k,kr)\). Its regular expansion \(u_{E1}=A r^2\sum_m a_m r^m\) follows from the radial equation \(u''+[k^2+2/r-2/r^2]u=0\). Unit continuum flux fixes

\[
 A^2=\frac{4(1+s)}{9(1-e^{-2\pi/k})},\qquad
 a_0=1,\quad a_1=-\tfrac12,\quad
 a_m=-\frac{2a_{m-1}+s\,a_{m-2}}{m(m+3)} .
\]

Continuum normalization and the electric-dipole coupling are physical inputs shared with the reference. The finite prescription certifies the radial evaluation for this interaction. [Coulomb function convention and normalization](https://dlmf.nist.gov/33.2) · [Hydrogenic continuum calculation](https://doi.org/10.3390/atoms9040073)

The dipole integral is \(D=2A S\), where \(t_m=(m+4)!\,a_m\), \(S=\sum_m t_m\), and

\[
 t_0=24,\quad t_1=-60,\qquad
 t_m=-\frac{2(m+4)}{m(m+3)}t_{m-1}-s\frac{m+4}{m}t_{m-2}.
\]

Both coefficient magnitudes are nonincreasing with \(m\). Their sum \(q_m\) approaches \(s<1\). After retaining terms through \(m-1\), let \(M=\max(|t_{m-1}|,|t_{m-2}|)\). When \(q_m<1\), the next two terms are at most \(q_m M\), the following pair at most \(q_m^2 M\), and every finite extension of the sum differs by at most \(2Mq_m/(1-q_m)\). Once \(q_m\) stays below a fixed number less than one, this bound tends to zero. This proves termination for every positive tolerance on the stated domain and absolute integrability of the termwise radial moments. All 19 measurements have \(s<0.5\).

With the angular factor for an unpolarized 1s state, the cross section is \((4\pi^2\alpha/3)a_\mu^2(1+s)D^2/2\). After cancellation of \(\pi^2\) it evaluates to

\[
 \sigma_{\rm finite}=
 \frac{8}{27\alpha}\left(\frac{h}{\mu c}\right)^2
 \frac{(1+s)^2 S^2}{1-e^{-2\pi/k}}.
\]

The computation encloses the radial moment to width \(10^{-11}\), encloses the Coulomb exponential by rational range reduction and outward rounding, and converts square metres to megabarns with \(1\ {\rm Mb}=10^{-22}\ {\rm m}^2\). The reported table uses 20–110 as final polynomial orders. The largest numerical enclosure width is \(2\times10^{-10}\) Mb. Physical constants and the wavelength calibration remain separate from this arithmetic bound. [Implementation](atomic.py)

The reference independently evaluates

\[
 \sigma_{\rm Stobbe}=\frac{512\pi^2}{3}\alpha a_\mu^2
 (1+s)^{-4}\frac{\exp[-4\arctan(k)/k]}{1-e^{-2\pi/k}} .
\]

At threshold the ratio \(\arctan(k)/k\) tends to one, \(e^{-2\pi/k}\) tends to zero and the radial moment tends to \(12e^{-2}\). The calculations agree with each other at the measured wavelengths while sharing a 0.693 Mb deficit against the 712 Å reading. This discrepancy enters the laboratory response test separately from the solar energy inequalities. [Independent analytical dipole expressions](https://doi.org/10.1103/PhysRevA.42.1313) · [Experiment](https://ntrs.nasa.gov/citations/19750021904)
