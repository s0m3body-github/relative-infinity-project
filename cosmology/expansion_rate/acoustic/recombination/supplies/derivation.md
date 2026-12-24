# Energy, phase and the accuracy of one reading

## What the light can supply

Take a finite box of volume $V$ with $N$ nonrelativistic electrons. Each transverse mode $j$ has a positive empty angular frequency $\omega_j$ and $p_j$ occupied quanta. Choose the dispersion of a dilute, cold plasma. With $g=e^2/(\epsilon_0m_e)$ the energy at specified occupations is

$$U=Nm_ec^2+\sum_j p_j\hbar\sqrt{\omega_j^2+gN/V}.$$

The extra cost of admitting a photon when one more electron is present equals the extra cost of admitting that electron when a photon is present. Both orders give the same mixed finite difference $\hbar(g/V)/(\omega_{j,N+1}+\omega_{j,N})$. It is positive and decreases with $N$. The dilute unscreened limit bounds this mode work from above at positive density at fixed occupation. There is no vacuum occupation in this thermal comparison. [Finite square-root calculation](photons.py)

For two transverse polarizations with Planck occupations, the dilute work per electron at temperature $T$ is

$$F_e(T)=\frac{2\alpha}{\pi}\frac{(k_BT)^2}{m_ec^2}\int_0^\infty\frac{x}{e^x-1}\,dx.$$

Integrating the positive exponential series gives $\sum_{n\ge1}n^{-2}$. The decreasing integral test brackets its tail after $M$ terms by $1/(M+1)$ and $1/M$. The width is $1/[M(M+1)]$, so any positive target width fixes a finite stopping count. The executable uses 256 terms, rational constants and outward bounds for $\pi$. The ordinary result uses $\pi^2/6$. This is a finite evaluation of a specified spectrum. The experiment supplies the independent check on the electron response. [Constants](https://physics.nist.gov/cuu/pdf/RevModPhys.97.025002.pdf) · [Calculation](photons.py)

Hollberg and Hall measured the $5s$ to $36s$ transition of rubidium with two laser photons. For the 876 K source and 353 K environment the light-induced *laser* shift is $0.136[F_e(876)-F_e(353)]/(2h)$. The two fitted line centers differ by +1,397 Hz. The authors report +1,400 ± 310 Hz and an unheated control of −48 ± 215 Hz. Their optical transfer includes solid angle, emissivity, mirrors, polarization and the chopper. They quote about 10% relative uncertainty and discuss additional sensitivity to focus. Their pooled slope is about 30% below nominal and reuses the apparatus. The prediction interval [1,173.639, 1,173.650] Hz describes numerical truncation alone. [Original measurements, Figs. 3–4](https://doi.org/10.1103/PhysRevLett.53.230)

When occupations re-equilibrate at fixed temperature, the measured weakly bound level shift is associated with reversible insertion work. Since the leading free-energy term is proportional to $T^2$, the corresponding change in the internal energy of the re-equilibrated system is $\Delta U=\Delta F-T\partial_T\Delta F=-\Delta F$. An independently extractable electron rest-energy deposit would require a model of its own. We give the cosmological hypothesis the entire positive work. Even this gives only $1.08324$–$1.08326\times10^{-9}$ eV at the earlier galaxy trial’s visibility temperature. The target there is 25,460 eV. If one artificially fixed the amplitude to that target, $T^2-T_0^2$ would halve the excess at $z=809.3$ and leave 1.95 ppm of it at the methanol absorber. That checks the cooling time only. [Thermal free and inertial energy](https://doi.org/10.1103/PhysRevD.40.4096) · [Rydberg free and internal energy](https://doi.org/10.1088/0022-3700/19/2/001) · [Galaxy controls](../forecasts.json)

## Which photons could pay?

Allow 2.4 quoted errors on the hot-minus-unheated contrast, adding the two errors linearly to allow arbitrary correlation. Halve the reported optical collection to 0.068 as a separate transfer sensitivity. The upper full-bath work contrast becomes $2h[1400+48+2.4(310+215)]/0.068=3.294\times10^{-10}$ eV. Under a common $T^2$ law this gives at most $5.275\times10^{-9}$ eV on allowing the visibility redshift to rise by 2.4 propagated errors. Lowering the inferred mass by 2.4 errors still requires 11,561 eV. These allowances describe the adopted measurement and calibration model. [Signed measurements and allowance calculation](records.py)

A different frequency dependence can be tested conditionally. Suppose the same unscreened nonnegative work kernel multiplies the occupation $n_T(E)$ in the atomic differential reading and in the cosmic load. Assume optical collection of at least 0.068 throughout the kernel’s support below 2.8 eV. The paper characterizes its thermal beam. Extending the collection floor across this wider range is an additional optical assumption. Also assume energy attributed to each band can be supplied by the photons present there at that epoch, in one bath without replenishment or transfers between bands.

Write $T_h,T_a,T_c$ for hot, ambient and conservative cosmic temperature. For $E\le E_1$,

$$\frac{n_c}{n_h-n_a}\ \le\ \frac{T_c}{T_h-T_a}
     \exp\!\left[\frac{E_1}{k_B}(1/T_h-1/T_c)\right].$$

Indeed $n_a/n_h\le T_a/T_h$. Factoring the exponentials in $n_c/n_h$ leaves a ratio of $1-e^{-u}$, bounded by the ratio of their arguments by concavity. Thus the low band can supply at most **8.98%** of the conservative target. At the high end, with $x=E_2/(k_BT_c)$, the fraction of total photon energy above $E_2$ is at most $15(x^3+3x^2+6x+6)/[\pi^4(e^x-1)]$. This follows by extracting $1/(1-e^{-x})$ before integrating the exponential tail. The previous energy budget, with its propagated error and the earlier photon density, requires at least $8.777\times10^{-6}$ of all photon energy. At $E_2=6$ eV the high band supplies at most **7.76%** of that deposit. At least **83.26%** must therefore come from 2.8–6 eV under these assumptions. Proof and numerical enclosures allow arbitrary nonnegative kernels inside each band. A resonant differential atomic response can change sign, and a medium can give energy to photons. Applying the criterion to either situation requires measuring its actual transfer. [Finite exponential bounds](photons.py) · [Original deposit and photon-density convention](../energy.md)

## An oscillating material exchange

In units $c=\hbar=1$ write $x=\phi/M_{\rm Pl,red}$, $s=H_0t$, $v=dx/ds$, $b=a^3$, $p=bv$ and $\kappa=m_\phi/H_0$. Let $m_e=m_b(1+dx^2/2)$ and let $e_b$ be the bare electron energy per present comoving volume in units of today’s critical density. At fixed volume the shared electron displacement energy and field energy sum to

$$E=\frac{p^2}{6b}+\frac{b\kappa^2x^2}{6}+\frac{e_b d x^2}{2}.$$

The exact fixed-volume contact rotates $(x,p/(b\omega))$ through $\omega\,\Delta s$, with $\omega^2=\kappa^2+3e_b d/b$. This single rotation conserves $E$. Between rotations, expansion at fixed $x,p$ changes $E$ by the negative of pressure work. The finite work done *by* the field as volume changes from $b$ to $b'$ is $(b'-b)[p^2/(b'b)-\kappa^2x^2]/6$. The solver expands to the geometric midpoint, rotates, and expands to the endpoint. Summing these actual work increments checks the balance independently of subtracting endpoint energies. The largest numerical imbalance on the six nominal histories is below $6\times10^{-15}$ in critical-density units. [Evolution and finite ledger](oscillator.py)

The universe is taken to be homogeneous and spatially flat with radiation, ordinary nonrelativistic matter, the scalar and constant vacuum energy. The field begins at rest at $T=10^7$ K. The initialization is after electron–positron annihilation. Normalize $m_e$ to the laboratory mass today, and reduce the cold matter by the scalar energy present today so that total $\Omega_m$ remains fixed. The resulting electron history, total scalar energy, pressure and its derivative enter the background and HyRec calculation. For each of six specified $(m_\phi,d)$ pairs we solve for the initial displacement that gives $r_{\rm drag}=100(hr_d)/H_0$ with $hr_d=101.54$ Mpc. Refit after both one-standard-error displacements on each of eight covariance axes, including the DESI anticorrelation of −0.92. Smooth amplitudes and envelopes receive first-order propagated errors. The expansion-rate scan propagates the actual phase, holding the other external inputs fixed. [Paired inputs and solver](fit_oscillator.py) · [Earlier sound-distance calibration](../../README.md)

For the fast $d=16$ case the field holds $2.8805\times10^{-5}$ per comoving volume at visibility and $8.0334\times10^{-4}$ today. Electrons return $1.0240\times10^{-6}$. The signed expansion work by the field is $-7.7351\times10^{-4}$ in the same units. The sum of the initial field energy and electron work less the signed expansion work gives the present energy. This is a balance in a specified expanding volume. The background pressure term and the independently displaced field account for almost the entire final inventory. [Numerical ledger for every benchmark](oscillator-results.json)

There is a simple analytic reason that speeding up the field often fails to remove its late matter. For a subdominant free field in a matter-dominated background, $u=m_\phi t$ and $x=x_i\sin u/u$ give enclosures at any positive $u$,

$$\frac{\rho_\phi}{\rho_m}=\frac{3x_i^2}{8}
 \left(1-\frac{\sin 2u}{u}+\frac{\sin^2u}{u^2}\right).$$

The bracket differs from one by at most $1/u+1/u^2$. If the initial electron excess is $A_i=d x_i^2/2$, the limiting fraction is $3A_i/(4d)$ for this dust calculation. Radiation, coupling, curvature of the potential and the field’s contribution to expansion have to be specified for a quantitative prediction. The six-run table includes radiation, the quadratic material term and field feedback. The published coupled calculations also identify the degeneracy between field abundance, incoming displacement and electron coupling. [Analytic and numerical checks](oscillator.py) · [Original coupled-field study](https://arxiv.org/abs/2405.10358)

## How much phase does the clock need?

At an epoch with field energy density $\rho_\phi$ in critical units, $\kappa^2x^2+v^2=6\rho_\phi$. Write $A=3d\rho_\phi/\kappa^2$. The electron excess above its bare mass lies in $[0,A]$. Hydrogen absorption measures the change in $\mu=m_p/m_e$. Holding $m_p$ fixed gives the exact envelope $-A_z/(1+A_z)\le\Delta\mu/\mu\le A_0$ for given endpoint energies. Widening both ends by 1.96 propagated calibration errors gives [−0.19924, +0.00140] ppm for J1443+2724. Omitting the phase and predicting zero costs less than 0.20 ppm under this allowance. The clock uses $d\ln(\nu_{\rm E3}/\nu_{\rm Cs})/dt=-d\ln m_e/dt$ in the leading mass response, with fixed $\alpha$, proton mass and nuclear moments. We assume the local field follows the homogeneous solution and neglect small atomic reduced-mass corrections. [Molecular record](https://arxiv.org/abs/1501.05533) · [Optical and microwave clock record](https://arxiv.org/abs/2010.06620)

Choose the present ellipse angle $\theta$ so that $x=\sqrt{6\rho_0}\cos\theta/\kappa$ and $v=\sqrt{6\rho_0}\sin\theta$. The signed drift is $S(\theta)=-D\sin(2\theta)/(1+A_0\cos^2\theta)$ with $D=3d\rho_0H_0/\kappa$. Over the 81 acoustic refits the drift ranges from −45.44 to +45.65 in $10^{-17}$/year. Any one reading assigned to that whole set incurs a worst error of at least half the separation, 45.55 in these units. On the fixed nominal energy ellipse the measured 1.96-error interval covers 9.39% of its angle. That is a geometric fraction. A probability for the physical phase would require a prior. The Hubble-constant uncertainty alone changes the present phase substantially, as earlier work on this scalar also found. [Complete sensitivity scan](phase-profile.json) · [Earlier phase analysis, §III](https://arxiv.org/abs/2502.04432)

To represent the phase for this one reading, divide the repeating half-cycle $[0,\pi)$ into $N$ equal sectors. Since $|S'|\le D(2+A_0)$, using each sector midpoint costs at most $D(2+A_0)\pi/(2N)$. A sector containing a zero has endpoints at angular distances $u,v$ with $u+v=\pi/N$. For $N\ge4$, $\sin(2u)+\sin(2v)\ge\sin(2\pi/N)$, and each denominator is at most $1+A_0$. Even the best constant for this sector costs at least $D\sin(2\pi/N)/[2(1+A_0)]$. This lower bound holds for every choice of grid origin. Rational bounds on $\pi$ and $\sin w\ge w-w^3/6$ certify the following figures conditional on the decimal field amplitudes. [Executable sector certificate](oscillator.py)

| Sector code | Bound on clock rounding error per year | Clock’s measured uncertainty |
| --- | ---: | ---: |
| 32 equal sectors, nominal amplitudes | worst error **at least** 4.4328 × 10⁻¹⁷ | 3.4 × 10⁻¹⁷ |
| 64 equal sectors, nominal amplitudes | worst error **at most** 2.2308 × 10⁻¹⁷ | 3.4 × 10⁻¹⁷ |
| 64 equal sectors, amplitudes raised by 1.96 propagated errors | worst error **at most** 3.2818 × 10⁻¹⁷ | 3.4 × 10⁻¹⁷ |

This bounds phase rounding at the specified energy. Fitting the field energy, predicting the phase from initial data and propagating it over cosmological time are separate errors. The five-bit lower bound concerns equal phase sectors. Other codes that store a particular reading directly have a different task.

## The galaxy scales already available

For a free, nonrelativistic scalar in a matter background the wave-pressure term is $\hbar^2 k^4/(4m^2a^4)$ for comoving wavenumber $k$. Equating it to $4\pi G\rho_m$ gives the instantaneous scale $k_J=(6\Omega_m a)^{1/4}\sqrt{(H_0/c)(m_\phi c^2/\hbar c)}$. At $a=2/3$, using the high-rate calibration, the values in increasing mass order are 0.00278, 0.00880 and 0.02782 h/Mpc. This supplies a scale for the response to a matter perturbation. The observable transfer function also depends on when the field began oscillating, matter sourcing, baryon coupling and the integrated growth history. [Wave-pressure derivation](https://doi.org/10.1103/PhysRevLett.85.1158) · [Transfer scales, Fig. 1](https://arxiv.org/pdf/2607.11876#page=2)

We inspected the DESI DR1 v1.0 power-spectrum-only likelihood for the combined northern and southern luminous red galaxy sample, $0.4<z<0.6$. The SHA-256 digest of the 757,058-byte HDF5 file is `9ee36802183942595ea54b09b61686dedb337a5655ec1003889843082aaa949b`. Its `observable/spectrum/{0,2}/k_edges` each contain 36 bins of width 0.005 h/Mpc. The covariance couples all 72 measured values. The window maps 349 theory wavenumbers in each of three angular moments into those 72 values. For a fit that also includes BAO, the archive offers a joint likelihood with the overlap accounted for. The DR2 acoustic fit and DR1 power spectrum also share survey observations. [DR1 measurements, survey windows and covariance](https://data.desi.lbl.gov/doc/releases/dr1/vac/full-shape-bao-clustering/)

## Rebuilding the forecasts

Use Python with NumPy and SciPy, a C/C++ toolchain, and CLASS v3.4.4. From the project root, choose a fresh directory beneath `build/`. The two patches are applied in order. The first provides the electron history hook and the second adds scalar pressure. HyRec and the tabulated spectra use their released atomic physics. The computation here evolves the homogeneous background. The follow-up adds the coupled perturbations and scores public galaxy and lensing spectra. [Native solver and survey windows](growth/methods.md)

~~~sh
git clone https://github.com/lesgourg/class_public.git build/osc-class
git -C build/osc-class checkout 3ad9caf3f9425cc7d6e17298e82c5b7b61f7bee3
git -C build/osc-class apply ../../cosmology/expansion_rate/acoustic/recombination/scalar/class-history.patch
git -C build/osc-class apply ../../cosmology/expansion_rate/acoustic/recombination/supplies/oscillator-pressure.patch
make -C build/osc-class -j4 class
python3 -m cosmology.expansion_rate.acoustic.recombination.supplies.fit_oscillator build/osc-class/class build/osc-runs build/osc-forecasts.json
python3 -m cosmology.expansion_rate.acoustic.recombination.supplies.phase_profile build/osc-class/class build/osc-runs build/osc-phase.json
python3 -m cosmology.expansion_rate.acoustic.recombination.supplies.plot build/field-and-clock.png
~~~

The primary grid has 1,024 logarithmic expansion intervals with shorter phase steps of about 0.16 radians or less. All six fits are repeated at 2,048 intervals and 0.08 radians. For the scored trial, doubling resolution changes the molecular ratio by 0.000027 ppm and the clock drift by about $1.2\times10^{-19}$/year. A 4,096-interval, 0.04-radian fit gives −0.0182147 ppm and $-4.54280\times10^{-16}$/year. An independent DOP853 integration of the two first-order equations at that calibration gives −0.0182143 ppm and $-4.54265\times10^{-16}$/year. These are numerical convergence checks. The analytic dust and phase-sector bounds have separate proofs. [Independent integration and scan](phase_profile.py) · [Archived comparison](phase-profile.json)
