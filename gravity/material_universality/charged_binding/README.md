# Does the energy that binds a molecule move and fall with it?

Two nuclei and one electron make up a hydrogen molecular ion. Its binding lowers the mass inferred from cyclotron motion by about $16.3\ {\rm eV}/c^2$. Starting with the project’s massive clock dispersion and a minimally coupled electromagnetic field, we recover that decrease by calculating the energy cost of moving all three particles. The magnetic field of their moving charges supplies a term large enough to reverse the sign. Transporting the molecule in a weak gravitational field gives the same decrease in passive mass when its elementary electrical interaction has the same strength in local clock units.

Two terrestrial optical upper states carry most of a threshold shift that the existing clock ratios can miss. The Zürich scans and the dated MIT circular intervals have quantitatively different sensitivities to this same local interaction. [Seasonal hydrogen spectroscopy and calibration](seasonal_ionization/README.md)

The 2S–2P microwave resonance amplifies the six-term ionization response. York repeated two RF field settings across months and physically reinstalled the waveguides between them. The 1S–3S optical transition responds to an interaction that preserves the microwave line. [York reversals and Paris optical repeat](lamb_transport/README.md)

Solar hydrogen emission and terrestrial absorption reach the separated electron and proton. Relative to the hydrogen 1S–6P clock the 1999 interval bounds the full separation work to about a quarter percent between Earth and the solar atmosphere. Turning this endpoint measurement into a local force requires a law between the two potentials. [Solar continuum, laboratory controls and finite work](hydrogen_continuum/README.md)

A further atomic test follows 13.386 eV of hydrogen excitation through changes in solar potential and compares its inferred passive weight with matched caesium energy. The 17 dated 8D measurements also probe a hidden charge interaction. [Dated 8D spectra and the remaining ionization contribution](rydberg_transport/README.md)

The two parts have different experimental support. Two published trap comparisons test inertia. Their joint result is $1.0028\pm0.0039$ for the coefficient of molecular binding in inertial mass, with a separate free coefficient for electronic binding in the carbon reference. Terrestrial free-fall data constrain an extra passive weight proportional to total electronic shell binding. A separate local interaction sensitive to charge overlap can survive optical tests. An exact finite calculation shows what would reveal it by separating charges at two clock rates. [Derivations and finite separation experiment](derivation.md) · [Numerical results and signed residuals](data/research.json)

Published hydrogen spectra now test the potential response of the lower 35/36 of the ionization ladder. The last 1/36 of the binding can conceal a change of passive weight when the extra local interaction changes sign. [Four clock records and a finite bound on the separation energy](hydrogen_height/README.md)

For atomic hydrogen the collision target supplies a separate $2p-1s$ gap. Universal transport would assign that excitation $1.8181\times10^{-35}$ kg of rest mass. Its photon lifetime and polarization test the atomic preparation and current. The Penning-trap comparisons here independently address molecular binding inertia. [Connection from the atomic excitation to gravity](../../../quantum/electron_current/collision_light/derivation.md#what-carries-over-to-gravity)

## Molecular mass from independent inputs

The positive binding $B=-E_B$ below refers to complete separation into two bare nuclei and one electron. The conventional reference uses the published spin-averaged ionization energies for the ground states, $131224.6841650(6)$ and $131058.1219937(6)\ {\rm cm}^{-1}$ for HD⁺ and H₂⁺. The Hajduch calculation uses a three-body Coulomb wavefunction with dynamical nuclei and the center-momentum curvature of the moving charges. The spectroscopic references and trap ratios were excluded from the variational optimization. [Conventional ionization calculation, Table V](https://arxiv.org/abs/1703.07972) · [Molecular calculation](molecule.py)

| Ground-state readout | Measured frequency ratio | Binding inferred at nominal carbon response, eV | Binding from motion, eV | Conventional binding, eV | Ratio residual, Hajduch / standard, in $10^{-12}$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| $\nu(^{12}{\rm C}^{4+})/\nu({\rm HD}^+)$ | 1.007310263905(20) | 16.2841 ± 0.0672 | 16.26936 | 16.26979 | +5.285 / +5.133 |
| $\nu({\rm H}_2^+)/\nu(d)$ | 0.9992316600030(43) | 16.2942 ± 0.0640 | 16.24871 | 16.24914 | −24.236 / −24.009 |

Residuals are prediction minus observation in the authors’ ratio direction. Experimental standard errors are 20.0 and 4.3 in the same units. Independent input uncertainties add 12.37 and 33.82. The resulting signed pulls for Hajduch are $+0.225$ and $-0.711$, and for the conventional calculation $+0.218$ and $-0.704$. Hajduch minus standard is $+0.152$ and $-0.227$. The quoted inferred-binding errors use the separate statistical and systematic components of each input. Roughly $0.00042$ eV separates the two binding calculations, far below the mass resolution. The electrostatic-only moving model predicts apparent deficits of $-27.12$ and $-27.08$ eV on these calibrations. [Rau et al.](https://arxiv.org/abs/2203.05971) · [Fink and Myers](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.127.243001) · [Ratios](data/traps.csv)

![Penning trap mass deficits and the changes seen in three individual molecular ions](data/binding.png)

Left, intervals are one combined standard error at fixed carbon response. Right, the dot is a descriptive center of the printed points and the line spans the differences allowed by all visible ink in the two selected windows, including whiskers. Its length depends on the window and printed resolution. [Recovered windows](data/fsu_plateaus.csv)

### Measuring the two ratios

**HD⁺.** Rau et al. alternated a single HD⁺ ion and a carbon reference over seven weeks. They waited several days after preparation in a 4.2 K environment. The first excited rovibrational state has a lifetime of 149 s. The ratio before systematic corrections was 1.007310263850(19). The published correction was $+54.3$ relative parts per trillion, including $+73.8$ from image charge and $-18.5$ from molecular polarizability. Rounded components sum to $+54.4$. The authors’ nominal mass closure was $+15(71)$ trillionths of a unified mass unit. Substituting the earlier University of Washington deuteron gave $+225(80)$, and substituting both earlier masses gave $+517(158)$. The discrepancy between calibration campaigns matters at this precision. [Measurement and Extended Data Tables 1–2](https://arxiv.org/pdf/2203.05971) · [Correction rows](data/trap_corrections.csv)

**H₂⁺.** Fink and Myers followed each of three molecular ions alongside a deuteron as the molecule lost excitation. Eleven mean frequencies entered the authors’ assignment search. They obtained their final ratio from five plateaus that had a definite assignment within each of three candidate branches. The alternatives shift the fitted 5 ms ground-state ratio by $-12.3$ and $-16.2$ parts per trillion. The authors’ relative odds range from $1:0.012:0.058$ to $1:0.13:0.27$. The central correction is $+31.8(3.7)$ parts per trillion, dominated by relativity and unequal driven or thermal cyclotron radii. The displayed component uncertainties give 3.26 in quadrature. The scored case retains the authors’ 3.7. State energies and polarizabilities enter their assignment. Extrapolating the ground-state fit to radically different binding laws would require repeating that analysis. [Accepted manuscript, Fig. 1 and Table I](https://link.aps.org/accepted/10.1103/PhysRevLett.127.243001)

The direction of the within-ion changes can also be read before assigning rotational quantum numbers. The late minus early ratio centers are $+1.29,+10.21,+2.21$ in $10^{-10}$. For ion 2 the full early and late ink ranges give $[9.07,11.19]$ in those units. Its central change corresponds to an apparent $1.92$ eV release using $m_d c^2(1/R_{\rm early}-1/R_{\rm late})$. State-dependent shifts still enter an absolute energy determination. The early ion-1 panel uses the authors’ drive-time correction. The figure and the ground-state fit share records. [Public artwork in the accepted manuscript](https://par.nsf.gov/servlets/purl/10333921) · [Independent extraction](plateaus.py)

### How much binding can the reference absorb?

Let $\gamma_C$ multiply the tabulated sum $I_q$ of the first $q$ electron-removal energies of carbon, and $\gamma_M$ multiply either molecule’s computed binding. In atomic mass units $m_q=12-qm_e+\gamma_C I_q/U$, where $U=931494102.42(28)$ eV per unit. The independent single-particle frequency ratios give $p=R_p m_6/6$ and $d=R_d m_6/6$. We used the corrected proton ratio $0.5037763676701(81)_{\rm stat}(144)_{\rm syst}$ and the deuteron ratio $1.0070527379117(54)_{\rm stat}(65)_{\rm syst}$. The electron mass is $0.000548579909065(16)$ u. A separately measured rubidium recoil sets $\alpha^{-1}=137.035999206(11)$. Nuclear masses in the internal Coulomb calculation use these laboratories’ isolated-particle values. Their last-digit variation is negligible at the trial-state accuracy. [Proton calibration, Eq. 23](https://arxiv.org/abs/2002.11389) · [Deuteron and carbon inputs](https://arxiv.org/abs/2203.05971) · [Recoil calibration](https://doi.org/10.1038/s41586-020-2964-7) · [Carbon threshold data](data/carbon.csv)

The two mass residuals in eV are

$$
D_H=U[p+d+m_e-R_Hm_4/4]-\gamma_M B_H,\qquad
D_F=U[2p+m_e-d/R_F]-\gamma_M B_F .
$$

A unit change in $\gamma_C$ shifts them by $+222.110$ and $-0.0471$ eV. The nearly carbon-independent second comparison breaks the ambiguity in the first. Solving both gives $\gamma_C=1.000139\pm0.000329$ and $\gamma_M=1.002802\pm0.003940$, with correlation $+0.526$. Each input is varied jointly wherever it appears. The nominal covariance treats different reported calibration and measurement errors as independent. Aligning the systematic shifts for the worst marginal error gives $0.000449$ and $0.004889$. The two alternative FSU assignments give molecular coefficients $1.001380$ and $1.000929$. Letting the electron calibration follow the $m_e/m(^{12}{\rm C}^{5+})$ ratio gives $1.002802$ to the displayed precision. These are calibration sensitivities of the same observations. [Fit and propagation](records.py)

Heiße et al. also measured carbon $3+/6+$ in a separate run. They report the magnitude of the agreement, $0.2$ standard deviations at $1.1\times10^{-10}$ relative uncertainty. This permits an unsigned conservative 95% extent of about $0.0028$ for $|\gamma_C-1|$ under the same carbon/electron model. It uses the same apparatus and the publication gives no signed residual. [Carbon control at the end of the experimental paper](https://arxiv.org/pdf/2002.11389)

### Variational accuracy

Write the nucleus–nucleus distance as $R$ and the two electron–nucleus distances as $R(s+t),R(s+1-t)$ with $s\geq0$ and $0\leq t\leq1$. For a scalar internal state the volume weight is proportional to $R^5(s+t)(s+1-t)$. The basis uses $R^k\exp(-ar_{ep}-br_{e2}-cR)$. The three separate gradient norms supply each particle’s kinetic energy and the pair potential includes both attractions and nuclear repulsion. The nested bases have 15, 60 and 126 functions. Overlap conditioning retains 122 directions at the last stage. A 24-node angular quadrature chooses trial vectors. [Kinetic and potential components](data/ritz.csv)

The deposited coefficients are rational decimals. Each pair integral for their verification reduces to factorials and to $\int_0^1t^j[g_0+(g_1-g_0)t]^{-n}dt$ with $j=0,1,2$ and $n>3$. We integrate these moments exactly and round each weighted contribution outward at $10^{-22}$. A common spatial dilation minimizes the trial energy at $-V^2/(4ST)$ for unnormalized norm $S$, kinetic energy $T$ and potential $V$. The resulting trial energies are $-0.59788806916158$ and $-0.59712909090485$ Hartree for HD⁺ and H₂⁺. The arithmetic enclosure of each has width below $2.1\times10^{-18}$ Hartree. The variational principle bounds the ground energy from above. The independently converged nonrelativistic reference energies are lower by about $0.00027$ eV for each ion. There is no certified lower bound on the physical ground energy here. [Published nonadiabatic benchmark, Table I](https://arxiv.org/pdf/1407.1973) · [Exact trial enclosures](data/rayleigh.json) · [HD⁺ trial](data/HD_trial.csv) · [H₂⁺ trial](data/H2_trial.csv)

## How strongly can electronic shell binding change free fall?

For each element sum every successive ionization energy, from the neutral atom to the bare nucleus. Set $f=-\sum I/(A U)$ for neutral atomic mass $A$ in u. Suppose the only additional passive response of an ordinary body is $\beta_{\rm shell} f$ times its inertial mass. For a common unscreened terrestrial field the first-order Eötvös ratio is $\eta_{A-B}=\beta_{\rm shell}(f_A-f_B)$. Its sign convention is twice the first acceleration minus the second divided by their sum. Bare masses, nuclear binding, lattice cohesion and other channels have their nominal response in this one-parameter test. Extending an anomaly to all electronic binding, including relativistic inner shells, is a phenomenological choice. Varying the fine-structure constant would change other energies as well. [Finite dilation law and its assumptions](derivation.md) · [Earlier nuclear-inclusive solar test](../../solar_free_fall/README.md)

| Terrestrial comparison | $f_A-f_B$ | Measured $\eta_{A-B}$, one standard error | $\eta$ for a unit extra shell weight |
| --- | ---: | ---: | ---: |
| MICROSCOPE Ti alloy − Pt alloy | $+2.11018\times10^{-6}$ | $(-1.5\pm2.75)\times10^{-15}$ | $+2.11019\times10^{-6}$ |
| Seattle Be − Ti | $+4.73252\times10^{-7}$ | $(+0.3\pm1.8)\times10^{-13}$ | $+4.73253\times10^{-7}$ |
| Stanford Rb-85 − Rb-87 | $-2.35502\times10^{-8}$ | $(+1.6\pm3.85)\times10^{-12}$ | $-2.35502\times10^{-8}$ |
| Hannover Rb-87 − K-39 | $-5.49774\times10^{-7}$ | $(-1.9\pm3.2)\times10^{-7}$ | $-5.49774\times10^{-7}$ |

The common-weight prediction and GR each give zero in these four rows. Adding the first three existing cases to the composition analysis does not duplicate their simulator scores. The fit over all four gives $\beta_{\rm shell}=(-0.71\pm1.30)\times10^{-9}$, dominated by MICROSCOPE. Allow independent extra weights proportional to baryon number and proton number per unit mass, using the earlier composition table, and the shell result becomes $(-3.44\pm8.29)\times10^{-6}$. The first three campaigns alone predict $\eta_{\rm Rb87-K39}=(-0.76\pm1.83)\times10^{-11}$ in this three-coefficient family. The Hannover observation differs by $+0.59$ combined errors in prediction-minus-observation convention. A spatial contact has a different material dependence and requires its own matrix elements. [Satellite result](https://arxiv.org/abs/2209.15487) · [Seattle and Stanford reductions and composition inputs](../README.md) · [Joint composition fit](shells.py)

The new atom record comes from simultaneous rubidium and potassium interferometry with oppositely directed momentum transfer. Albers et al. report $9\times10^{-8}$ statistical uncertainty after 8192 s and $3.1\times10^{-7}$ systematic uncertainty. The largest contributions are wave-front aberrations ($3.0\times10^{-7}$ uncertainty) and the quadratic Zeeman correction ($-1.3\times10^{-6}$). Rounded component shifts sum to $-1.2692\times10^{-6}$ compared with the printed $-1.28\times10^{-6}$. Both models’ residual is $+1.9\times10^{-7}$. [Albers et al., Table 2 and result](https://arxiv.org/abs/2003.00939) · [Recovered error budget](data/rb_k_budget.csv)

The NIST ASD snapshot retrieved on 2 December 2026 supplies all 241 ionization stages for eight elements. The record preserves each stage’s bibliographic key, uncertainty and status as unbracketed, semi-empirical or theoretical. For Pt, 72 of 78 energies are theoretical. Two Rh stages totaling 49.14 eV have unknown uncertainty. The nominal Pt sum is 500896.26 eV. Moving every quoted threshold by its listed uncertainty in the worst direction changes the Ti–Pt design difference by at most $7.63\times10^{-9}$ under that perturbation. Deleting the two unquoted-error stages changes it by $-5.13\times10^{-11}$ as a separate sensitivity. Isotopes of Rb share the same elemental energy estimate. Small isotope shifts and chemical changes in solids are neglected. The alloy mass fractions are 90% Pt / 10% Rh and 90% Ti / 6% Al / 4% V. [ASD definitions](https://physics.nist.gov/PhysRefData/ASD/Html/iehelp.html) · [Stage-by-stage energies and flags](data/ionizations.csv) · [Queries and source hashes](data/asd_sources.tsv) · [Mission materials](https://arxiv.org/abs/1909.10598) · [Composition masses](https://arxiv.org/abs/1712.00856) · [Isotope masses](https://pml.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii)

## Reproduction

Run from the project root. The physical checks, evidence cases, exact variational certificate and finite separation-work intervals use the Python standard library.

~~~sh
python3 -S -m unittest simulator.test_charged_binding
python3 -S -m gravity.material_universality.charged_binding.study --out build/bound-charge/replay/research.json
python3 -S -m gravity.material_universality.charged_binding.certificate --out build/bound-charge/replay/rayleigh.json
python3 -S -m simulator check --case hd-molecular-binding-mass --json
python3 -S -m simulator check --case h2-molecular-binding-mass --json
python3 -S -m simulator check --case rb-k-shell-fall --json
~~~

With NumPy, SciPy, Pillow and Matplotlib installed, these commands also rebuild the trial states, their independent arithmetic check and the artwork. Last-digit differences in numerical eigenvectors can depend on the linear algebra library. The deposited rational trials fix the input for the exact check.

~~~sh
mkdir -p build/bound-charge/replay
OPENBLAS_NUM_THREADS=1 python3 -m gravity.material_universality.charged_binding.molecule --out build/bound-charge/replay/ritz.csv
python3 -S -m gravity.material_universality.charged_binding.certificate --trials build/bound-charge/replay --out build/bound-charge/replay/new-trial-enclosures.json
python3 -m unittest gravity.material_universality.charged_binding.test_molecule
curl -fL 'https://par.nsf.gov/servlets/purl/10333921' -o build/bound-charge/replay/fsu.pdf
pdfimages -f 4 -l 4 -png build/bound-charge/replay/fsu.pdf build/bound-charge/replay/fsu-art
python3 -m gravity.material_universality.charged_binding.plateaus build/bound-charge/replay/fsu-art-000.png --out build/bound-charge/replay/fsu_plateaus.csv
python3 -S -m gravity.material_universality.charged_binding.asd build/bound-charge/replay/nist --download --out build/bound-charge/replay/ionizations.csv
python3 -m gravity.material_universality.charged_binding.figure --out build/bound-charge/replay/binding.png
~~~

The FSU PDF used here has SHA-256 `5d6214867de6f9bd0dbcbb02b1d38b58bb439ac70efcb7e04424050b4b00c033`. Its embedded first image on page four has SHA-256 `3af899011fbf894eaa3528812a17fc9a123c3865a9ffdf07effb2c54225ee741`. The source of the figure is the experimental group. Numerical replay uses the deposited reductions offline.
