# What gravitates when hydrogen emits light?

In hydrogen, two charged particles exchange energy with their electromagnetic field. Any weak gravitational law with one constant weight for the particles and another for the field must give those weights the same value if its source is locally conserved. In a hydrogen transition this condition fixes a measurable quantity’s gravitational counterpart. For the upper state $3d$, the predicted photon lifetime is 15.468 ns and the published value is $16.1\pm0.6$ ns. For the transition from that state to $1s$, the binding field contributes exactly one fifth of the signed gravitational amplitude at Coulomb order. The lifetime measurement mainly counts photons from the competing $3d\to2p$ branch. The gravitational amplitude has a published theoretical benchmark and awaits measurement. [Goodman and Donahue, Tables I–II](https://ntrs.nasa.gov/api/citations/19660006902/downloads/19660006902.pdf) · [Boughn and Rothman, §§2 and 5](https://arxiv.org/abs/gr-qc/0605052)

## One local interaction

Adopt the project's local proper-time phase rule and its conserved weak-field source. Give the electron and proton opposite measured charges, a common electromagnetic connection $A_\mu$, and one weak metric $g_{\mu\nu}$. For point charges with minimal coupling the candidate action has the following matter and field terms, written in natural units.

$$
S=\int d^4x\,\sqrt{-g}\left[\mathcal L_e(D\psi_e,g)+\mathcal L_p(D\psi_p,g)
                         -\tfrac14 F_{\mu\nu}F^{\mu\nu}\right],
\qquad D_\mu=\nabla_\mu+i q A_\mu .
$$

Variation of the charged fields gives their evolution. Variation of the electromagnetic connection gives the current that emits and absorbs a photon. Variation of the metric gives the matter and electromagnetic stress that sources weak gravity. In the atom's locally inertial centre-of-mass frame the relative coordinate is $\mathbf r=\mathbf x_e-\mathbf x_p$, the reduced mass is $\mu=m_em_p/(m_e+m_p)$ and the leading Hamiltonian is $H=\mathbf p^2/(2\mu)-\alpha\hbar c/r$. These are the usual minimal electrodynamics and weak-gravity inputs. The earlier process-budget result supplies a common energy-to-phase rule under its composition assumptions. Choosing charged matter, Maxwell field dynamics and the transverse radiation vacuum supplies additional physics. [Phase composition](../../../foundations/local_dynamics/budget_composition/README.md) · [Conserved weak source and field normalization](../../compact_binary/README.md) · [Earlier finite electromagnetic link](../../../quantum/electromagnetism/hajduch_qed.md)

Let $f^\nu$ be the local Lorentz force density on the charges. The matter equations give $\nabla_\mu T_{\rm m}^{\mu\nu}=f^\nu$, while Maxwell's equations give $\nabla_\mu T_{\rm EM}^{\mu\nu}=-f^\nu$. For the proposed source $S^{\mu\nu}=aT_{\rm m}^{\mu\nu}+bT_{\rm EM}^{\mu\nu}$ this leaves

$$
\nabla_\mu S^{\mu\nu}=(a-b)\,f^\nu .
$$

For even one admissible exchange with $f^\nu\ne0$, source conservation forces $a=b$. An ordinary mass calibration fixes the common normalization, and a separate measurement supplies $G$. With an open apparatus the external agent contributes its own stress and flux. [Project source constraint](../source_constraints.md)

A finite check uses two cold, uniform streams of opposite charge and equal mass in a periodic cell. They have opposite velocities, zero total charge and a nonzero electric current. For species density $n$, charge magnitude $q$ and mass $m$, write $x=\sqrt{2nm}\,v$, $y=\sqrt{\epsilon_0}\,E$ and $\omega^2=2nq^2/(m\epsilon_0)$. The Lorentz force and Maxwell displacement current give $\dot x=\omega y$ and $\dot y=-\omega x$. With $u=\omega\Delta\tau/2$, the implicit midpoint update obeys $x'-x=u(y'+y)$ and $y'-y=-u(x'+x)$. Its kinetic-energy gain equals the midpoint electrical work exactly. In normalized units, starting at $(0,1)$ with $u=1/2$ ends at $(4/5,3/5)$. Matter gains $8/25$ and the field loses $8/25$. A source with unequal weights changes by $(a-b)8/25$ inside a closed cell. The equality of work and energy holds for any step of this integrator. Its oscillation phase approximates the continuum phase by a rotation of $2\arctan u$ per step. [Exact local update](atom.py) · [Exchange and reversibility checks](../../../simulator/test_atomic_source.py)

## Photon lifetimes against four experiments

The initial population is excited by a foil. The readout is the decay of a selected spectral line with distance downstream, converted to elapsed time using the beam velocity. The comparison uses each campaign's published state-resolved mean and uncertainty. It predicts the intrinsic lifetime from all allowed downward electric-dipole channels. Repopulation, optical backgrounds, velocity distributions and foil perturbations enter the experimental extraction. The model treats isolated, nonrelativistic ordinary hydrogen in vacuum, neglecting fine structure and higher multipoles in the lifetime. The electromagnetic field has conventional photon vacuum normalization.

The internal current is $-e\mathbf p/\mu$. The reference calculation uses the dipole $-e\mathbf r$. With $\omega=(E_i-E_f)/\hbar>0$ and a sum over final magnetic substates, the rates from the two operators are

$$
\Gamma_{if}^{\rm current}=\frac{4\alpha\omega}{3c^2}
  \sum_f|\langle f|\mathbf p/\mu|i\rangle|^2,\qquad
\Gamma_{if}^{\rm length}=\frac{4\alpha\omega^3}{3c^2}
  \sum_f|\langle f|\mathbf r|i\rangle|^2 .
$$

Here each sum runs over substates of the indicated lower level. The code evaluates the derivative matrix element and the position matrix element separately. Their equality follows from $[H,\mathbf r]=-i\hbar\mathbf p/\mu$. For $2p\to1s$ both give $\Gamma=(256/6561)\,\mu c^2\alpha^5/\hbar$. The inverse fine-structure constant is 137.035999206(11) from rubidium recoil. The electron mass, proton-to-electron mass ratio and $G$ use CODATA 2022. The calibrations are independent of all twelve foil lifetimes. [Morel et al., rubidium recoil](https://doi.org/10.1038/s41586-020-2964-7) · [CODATA 2022 values](https://physics.nist.gov/cuu/pdf/JPCRD2022CODATA.pdf)

| Campaign | State | Observed lifetime (ns) | Current and length (ns) | Prediction minus observation (ns) | Residual / quoted error |
| --- | --- | ---: | ---: | ---: | ---: |
| Goodman–Donahue 1966 | 3s | 135 ± 14 | 158.389 | +23.389 | +1.67 |
| | 3d | 16.1 ± 0.6 | 15.468 | −0.632 | −1.05 |
| | 4s | 186 ± 27 | 226.574 | +40.574 | +1.50 |
| | 4p | 14.6 ± 2.5 | 12.305 | −2.295 | −0.92 |
| | 4d | 37.7 ± 5.5 | 36.150 | −1.550 | −0.28 |
| Bickel–Goodman 1966 | 2p | 1.600 ± 0.004 | 1.596 | −0.004 | −0.95 |
| | 3p | 5.58 ± 0.13 | 5.271 | −0.309 | −2.37 |
| Chupp et al. 1968 | 2p | 1.60 ± 0.01 | 1.596 | −0.004 | −0.38 |
| | 3p | 5.5 ± 0.2 | 5.271 | −0.229 | −1.14 |
| Etherton et al. 1970 | 3p | 5.41 ± 0.18 | 5.271 | −0.139 | −0.77 |
| | 4p | 11.25 ± 0.78 | 12.305 | +1.055 | +1.35 |
| | 5p | 21.9 ± 3.0 | 23.789 | +1.889 | +0.63 |

The retrospective criterion requires every mean to fall within two of its own published uncertainties. Eleven of twelve do. The largest residual is shared by both calculations. Bickel and Goodman viewed the $3p$ decay for about 1.1 theoretical lifetimes and reported weak feeding from higher states. Chupp and colleagues documented foil-dependent effects. Etherton and colleagues found a long-lived component and corrected for Rutherford scattering. The three $3p$ results remain separate. Bickel and Goodman’s 1966 comparison table used 5.40 ns as its reference for 3p. The present reference sums the current electric-dipole rates. The two 1966 publications share an investigator, and the quoted errors have different systematic coverage. The per-record criterion identifies the discrepant campaign. A joint significance would require a model for the uncertainties across means. The gravitational coefficient enters only the source calculation. [Goodman–Donahue, primary tables](https://ntrs.nasa.gov/api/citations/19660006902/downloads/19660006902.pdf) · [Bickel–Goodman, Fig. 4 and Table I](https://ifsc.usp.br/~hoyos/courses/2013/SFI5707/2p-3p-states-hydrogen.pdf) · [Chupp et al.](https://doi.org/10.1103/PhysRev.175.44) · [Etherton et al.](https://doi.org/10.1103/PhysRevA.2.2177) · [Machine-readable observations](lifetimes.csv)

### Can one change in radiative strength repair the discrepancy?

Give every predicted lifetime the same positive multiplier $s$, with the measured spectrum fixed. This allows any common rescaling of the radiative current amplitude, the time calibration, or the leading lifetime unit. In the Bickel–Goodman experiment the predicted ratio $\tau_{3p}/\tau_{2p}=16000000000/4844793303=3.30251447$ is independent of $s$, $\alpha$ and $\mu$. Allowing both reported means to move anywhere within two quoted errors still requires a ratio of at least $5.32/1.608=3.30845771$. Equivalently, the $3p$ mean requires $s\ge1.00920933$ and the $2p$ mean requires $s\le1.00739641$ to the displayed precision. All twelve means give the same two limiting records. The later Chupp pair admits $0.98985\le s\le1.01491$ at the same tolerance.

For a published pair $(y_i,\sigma_i)$ and a prediction $p_i>0$, each allowed scale lies in $[(y_i-z\sigma_i)/p_i,(y_i+z\sigma_i)/p_i]$ for an error multiple $z$. Requiring every lower bound to meet every upper bound gives the smallest feasible multiple as

$$
z_{\min}=\max_{i,j}\frac{y_i/p_i-y_j/p_j}{\sigma_i/p_i+\sigma_j/p_j}
         =2.06673224 .
$$

This eliminates a common rescaling as a repair under the chosen two-error criterion. The small exclusion depends on the published uncertainties. Cascade feeding can change one fitted lifetime differently from another. The archive supplies no independently calibrated correction for the early $3p$ fit, so its signed residual stays in the measured case. [Original fit and cascade discussion](https://ifsc.usp.br/~hoyos/courses/2013/SFI5707/2p-3p-states-hydrogen.pdf) · [Exact interval calculation](records.py)

## The binding field in the gravitational source

Work at leading order in the internal velocity and at wavelengths much longer than the atom. Choose its freely falling centre of mass and use its local proper time. Local conservation with vanishing surface terms gives the spatial integral of the symmetric trace-free stress from half the second time derivative of the mass quadrupole $I_{ij}=\mu r_{\langle i}r_{j\rangle}$. Angle brackets on indices remove the trace and symmetrize. Applying the Coulomb equations of motion gives the same operator from the particle momentum flux and the electromagnetic binding stress.

$$
\int T_{\langle ij\rangle}\,d^3x
=\tfrac12\ddot I_{ij}
=\left[\frac{p_i p_j}{\mu}
 -\alpha\hbar c\,\frac{r_i r_j}{r^3}\right]_{\rm STF} .
$$

Self energies are absorbed in the particle masses. For a transition the quadrupole side is $-\omega^2\langle f|I_{ij}|i\rangle/2$. The code evaluates the kinetic Hessian on the final $s$ wavefunction, the Coulomb cross-field term, and the position quadrupole separately. Hydrogen radial wavefunctions reduce each integral to a terminating polynomial times an exponential. The finite sums agree as signed rational multiples of the common angular and wavefunction normalizations.

| Transition | Particle stress / total amplitude | Binding stress / total amplitude | Relative intensity with field omitted |
| --- | ---: | ---: | ---: |
| $3d\to1s$ | $4/5$ | $1/5$ | $16/25$ |
| $3d\to2s$ | $1/8$ | $7/8$ | $1/64$ |
| $4d\to1s$ | $43/54$ | $11/54$ | $1849/2916$ |
| $4d\to2s$ | $-7/10$ | $17/10$ | $49/100$ |

The last line shows destructive interference between signed amplitudes. Consider a field multiplier $\eta$ with the particle weight fixed to one. The first line alone has the standard intensity at either $\eta=1$ or $\eta=-9$, because detection squares the amplitude. On the second line the latter choice predicts $961/16$ times the standard intensity. Only $\eta=1$ meets both theoretical benchmarks in this family. The two signed equations have determinant $27/40$. The single-line $16/25$ discrepancy and its repair by the electric binding stress are also derived in the independent gravitational calculation. [Boughn and Rothman, Eqs. 5.6–5.16](https://doi.org/10.1088/0264-9381/23/20/006)

For a stationary level the integrated stress trace $2\langle K\rangle+\langle V\rangle$ vanishes by the virial theorem. With common gravitational weight, the source mass difference between a hydrogen atom in $3d$ and one in $1s$ is therefore $\Delta E/c^2=2.15477\times10^{-35}$ kg at this order. This compares two preparations. During a decay, the photon and atomic recoil carry the released energy. For an undriven atom in an energy eigenstate the one-point stress expectation is stationary. The off-diagonal stress is the response to a weak applied tide. Turning it into a spontaneous emission rate additionally assumes a quantized linear gravitational field and its vacuum normalization.

For the $d\to s$ channels the mass quadrupole is $\mu r_{\langle i}r_{j\rangle}$, and the charge quadrupole in the same frame is $-e\chi r_{\langle i}r_{j\rangle}$ with $\chi=(m_p-m_e)/(m_p+m_e)$. Summing the free transverse polarizations gives $\Gamma_g=2G\omega^5\sum_{ij}|I_{ij}^{fi}|^2/(5\hbar c^5)$ and $\Gamma_{E2}=\omega^5\sum_{ij}|Q_{ij}^{fi}|^2/(40\pi\epsilon_0\hbar c^5)$. The common angular norm is $2/15$ times the squared radial integral. The $3d\to1s$ rate reduces to $G\mu^3 c\alpha^6/(360\hbar^2)=5.6954\times10^{-40}\ {\rm s}^{-1}$. Its electric-quadrupole counterpart is $592.47\ {\rm s}^{-1}$ in the two-charge centre-of-mass calculation. Using the reduced-mass wavefunctions and a one-electron quadrupole gives $593.76\ {\rm s}^{-1}$. The published point-nucleus Dirac calculation gives $593.74$ and $593.75\ {\rm s}^{-1}$ for the fine-structure components. For two equal masses of opposite charge the electric quadrupole cancels and the mass quadrupole survives. These are calculations of partial rates. [Gravitational rate, Eq. 2.5](https://arxiv.org/abs/gr-qc/0605052) · [Jitrik and Bunge, electric-quadrupole table](https://www.fisica.unam.mx/research/tables/spectra/1el/JPCRD_33_1059.pdf)

The later electron-impact calculation uses its collision orbitals to predict a 1.59619 ns $2p$ lifetime. Its three lifetime records include the same two foil campaigns used here and a field-prepared beam. With universal proper-time transport the $2p-1s$ gap implies a rest-mass increment of $1.8181\times10^{-35}$ kg. A gravitational measurement on that preparation would test the extra coupling assumption. [Atomic light, the three preparations and the mass inference](../../../quantum/electron_current/collision_light/derivation.md#what-carries-over-to-gravity)

## What remains undetermined

Local conservation fixes the relative constant weight inside the stated source family. It also admits identically conserved additions. For example, a local curvature coupling proportional to $R\,\bar\psi\psi$ gives a linear source contribution proportional in Fourier space to $(q^\mu q^\nu-\eta^{\mu\nu}q^2)\,\bar\psi\psi(q)$. Contracting with $q_\mu$ gives zero for every wavevector. The term vanishes in the integrated monopole and in both transverse trace-free polarizations of a real wave. Its local $00$ component can be nonzero for a spatially varying static source. The photon lifetimes and the two radiation benchmarks therefore leave its strength free. Higher-order electromagnetic operators, including a Pauli magnetic term, also require independent physical input. Deriving the low-energy field content and ruling in or bounding these freedoms from Hajduch's own principles remains open. [Exact counterexample](../../../simulator/test_atomic_source.py) · [Electron magnetic-response study](../../../quantum/energy_concentration/hajduch_energy_contraction.md)

## Reproduce

From the project root run

~~~sh
python3 -S -m gravity.quantum_exchange.hydrogen_source.study
python3 -S -m unittest simulator.test_atomic_source
python3 -S -m simulator check --case hydrogen-radiative-lifetimes --json
python3 -S -m unittest simulator.measurement_tests.PublishedMeasurements.test_hydrogen_radiative_lifetimes
~~~

The final two commands return status 1 with the current data and model. The implementation checks cover normalization, orthogonality, stationary stresses, every downward E1 channel through principal quantum number six, and the signed $d\to s$ stress through eight. They also cover the two-line intensity ambiguity, equal-mass control, closed exchange, curvature freedom and paired published records. All radial algebra uses exact fractions of the central inputs. SI conversion uses the midpoint of a rational enclosure of $\pi$ with width below $5.0\times10^{-32}$. Quoted observational uncertainty and physical approximations dominate numerical rounding. [Implementation](atom.py) · [Live measured case](../../../simulator/measurement_tests.py)
