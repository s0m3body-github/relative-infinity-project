# From one specified stress to an orbital clock

## Material exchange

In the rest coordinates of a spherical, slowly distorted star, let a small impulse have the pattern \(d=\nabla(r^2Y_{2m})\) with \(\int |Y_{2m}|^2d\Omega=1\). Matter supplies mechanical work at this port. The same mass-weighted pattern reads the outgoing displacement. For a stable adiabatic star with a complete set of displacement modes the dimensionless response specified by the candidate is

\[
 w_j=\frac{|\langle d,\xi_j\rangle_M|^2}{\|d\|_M^2\|\xi_j\|_M^2},
 \qquad B(\Omega)=\sum_j w_j e^{-i\Omega T_j},
 \qquad T_j=\frac{2\pi}{\omega_j}.
\]

Here \(\langle u,v\rangle_M=\int \rho u^*\cdot v\,dV\). The weights are positive or zero and sum to one on the subspace reached by the impulse. Neutral motions must be orthogonal to the port. Using the same spatial pattern twice gives the squared overlap. Releasing each contribution once after a whole period is an additional material law. A damped tide, a distinct readout, differential rotation or an independently driven layer could give another response. The calculations cover linear perturbations and positive delays. [Frozen assumptions](protocol.md)

For a circular binary of period \(P\), set \(\Omega=4\pi/P\). The existing reciprocal junction fixes \(\beta=[(m_1-m_2)/(2(m_1+m_2))]^2\), \(a=\beta m_2/(m_1+m_2)\), \(b=\beta m_1/(m_1+m_2)\). The outgoing amplitude is \(H=1-a-b+aB_1+bB_2\). The work in the outgoing wave changes the orbit at \(\dot P_\mathrm{native}|H|^2\) with nonnegative radiated power. The native directional source and the prompt GR quadrupole agree at the precision of these calculations. Both use the same stellar inertia for spin feedback. The original neutron-star return has negligible phase for radii up to 30 km. [Exchange derivation](../../impedance.md) · [Executable transfer and signed rates](orbits.py)

## An identity that includes every slow mode

Let \(I=k_I MR^2\) and let \(k_2\) be the fluid apsidal constant, half the potential Love number. Spherical integration gives \(\|d\|_M^2=10\int\rho r^4 dr=15 I/(4\pi)\). Apply the static potential \(-A r^2Y\). The induced mass quadrupole divided by \(A\) is the linear static susceptibility \(\sum_j|\langle d,\xi_j\rangle_M|^2/(\|\xi_j\|_M^2\omega_j^2)\). At the surface its potential has amplitude \(4\pi G/(5R^3)\) times the induced quadrupole. Equating this to \(2k_2 A R^2\) gives the exact second moment for this material law,

\[
 T_\mathrm{rms}^2=\sum_j w_jT_j^2
       =4\pi^2\frac{R^3}{GM}\frac{2k_2}{3k_I}.
\]

The same cancellation is exact with finitely many cells. For a finite mass matrix \(M\) and stiffness \(K\), take a unit impulse direction in the mass norm. On the stable subspace solve the single static system \(K y=M d\). Its compliance \(d^{T}M y/(d^{T}M d)\) equals \(\sum_j w_j/\omega_j^2\) by diagonalizing the symmetric mass-normalized stiffness. Thus one static solve can exclude a whole class of clocks at once. A positive measured or calibrated compliance and the one-period material rule are still required.

Consequently the total weight of all periods at least \(s\) is at most \(T_\mathrm{rms}^2/s^2\). For any forcing frequency the independent lower bound on the real part is
\(\Re B\ge\cos(\min(\pi,|\Omega|T_\mathrm{rms}))\). To see this, take the expectation of \(1-\cos\sqrt z\) at \(z=(\Omega T)^2\). Through \(z=\pi^2\) the function is increasing and concave since \(\sin u-u\cos u\ge0\) for \(0\le u\le\pi\). Extending it as the constant 2 gives a global concave majorant. Jensen's inequality then bounds the expectation using only the second moment. The uniform fluid has \(k_I=2/5,\ k_2=3/4,\ \omega_f^2R^3/(GM)=4/5\) and exhausts the bound with one mode. [Executable checks](response.py)

For each stellar box use the greatest possible \(\beta\) and both upper mass fractions to lower-bound \(\Re H\). Then \(1\ge |H|^2\ge\max(0,\Re H_{\rm lower})^2\). The prompt decay magnitude increases with both masses in the spin-free radio case. Twelve subdivisions in each of mass and ratio keep their dependence when bounding the signed rate. The radio exclusion is an outer bound for the complete spectrum conditional on the adopted static stellar parameters. The quoted numerical margin includes an outward relative pad of at least \(10^{-12}\) on the power or rate. The stellar density reconstruction and the assumptions that enter it have separate errors.

The inverse certificate uses the least prompt magnitude at \(m=0.166,\ q=11.44\), the largest white-dwarf fraction \(a\) at \(q=11.96\), and the largest allowed compact-star phase. Reaching the fast radio edge requires \(a(1-\Re B_\mathrm{WD})+b(1-\Re B_\mathrm{NS})\ge1-\sqrt{|\dot P_{\rm edge}/\dot P_{\rm prompt,min}|}\). Even allowing the compact-star deficit its full unit weight gives 316.3768 s as a necessary white-dwarf RMS time. Dividing by the largest dynamical time in the box gives \(k_2/k_I\ge0.58981\). This test permits every ordering and number of positive returns. The earlier 348.04 s bound referred to the *latest* permitted return. A weighted time and a latest time measure different properties of a spectrum. [Previous upper-support proof](../method.md) · [Computed mass and angle thresholds](results/orbits.json)

## Independent interiors and calibrations

**Córsico & Althaus.** Figure 22 gives a 0.1762-solar-mass cooling model near 10,000 K, in the original J0348 optical mass interval. Read the vector paths for the squared Brunt frequency \(N^2\), squared dipole Lamb frequency \(L_1^2\), and hydrogen fraction \(X_H\). Let \(x=r/R,\ u=Gm/R^3,\ h=u/x^2,\ A=c_s^2/R^2=x^2L_1^2/2,\ v=4\pi G\rho\). Hydrostatic equilibrium and the definition of \(N^2\) give

\[
 u'=x^2v,\qquad (\log v)'=-h/A-N^2/h,\qquad u'_H=X_Hx^2v .
\]

Start regularly at the centre with \(u=v_c x^3/3\). Infer \(v_c\) from \(u_H(1)/u(1)=0.0145\), interpreting the tabulated hydrogen reservoir as the integral of the plotted mass fraction. Recover \(R=[GM/u(1)]^{1/3}\). Use monotone piecewise cubic interpolation for the plotted profiles, median ordinates at repeated radii, and constant extensions of \(N^2/x^2,\ A,\ X_H\) beyond their visible endpoints. These assumptions concern the unresolved centre and atmosphere. The original vector samples and the separate cooling track are archived. [Córsico & Althaus, Table 1 and Figures 3 and 22](https://arxiv.org/abs/1408.6708) · [Extraction](archives.py) · [Radial equations](interior.py)

Shooting in the two documented brackets finds two hydrogen-matched radii, 0.07744 and 0.05284 solar radii. They give \(\log g=5.9061\) and \(6.2381\). Independently reading Figure 3 at 10,000 K gives 6.2274. This selects the denser branch. Its radius lies below the original two-error optical lower radius of 0.055 Suns. The unscaled donor and the separate transfer of its *dimensionless* structure to the optical box are both scored. At four sensitivity corners we vary the hydrogen mass fraction by ±0.00005 and move \(\log_{10}N^2\) and \(\log_{10} L_1^2\) in opposite directions by 0.01 dex. The resulting RMS coefficients range from 1.3982 to 1.4149 in units of \(\sqrt{R^3/(GM)}\), around the adopted 1.4062. Those examples measure sensitivity to the specified perturbations. Additional evolutionary histories or different kinds of stress require their own calibrations. [Cooling track](data/corsico-track.csv) · [Radial curves](data/corsico-1762.csv) · [Both shooting branches and sensitivity cases](data/kernels.json)

**Istrate et al.** The public MESA 7624 run with rotation, diffusion and initial 3.4-day binary period contains a 0.1967023-solar-mass helium star on its final cooling branch. Profile 577 supplies the hot primary control for J0651. Profiles 581 and 582 bracket the J0348 temperature. We retain every zone’s face mass and radius, density, sound speed and hydrogen fraction. The spin inertia follows by integrating the density and the apsidal constant by integrating Radau’s equation
\(x\eta'=6-\eta(\eta-1)-6(\rho/\bar\rho)(1+\eta)\), with \(k_2=(3-\eta_R)/[2(2+\eta_R)]\).
We normalize the density unit to the mass and volume in the same file. The raw cgs-to-solar conversion differed by about 0.08%. For the three retained MESA profiles the integrated total mass agrees with the supplied mass within 0.0002%. Tiny convective layers are neutralized for the stable mode calculation. The published stellar evolution includes mixing by rotation. The response is computed for spherical, nonrotating perturbations. [Istrate et al. archive](https://zenodo.org/records/2634020) · [Model identifiers and raw checksums](data/mesa-models.csv)

| Source interior | \(M/M_\odot\) | \(R/R_\odot\) | \(k_I\) | \(k_2\) | RMS at its own scale (s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Reconstructed helium model, 10,000 K | 0.1762 | 0.05284 | 0.04245 | 0.003189 | 64.81 |
| MESA 577, 16,652 K | 0.1967 | 0.04277 | 0.06695 | 0.009490 | 61.37 |
| MESA 581, 10,623 K | 0.1967 | 0.03572 | 0.08457 | 0.01624 | 54.51 |
| MESA 582, 9,603 K | 0.1967 | 0.03436 | 0.08947 | 0.01861 | 53.53 |

**Burkart et al.** The He10 model is a 0.20-solar-mass star at 9,900 K with a 26 s dynamical time and \(k_I=0.085\). Their energy normalization gives \(\|\xi_n\|_M^2=(GM^2/R)/(2\omega_n^2)\). Equations B5 and B22 therefore give \(w_n=2[Q_n(\omega_n/\omega_*)]^2/[15 k_I/(4\pi)]\). Read the 500 points in Figure 4, lower left, in radial order. The first mode carries 0.20177% of the port. Among the 500 modes, the total weight above 538 s is \(7.69\times10^{-9}\). The longest published period is about 23,035 s. For higher radial-order buoyancy modes assume the conventional monotone period ordering. A nonincreasing density implies \(\rho/\bar\rho\le1\), hence \(\eta\ge0\) by Radau and \(k_2\le3/4\). Using this deliberately broad bound, the unprinted buoyancy modes carry at most 0.03046% of the port. Allow 0.005 dex on each plotted log coordinate and half a last printed digit on \(k_I\). The resulting upper bound for **all** buoyancy modes is 0.24457%. The ratio that bounds the unprinted fraction cancels the dimensional clock scale. The phase rule in this project is a separate hypothesis from the damping or resonance locks studied by the authors. [Figure 4, Table 1 and Appendix B](https://arxiv.org/abs/1211.1393) · [All 500 amplitudes](data/burkart-he10.csv)

## Dynamic calculation and the faint secondary

For quadrupolar radial and horizontal displacements \(U,V\), set \(D=U'+2U/r-6V/r\). The inertia form is \(\int \rho r^2(U^2+6V^2)dr\). In \(G=M=R=1\) the compressive and buoyancy work is \(\int \rho r^2[c_s^2(D-gU/c_s^2)^2+N^2U^2]dr\), with the free-surface term \(\rho_Rg_R U_R^2\) for finite surface density. For self-gravity define \(F=-\rho U r^4+\int_0^r\rho(2U+6V)s^3 ds\). The negative field work is \(-4\pi [\int_0^1 F^2/r^6\,dr + F_\mathrm{ext}^2/5]\), where the exterior moment includes the boundary mass sheet. This is the integrated quadrupole Green function. Expand \(U/r\) and \(D/r^2\) in independent cubic splines. The excitation \(U=2r,V=r,D=0\) is represented exactly. Solve the symmetric generalized eigenproblem, then project the impulse using the mass matrix. [Quadratures and boundary terms](oscillations.py)

The finite calculations use 24, 48, 96 and 144 radial intervals and ten Gauss points per interval. They recover the published barotropic index-1.5 fundamental frequency squared 2.11937 and affine weight 0.98678. The static second moment from the finite modes agrees with the independent Radau value to within 0.01% on the finest grid for all four thermal models. Splittings between nearby modes vary with resolution. The complex sum and the independent static bound are the quantities used for the orbital comparison. Finite-resolution differences measure numerical sensitivity. The positive-spectrum interval bound is independent of the number of resolved oscillations. [Polytrope check](../method.md) · [Refinements, normalized mode weights and static integrals](data/kernels.json)

For J0651 the default faint star uses the index-1.5 spectrum. A separate carbon/oxygen check uses the seven input pairs of Fuller & Lai’s 0.60-solar-mass model. The [version 2 caption](https://arxiv.org/pdf/1009.3316v2#page=4) lists 8,720 K. The [version 4 caption](https://arxiv.org/pdf/1009.3316v4#page=4) lists 10,800 K with the same seven dimensionless frequencies and overlaps. Treat this as a structural sensitivity at a different temperature. Table 1 uses unit mass norm, so its tabulated \(Q_n^2\) needs only division by \(15k_I/(4\pi)\). Retain the fundamental and six buoyancy modes and rescale their dimensionless periods to the measured mass and radius. Allow \(k_I=0.16\)–0.18 using Burkart’s two carbon/oxygen models as sensitivity endpoints. All unprinted modes have combined amplitude inside a disc with radius equal to their residual weight. As \(k_I\) increases the known weights decrease by a common factor, making these discs nested. Use the largest disc and both extreme spin corrections to enclose all phases and intermediate inertia values. These are structural transfers across different model masses. [Fuller & Lai, Table 1](https://arxiv.org/abs/1009.3316) · [Burkart et al., Table 1](https://arxiv.org/abs/1211.1393)

## Reproduction

The checked-in reductions are sufficient for both the simulator and the scientific calculation. The simulator uses standard-library Python. The radial calculations use NumPy and SciPy, the plot uses Matplotlib and the original figure extraction uses Poppler. From the project root run

~~~sh
study=gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.overlap
src=gravity/compact_binary/strong_fall/moving_shell/stress/delay/structure/overlap
OPENBLAS_NUM_THREADS=1 python3 -m "$study.calibrate" --data "$src/data" --out build/stellar-overlap
python3 -S -m "$study.orbits" --out build/stellar-overlap
python3 -m "$study.plot" --out build/stellar-overlap
python3 -S -m unittest simulator.test_stellar_overlap
~~~

To repeat the original reductions, download the source PDFs and the Zenodo file rotation_diffusion_3.4.7z, MD5 35bb03bb1359a48524a85d8ed6ebe78b. Extract rotation_diffusion_3.4/LOGS1/profile577.data, profile581.data and profile582.data from the same directory into build/stellar-overlap/profiles. The extractor checks the PDF hashes, ordered samples and MESA zone counts. It writes the seven source CSVs, including the raw-profile SHA-256 manifest to the output directory. [Córsico PDF](https://arxiv.org/pdf/1408.6708) · [Burkart PDF](https://arxiv.org/pdf/1211.1393) · [MESA archive](https://zenodo.org/records/2634020)

~~~sh
python3 -S -m "$study.archives" --corsico build/binary-structure/corsico.pdf \
  --burkart build/stellar-overlap/burkart.pdf --profiles build/stellar-overlap/profiles \
  --out build/stellar-overlap
~~~

The three cases reuse published clocks. The two J0651 scores share an early ephemeris. The archived replay compares every pre-existing report to its previous snapshot in both standard preparations. [Signed orbital results](results/orbits.json) · [Replay](results/replay.json)
