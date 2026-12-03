# Fourteen photon directions suffice for the local diffusion coefficient

Take a cell containing photons, ions and electrons at a common background temperature. The incoming state specifies direction, transverse electric polarization, photon energy, the baryon-to-photon enthalpy ratio R = 3ρ_b/(4ρ_γ), and the free-electron density. The target here is the first dissipative correction to a long-wavelength sound wave when many scatterings occur in one wave period.

## What one collision transfers

For each of the six coordinate-axis directions take weight 1/15. For each of the eight cube diagonals take 3/40. These are the nodes and normalized weights of the 14-point, degree-five Lebedev quadrature. The weights sum to one. For P_n = I − nnᵀ, every entry of the projector is rational, including on the diagonals. The angular averages of nᵢnⱼ and nᵢnⱼnₖnₗ are the isotropic second and fourth moments. For example ⟨n_z²⟩ = 1/3, ⟨n_z⁴⟩ = 1/5 and ⟨n_x²n_z²⟩ = 1/15. [Lebedev’s spherical quadrature](https://www.mathnet.ru/eng/zvmmf6092) · [Tabulated degrees and nodes](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.lebedev_rule.html)

Represent the transverse polarization and energy in a ray by its positive coherency matrix. Let M be the sum of incoming matrices. A dipole driven by the incident electric field scatters into direction n with output matrix (3/2)w_n P_n M P_n. Its trace is the outgoing energy in that ray. The sum of the traces is tr M because ⟨P⟩ = 2I/3. Opposite outputs balance in the rest frame of the electron. The incoming net momentum is transferred to matter to leading order in photon energy divided by electron rest energy. A beam arriving along z and scattered along x becomes fully y polarized. An isotropic rule that randomizes polarization can conserve the same total energy and give the same total impulse, while predicting a different reading behind a polarizer. [Exact rational calculation](collision.py)

For a material drift in one direction, normalize photon enthalpy to one and baryon enthalpy to R. A step of optical thickness u transfers impulse J = u(v_γ−v_b)/[1+u(1+1/R)]. Photon velocity changes by −J and material velocity by J/R. This implicit step conserves combined momentum v_γ+Rv_b and reduces the slip by 1/[1+u(1+1/R)] for every positive step. With common velocity, adiabatic baryon loading and photon pressure ρ_γ/3, the sound speed squared in units c = 1 is 1/[3(1+R)]. The photon optical depth increments by u and the baryon drag depth by u/R. [Finite drag and tests](../../../../simulator/test_recombination.py)

## Why polarization changes the blurring

For real symmetric M, summing the outgoing matrices gives K(M) = 7M/10 + I tr(M)/10. Each traceless component of this linear-polarization tensor retains 7/10 of its value on the next scattering.

A general polarization coherency matrix is Hermitian and can include circular polarization. Expanding the projectors with the same fourth angular moment gives K(M) = (6M + Mᵀ + I tr(M))/10, where the superscript denotes ordinary transpose. The imaginary antisymmetric part therefore retains 1/2. Streaming an unpolarized brightness dipole in this calculation sources only the real symmetric part. [Exact tests for both polarization components](../../../../simulator/test_recombination.py)

To compute the shear driven by streaming along z, set A_n = n_z²−1/3. The unpolarized unit source on each ray is S_n = w_n A_n P_n/2. Its sum is diag(1,1,−2)/45. Its brightness quadrupole is Q₀ = Σ A_n tr(S_n) = 4/45.

Solve the finite collision balance X = S + KX, where K distributes the integrated tensor back into rays by the dipole rule. The integrated traceless part is (10/3)Σ S_n. Substituting it into the ray equation gives Q = Σ A_n tr(X_n) = **16/135**. The formula solves a three-by-three tensor relation by finite arithmetic. The source on its own gives Q₀. The change to Q comes from repeated polarized scattering.

The brightness dipole of a small drift is 4n_z v_γ. Its streaming term produces the source −4S_n ∂_z v_γ. Taking the momentum moment multiplies the induced quadrupole by 3/4, since the photon momentum per unit energy is 4v_γ/3. The viscous term in the photon velocity equation is therefore (3Q/κ)∂²_z v_γ, where κ = a n_e σ_T is the positive opacity per comoving length. Eliminating the baryon slip to the same order gives the amplitude damping length squared

$$
k_D^{-2}=\sum_j\frac{\Delta\eta_j}{6\kappa_j}
\left[\frac{R_j^2}{(1+R_j)^2}+\frac{9Q}{1+R_j}\right],
\qquad 9Q=\frac{16}{15}.
$$

The first term comes from accelerating the baryons. Substituting v_b ≈ v_γ−(R/κ)∂_ηv_γ into total momentum brings in R²∂²_ηv_γ/κ. The leading acoustic relation ∂²_ηv_γ = ∂²_zv_γ/[3(1+R)] supplies its coefficient. The wave amplitude damping rate is half the coefficient of velocity friction in the second-order wave equation. Sound travel through the same intervals is Σ Δη_j/√[3(1+R_j)]. These are the standard tight-coupling coefficients derived here on a finite angular set. The sky forecast uses the full transport equations where tight coupling breaks down. [Conventional diffusion and drag calculation](https://arxiv.org/abs/astro-ph/9510117) · [CLASS thermodynamics](https://github.com/lesgourg/class_public/blob/v3.4.4/source/thermodynamics.c)

The exact angular result has a finite scope. The 14 rays give ⟨n_z⁶⟩ = 7/45, differing from the isotropic 1/7 by 4/315. Finer redshift cells cannot repair that angular difference. A calculation of higher multipoles or arbitrary incident images needs additional directional information. The number and orientations of the rays specify the numerical representation. [Sixth-moment counterexample](../../../../simulator/test_recombination.py)

## The finite history used here

From redshift five million onward the transport reconstruction reads z and the free-electron fraction from HyRec. The specified flat expansion supplies conformal time, and the baryon and photon densities supply R. The optical depth builds up from the receiver. Its product exp(−τ)κ peaks at last scattering, while the accumulated baryon drag depth crosses one at a later epoch. The compact diffusion sum uses the opacity ∝ x_e(1+z)²α²/m_e². At the early boundary the calculation supplies an incoming radiation-era diffusion variance and bounds incoming sound travel between η_i/√[3(1+R_i)] and η_i/√3. For the mass trial the sound half-width there is 0.00000184 Mpc. Coarsening the tabulated history eightfold changes the drag ruler by 0.00322 Mpc and the damping wavelength by 0.00715 Mpc. These mesh differences measure numerical sensitivity on the supplied history. [Independent reconstruction](history.py) · [Comparison against the transfer solver](validation.json)
