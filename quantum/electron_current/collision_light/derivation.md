# From an electron collision to one detected photon

## What the local interaction supplies

Hold the proton fixed, send the incident electron along $+z$ and prepare the target electron in $1s$. The selected outgoing electron lies in the $xz$ plane with positive outgoing $x$ momentum. In atomic units the trial generator is

$$ H=h(1)+h(2)+1/r_{12},\qquad h=-\tfrac12\nabla^2-1/r. $$

This is ordinary nonrelativistic Coulomb dynamics. The independent physical inputs include the charges, masses, Coulomb interaction, fermionic exchange and the ordinary transverse electromagnetic field. No collision angle, lifetime, or polarization supplies a coupling. The calculation asks how little of this dynamics a specified measurement can retain.

Gauging a matrix element between positions $u,v$ multiplies it by the electromagnetic link phase. For a spatially constant vector potential the gauged finite Hamiltonian is $e^{iq A X/\hbar}H e^{-iq A X/\hbar}$. Differentiating gives the uniform current $J=q i[H,X]/\hbar$. Hence for two eigenstates its magnitude is $|q(E_f-E_i)X_{fi}|/\hbar$. The collision uses the spatial transition charge from the same orbitals. This fixes the relative normalization of the long-wave electric dipole and charge once the Hamiltonian and gauging are chosen. Spatially varying transverse additions require further physical information.

The scattering reference uses the Coulomb potential down to arbitrarily small separation. Mesh spacing sets numerical resolution. The photon readout bound alone supplies no evidence for a smallest physical length.

A counterexample illustrates that qualification. On two finite sites add a gauge-invariant local cost $U n_{u\uparrow}n_{u\downarrow}$ to hopping of strength $t$. Every one-electron matrix element, energy gap and uniform current stays the same for every $U$. In the singlet sector the singly occupied state couples to the symmetric doubly occupied state with matrix element $2t$. Their maximum transfer probability is $16t^2/(16t^2+U^2)$. It is one at $U=0$ and one half at $U=4t$. Thus finiteness, charge conservation and one-electron radiation leave a genuine ambiguity in a two-electron collision. The Coulomb choice used here adds physical content.

## Solving the collision

Each radial element uses Gauss–Lobatto nodes, a shared endpoint, a stiffness matrix for the derivative and positive quadrature weights. Reduced radial functions vanish at the origin. The first target functions are the hydrogenic $1s,2s,2p$ shapes. Higher radial Laguerre functions span both additional bound states and positive-energy pseudostates, which represent packets of continuum states. A common taper goes to zero at 28 Bohr radii. Diagonalizing the radial Coulomb Hamiltonian in this space gives the target energies and transition moments. The analytic shapes of the three lowest trial orbitals are prior information from the hydrogen problem.

For total orbital angular momentum $L$, a channel is one target orbital and one projectile angular momentum coupled to $L$ with incident parity. Write $B$ for the corresponding product basis and $P_{12}$ for electron interchange. The interior equation is

$$ B^\dagger(H-E)(1+\sigma P_{12})B\,u=0,\qquad \sigma=+1,-1. $$

The two signs give singlet and triplet scattering. The identity $P_{12}H=HP_{12}$ permits a single projection. On products with both orbitals in the target space, antisymmetrization duplicates or annihilates some coefficient vectors. Adding a unit multiple of the orthogonal projector onto this null space fixes their numerical representative and leaves the physical solution invariant. Each Coulomb multipole comes from the inverse radial Poisson matrix with regular inner and exterior decaying-multipole boundary conditions. Local direct terms and the exchange integral are evaluated with the same weights. A sparse factorization and an iterative nonlocal correction solve the equations. Open channels match flux-normalized outgoing Riccati–Hankel waves and closed channels match decaying waves.

In each retained partial wave subtract the finite-box first direct Born amplitude from the solved column. Add the all-angle direct Born amplitude computed from the same target transition charge. This supplies the known long-range, first-order dipole amplitude and avoids counting the low partial waves twice. It leaves higher orders beyond the angular cutoff and interactions outside the box approximate. The measured amplitude for target $a=(l,m)$ has the correction

$$ f_{a m}-f^B_{a m}={\sqrt{\pi}\over i\sqrt{k_i k_f}}
 \sum_{L,j}\sqrt{2L+1}\,i^{L-j}
 \langle l m,j\,{-m}|L0\rangle Y_{j,-m}(\theta,0)\,[S-1-S^{B(1)}]_{aj,i}. $$

The direct term uses the Fourier transform at $\boldsymbol q=\boldsymbol k_i-\boldsymbol k_f$ and the proton contribution in the elastic channel. Differential cross sections are $k_f/k_i$ times squared amplitudes, averaged with unpolarized spin weights $1/4,3/4$. Elastic and each excited channel have their own final momentum. The ratio denominator includes $2s$ and all three $2p$ magnetic substates. A dipole photon selects only $2p$. The source code and tables track the signed complex amplitude through both calculations. [Radial basis](radial.py) · [Scattering equations](scattering.py) · [Measured amplitudes](readout.py)

## What can be discarded after the collision

Reflection symmetry gives $a_{-1}=-a_{+1}$ in each spin channel. In Cartesian coordinates the emitting dipole has two amplitudes, $d_x=-\sqrt2\,a_{+1}$ and $d_z=a_0$. Tracing over the unobserved electron spins gives

$$ W=\tfrac14 d_s d_s^\dagger+\tfrac34 d_t d_t^\dagger. $$

The scattering speed factor is common to the two sublevels. Its product with $\operatorname{tr}\,W$ supplies the differential intensity. All ideal polarization analyzer probabilities conditional on emission depend on three normalized Stokes components. In the published axes these are $2\lambda-1,-2\sqrt2\,R,2\sqrt2\,I$, where $R+iI=\langle a_1 a_0^*\rangle/\langle|a_0|^2+2|a_1|^2\rangle$. A binary analyzer along the unit Stokes vector $n$ gives $(1+s\cdot n)/2$. The largest probability error between two normalized descriptions is $\|s-s'\|/2$, attained by a suitable analyzer. Fitting the nearest pure state therefore costs exactly $(1-|s|)/2$. Opposite circular states have identical populations and identical linear-analyzer statistics, and give opposite outcomes at a circular analyzer.

**A finite precision statement.** Round each component of $s$ to the nearest of 256 equally spaced values in $[-1,1]$. The vector rounding error is at most $\sqrt3/255$. Project onto the closed unit ball, a Euclidean contraction. The implementation uses an integer square root rounded outward in units of $2^{-16}$ of one integer coordinate. That last step changes the vector norm by at most $2^{-16}/255$. Three bytes thus suffice for *every* binary polarization analyzer at the specified scattering bin with absolute probability error below **0.00340**. This count excludes the bin label, absolute intensity and the calculation or measurement used to prepare the state. The minimum byte count at this tolerance is open. An unrestricted physical Stokes vector has three independent real components.

**A finite angular average.** Electric-dipole intensity in direction $n$ is proportional to $\operatorname{tr}W-n^T W n$. Its directional mean is $2\operatorname{tr}W/3$. Three orthogonal directions integrate this exactly for an arbitrary spatial dipole. For the planar collision, two equal-weight directions with $(n_x,n_z)=(1,1)/\sqrt3,(1,-1)/\sqrt3$ and $n_y=1/\sqrt3$ suffice. Their $xz$ dyadic moments average to $I_2/3$. Every single ray has a projected dyadic of rank at most one, so two are necessary for a direction-sampling rule valid for every planar dipole. This is a quadrature for one observable. Other detectors can look in any direction. The result assumes an electric dipole, a resolved scattering plane and the stated spin preparation. [Exact rational checks](bounds.py) · [Polarization definitions and experimental geometry](https://mural.maynoothuniversity.ie/id/eprint/9790/1/MC-Direct-Measurement-2004.pdf)

## A finite observation time for the photon frequency

For the isolated atom use reduced mass $\mu$. With radial moment $D=\langle 1s|r|2p\rangle$ in relative Bohr radii and dimensionless energy gap $g$, the ordinary dipole rate is

$$ \Gamma={4\over9}{\mu c^2\over\hbar}\alpha^5 g^3D^2. $$

The pointwise finite-time certificate below uses the analytic transverse current profile of the same low Coulomb orbitals. For $x=\omega/\omega_0$, let $b=(2k_0a/3)^2$, $B=m_p/(m_p+m_e)$, and let $c$ run over $B,1-B$. Up to the resonant normalization,
$F(x)=\sum_c c/(1+b c^2x^2)^2$. The fixed-proton version has the single term $c=1$. Take a bare prepared excited atom, the ordinary photon vacuum, a rectangular observation interval, and first-order emission into $1s$. The ratio of $P(T)/T$ to its on-shell value is

$$ \int_0^\infty j(x)K_A(x-1)\,dx,\quad j(x)=x[F(x)/F(1)]^2,\quad
 K_A(u)={1-\cos(Au)\over \pi A u^2},\quad A=\omega_0T. $$

The kernel has unit integral on the full real line. For $0\le x\le2$ it is even about resonance, so the first derivative cancels. There $|j''|\le M=(1+b)^4(48b+640b^2)$, obtained by differentiating each positive current factor and applying the product rule. The central error is at most $2M/(\pi A)$. Both discarded flat tails together are at most $4/(\pi A)$. The positive high-frequency contribution is bounded by $8H/(\pi A)$ where $H\ge\int_2^\infty j(x)/x^2\,dx$. For each port with $v=bc^2$ choose a dyadic split $S\ge2$ satisfying $vS^2\ge1$. Each octave below $S$ contributes at most one to $\int dx/x$. The remaining integral is at most $1/(8v^4 S^8)$. Weight the single-port bounds by the positive fractions of the on-shell **amplitude** and use convexity of the square. These operations give a rational bound independent of any finite time extrapolation.

At $A=40000\pi$, the on-shell value alone has relative error below **0.000193**. A finite frequency sum can also be evaluated. Set $x_k=1+k/40000$ with $|k|\le1024$. The kernel quadrature weights are $1/2$ at zero, $2/(\pi^2 k^2)$ for odd $k$, and zero at other even $k$. The untruncated flat lattice sums to one by the odd inverse-square identity. The two missing lattice tails have weight at most $4/(\pi^2\,1024)$. Pairing opposite nodes bounds its central curvature error as in the integral. The 1,025 positive terms can be summed more sharply with outward-rounded rationals. The computed finite sum is **0.9998021** times the on-shell rate and differs from the ordinary full finite-time integral by less than **0.000391** of that rate. The special window is about 8.11 ps, much shorter than the measured lifetime. A single physical cavity mode would give a different time dependence. Photon recoil of the centre of mass, radiative shifts, multi-photon processes, other final levels and all-order survival are outside this certificate. [Certificates and finite summation](bounds.py) · [Transverse current and recoil derivation](../radiation/derivation.md)

## Why the same shortcut fails inside the collision

For one normalized charge kick $e^{i q z}|1s\rangle$, completeness gives the **exact** omitted squared norm after keeping $1s,2s,2p$. It is one minus $[1+q^2/4]^{-4}$, $|M_{2s}|^2$, and the sum over $|M_{2p}|^2$. The energy-weighted sum is $q^2/2$ Hartree, since translating momentum adds $q p_z+q^2/2$ and the ground state has zero mean momentum. Above any excitation energy $E_c>3/8$, the omitted norm squared is at most $[q^2/2-(3/8)(|M_{2s}|^2+\sum|M_{2p}|^2)]/E_c$. Across the six ratios the total omitted fraction for this one-kick state ranges from 0.737 to 0.997. This fraction describes the prepared kick. Experimental ionization probabilities also depend on the scattering dynamics. [Analytic charge matrix elements](../radiation/hydrogen.py) · [Per-angle bounds](results/bounds.csv)

For an actual finite incident wave packet, let $P$ project onto the retained channels and evolve $\psi_P$ with $PHP$. Duhamel's identity and unitarity give

$$ \|\psi(T)-\psi_P(T)\|\le \|\psi(0)-\psi_P(0)\|
       +\hbar^{-1}\int_0^T\|(1-P)HP\psi_P(t)\|\,dt. $$

The residual norm squared is the expectation of $PH^2P-(PHP)^2$ on a state in the appropriate operator domain. For normalized states the norm bound also bounds the error in any selected event probability. A bound on a ratio additionally needs a lower bound on its denominator. The on-shell calculation conserves flux **inside its retained channels**. Neither that flux check nor agreement of successive bases supplies the missing norm over the physical ionization continuum. The beam packet, finite collision time, omitted-channel residual and denominator bound are the outstanding ingredients for a certified scattering ratio.

## What carries over to gravity

With universal proper-time transport, the same $2p-1s$ internal energy difference adds $\mu\alpha^2g$ to the rest mass. This is a conditional prediction for passive inertia and weight. A flat-space photon measurement can test $g$ and charge response while leaving an additional curvature-dependent interaction undetermined. Independent molecular-ion mass comparisons address binding inertia. A gravitational measurement on the prepared hydrogen transition would test a further statement. [Mass-defect measurements and conditions for universal fall](../../../gravity/material_universality/charged_binding/README.md)
