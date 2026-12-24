# Stellar work and the longest allowed return

## One action for two material responses

Use a spherical Newtonian fluid with zero surface pressure, mass $M$, radius $R$, and internal energy fixed by its density. The trial motion stretches a material point by $F(q)=\mathrm{diag}(e^q,e^{-q},1)$. Its determinant is one, so each mass element keeps its density. At quadratic order the kinetic energy is $I\dot q^2/2$, with $I=\int(x^2+y^2)\,dm$. This same $I$ determines the kinetic energy of rigid spin about the third axis.

The Newtonian interaction of each pair of mass elements scales as the inverse of their separation. Pair directions in the spherical equilibrium have an isotropic distribution. Write $\mathbf n$ for a unit pair direction. Expanding $1/|F\mathbf n|$ uses $\langle n_x^2+n_y^2\rangle=2/3$ and $\langle(n_x^2-n_y^2)^2\rangle=4/15$. The average is $1-4q^2/15+O(q^4)$. Thus the potential energy increases by $4|W|q^2/15$ and the small-oscillation frequency is fixed by the same action.

$$
k_I=\frac{I}{MR^2},\qquad \alpha_W=\frac{|W|R}{GM^2},\qquad
\lambda=\frac{\omega^2 R^3}{GM}=\frac{8\alpha_W}{15k_I},\qquad
\tau=\frac{2\pi}{\omega}.
$$

A uniform sphere gives $k_I=2/5$, $\alpha_W=3/5$, and $\lambda=4/5$. The degenerate nonrelativistic pressure law $P=K\rho^{5/3}$ gives the index-$3/2$ Lane–Emden star. Its moment and Newtonian binding integrals give $k_I=0.2045999$, $\alpha_W=0.8571429$ and $\lambda=2.2343260$. The density scale and pressure constant cancel at measured $M,R$. The spherical equilibrium, equation of state and return after one period are physical inputs. The identification of an oscillation period with a propagation delay requires its own test. [Ellipsoidal stellar dynamics](https://arxiv.org/abs/astro-ph/9404031) · [J0651 stellar structure and spin work](https://arxiv.org/abs/1109.2744) · [Calculation](stellar.py)

The inherited emitter still assigns a delayed amplitude fraction $\beta=(m_1-m_2)^2/[4(m_1+m_2)^2]$. It splits that fraction between the stars by their opposite mass fractions. For angular radiation frequency $\Omega=4\pi/P_b$ the multiplier and the orbital spin feedback are

$$
H=(1-\beta)+\beta\frac{m_2 e^{-i\Omega\tau_1}+m_1 e^{-i\Omega\tau_2}}{m_1+m_2},
\qquad D=\frac{3s(I_1+I_2)}{\mu a^2}.
$$

Here $s$ ranges from zero to one in the J0651 spin-work sensitivity, $\mu$ is the reduced mass and $a$ the binary separation. Prompt GR and the native directional law independently calculate the same leading circular rate. Both divide by $1-D$. The material radiation law multiplies the native luminosity by $|H|^2$. The numerical test recovers the orbital derivative directly from outgoing energy divided by the binding-energy slope. The stored line work, two outgoing streams and signed phase follow the existing source law. The older fixed quarter, the mixed stellar prescription, the uniform sphere and the new calculations can all be replayed. [Emitter and line-work derivation](../impedance.md) · [Direct velocity calculation](../../../../../j0651/secondary/orbit.py)

## Independent check on the stellar approximation

Integrate Lane–Emden from its regular centre to the first zero. Accumulate $\int r^2dm$, $\int Gm\,dm/r$ and the static quadrupole Radau equation,

$$
r\eta'=6-\eta(\eta-1)-6(\rho/\bar\rho)(\eta+1),\qquad
k_{2,\mathrm{aps}}=\frac{3-\eta(R)}{2[2+\eta(R)]}.
$$

The index-one solution provides analytic checks of the radius, inertia and static tide. The binding integral agrees with $3/(5-n)$ for each tested index. For $n=3/2$, the static apsidal constant is **0.14327877**. The one-coordinate action gives $3k_I/(2\lambda)=0.13735679$. This quantifies a physical approximation even with the differential equations integrated accurately. [Profile code](stellar.py) · [Independent published polytropic tide calculation](https://doi.org/10.1093/mnras/stz3215)

In a second calculation let the fluid move with displacement $\nabla(fY_{2m})$ and use a basis of $f_j=r^{2+2j}$. With $G=M=R=1$, the Eulerian density change is $\delta\rho_j=-\nabla\cdot(\rho\nabla(f_jY_{2m}))/Y_{2m}$. Its gravitational potential $\delta\Phi_j$ follows from the interior and exterior quadrupole Poisson integrals with a vacuum exterior. For the barotrope the mass and stiffness matrices are

$$
M_{ij}=\int_0^1\rho(r^2 f_i'f_j'+6f_i f_j)\,dr,\qquad
C_{ij}=\int_0^1 \delta\rho_i\left(\frac{c_s^2}{\rho}\delta\rho_j+\delta\Phi_j\right)r^2\,dr.
$$

The lowest eigenvalue of $C v=\lambda M v$ falls from 2.234326 for one basis function to 2.120930 for two, 2.119377 for three and **2.119373** for five. The five-function static tide gives 0.14327877. Repeating the quadratures at 48 and 96 points keeps the displayed digits. The published quadrupole table gives **2.119**. These checks quantify numerical and trial-shape effects for this fluid. They carry no accuracy guarantee for the real white-dwarf interior. [Fluid calculation](modes.py) · [All refinements](results/modes.json) · [Mardling and Aarseth, Table 1](https://adsabs.harvard.edu/pdf/2001MNRAS.321..398M#page=5)

## A bound for every allowed distribution of return times

At J0348 write $q=m_{\rm NS}/m_{\rm WD}>1$, and $a=q(q-1)^2/[4(q+1)^3]$ for the fraction of total amplitude delayed in the white dwarf. Keep all contact weights nonnegative. Let the white-dwarf return phases lie anywhere in $[0,\Phi]$ and the neutron-star phases in $[0,\eta]$. Take $\Phi$ from one fundamental period at the trial mass and radius. A packet may split into any number of parts. There is no assumption about their distribution inside either interval.

1. Put every white-dwarf return at $\Phi$ and every neutron-star return at zero. The resulting complex amplitude is $H_*=(1-a)+ae^{-i\Phi}$. Write its phase as $-\alpha$. Since $0<a<1/2$ and $\Phi<\pi/2$, $0<\alpha<\Phi/2$.
2. Project every possible contribution onto $H_*/|H_*|$. A return at phase $\phi$ contributes its weight times $\cos(\phi-\alpha)$. For the white dwarf the smallest projection occurs at $\Phi$. For the neutron star it occurs at zero when $\eta\le2\alpha$. The original stellar ranges give $\eta<0.00000327$ rad and $\alpha>0.0475$ rad at the slowly rounded fluid frequency. Thus every allowed amplitude has modulus at least $|H_*|$. The schedule at the two endpoints attains that value.
3. The smallest transmitted power is exactly $1-4a(1-a)\sin^2(\Phi/2)$. At fixed $q$ the magnitude of the prompt rate grows as $m_{\rm WD}^{5/3}$ and the longest period grows as $R_{\rm WD}^{3/2}/\sqrt{m_{\rm WD}}$. The slowest decay therefore uses the smallest white-dwarf mass and largest radius. As $q$ rises, the prompt magnitude grows as $q/(1+q)^{1/3}$ and $a'=(q-1)(5q-1)/[4(q+1)^4]$. Inserting the largest permitted phase gives a lower bound of 0.0551 on the logarithmic derivative of the decay magnitude with respect to $q$. The minimum mass ratio gives the global extreme. [Executable domain and slope checks](study.py)

Using $\lambda=2.1185$ admits the slower edge of the published rounding. The maximum white-dwarf delay is **346.64159 s**. The most favourable signed decay is **−232.86933 fs/s** with a numerical allowance of $10^{-10}$ fs/s. The observed band begins at −232.80777 fs/s. The one-coordinate model gives −233.26353 fs/s by the same proof. An independent interval calculation divides each mass and ratio interval into 32 parts and carries the whole radius intervals through each cell. Its more conservative upper limits for the affine and tabulated rules are −233.25348 and −232.86054 fs/s. [Machine-readable bounds](results/orbits.json)

Inverting the sharp expression at 0.166 solar masses, $q=11.44$ and 0.075 solar radii gives $\lambda=2.1014661$ and **348.04365 s** at the radio-band edge. With a fixed time ceiling the same prompt-mass and mass-ratio monotonicities give the most favourable result at these same masses. Any shorter white-dwarf time ceiling excludes the whole box under the stated assumptions. A stratified star can have slower modes. Signed couplings, multiple returns beyond one period or a different optical mass calibration also change the premises. The existing joint optical-spectrum witness already brings both laws into the radio band. [Spectra and correlated witness](../../spectra/README.md)

## Stratified helium-star comparison

After obtaining the single-period bound, we checked the published $T_{\rm eff}=9500$ K stellar models of Córsico and Althaus. Figure 18 gives quadrupole periods versus mass. Two actual vertices lie inside the original J0348 optical box. We read the fundamental and the ordered low-frequency buoyancy branches at these vertices from the vector figure. Major ticks set the mass scale and the logarithmic period scale. One percent in period exceeds half the plotted line width and preserves both reported mode brackets. This graphical allowance applies to the drawing only. The authors evolved their own radii, compositions and thermal histories. We use their periods at their stated temperature without rescaling to J0348 or interpolating across a shell flash. [Original evolutionary calculation](https://arxiv.org/abs/1408.6708) · [Source fingerprint and extracted values](results/helium-models.json)

Use the favourable $q=11.44$ and a prompt compact-star return for this sensitivity. At 0.1706 and 0.1762 solar masses, respectively, the two fundamental periods give −251.33 and −265.39 fs/s. Putting all the white-dwarf delay at an unknown first-quadrant phase reaches the radio-band edge at 538.53 and 701.89 s. The first plotted modes beyond these thresholds are $g_8$ and $g_{12}$. For a fraction $b$ of the white-dwarf amplitude in that mode, solve $|(1-a)+a[(1-b)e^{-i\phi_f}+b e^{-i\phi_g}]|^2$ times the prompt rate for the band edge. Alternatively, redirecting a fraction $b$ from the fundamental to any mixture of any phases can change $H$ by at most $2ab$. Applying that inequality even at the slower edge of the graphical fundamental gives $b\ge0.11576$ and $b\ge0.19555$. These fractions refer to the returning white-dwarf channel. No coupling strength is supplied by the diagram or by the orbital data independently. A calculation of that coupling from a thermally matched interior could test these thresholds without fitting the radio rate. [Reproduction code](evolution.py)

~~~sh
curl -fsSL https://arxiv.org/pdf/1408.6708 -o build/binary-structure/corsico.pdf
python3 -S -m gravity.compact_binary.strong_fall.moving_shell.stress.delay.structure.evolution --pdf build/binary-structure/corsico.pdf --out build/binary-structure
~~~

## Independent binary control

For J2222 the nonzero eccentricity is included in both rates. The prompt enhancement is $(1+73e^2/24+37e^4/96)/(1-e^2)^{7/2}$. Apply the finite contact transfer separately at each harmonic, normalized by the published orbital quadrupole sum. Use the existing outward-bounded harmonic weights and assign the omitted power any transmission between zero and one. For a maximum inter-contact time $T$, each harmonic's loss is bounded by $4\beta(\pi nT/P_b)^2$ from the pairwise cosine identity. The unassigned positive weight enters the bound once. The uncertainty calculation includes two quoted period, eccentricity and Shapiro mass errors, the full stated radius ranges and all the paper's alternative Galactic corrections as sensitivities. The nominal score uses the authors' adopted correction and intrinsic error. [Archive transcription](j2222.json) · [Harmonic bounds](../response.py) · [Original observations](https://arxiv.org/abs/2107.09474)
