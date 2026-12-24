# How the binding field contributes to inertia and weight

Choose a small laboratory held at rest in a static gravitational field. Its clock counts $d\tau=N\,dt$. Choose optical distance $\mathbf y$ so a local light front has coordinate speed $c$. The locally isotropic metric is then $ds^2=N^2(-c^2dt^2+d\mathbf y^2)$. Treat $N$ as constant across the internal system when finding its levels. Its gradient acts on the center in adiabatic translation. The earlier finite two-stream calculation supplies the rest clock and the long-wavelength massive dispersion in one direction. Here we extend its leading dispersion isotropically to three dimensions, use the measured elementary charges, and specify how they exchange a single electromagnetic field. Tidal variation, radiation during translation and intrinsic nuclear binding lie outside this derivation. [Two-stream calculation](../exchange_clock/derivation.md) · [Earlier atomic stress calculation](../../quantum_exchange/hydrogen_source/README.md)

## What moving the whole molecule measures

In the local optical frame set $c=1$ temporarily. Couple a conserved current to a single gauge potential by $\mathbf j\cdot\mathbf A-\rho A_0$. An isotropic quadratic field with the measured light speed still admits an impedance $\zeta$, normalized to one in the calibration laboratory. Its Lagrangian density is

$$
\mathcal L_f=\frac{|\dot{\mathbf A}+\nabla A_0|^2-|\nabla\times\mathbf A|^2}{2\zeta}.
$$

Gauss' equation gives $V_{ab}=\zeta q_aq_b/(4\pi r_{ab})$ in rationalized units. In Coulomb gauge the transverse current uses the projector $(\delta_{ij}-k_i k_j/k^2)/k^2$. Its inverse Fourier transform is $(\delta_{ij}+n_i n_j)/(8\pi r)$, with $\mathbf n$ the pair direction. Eliminating this same field to quadratic order in current and performing the Legendre transform gives the pair term

$$
H_D=-\sum_{a<b}\frac{V_{ab}}{2m_a m_b c^2}
\big[\mathbf p_a\cdot\mathbf p_b+
(\mathbf p_a\cdot\mathbf n_{ab})(\mathbf p_b\cdot\mathbf n_{ab})\big].
$$

Use Hermitian ordering internally. The coefficient of the square of a common center momentum is unaffected by this ordering. The free dispersion contributes $-\sum_a p_a^4/(8m_a^3c^2)$. Self energies are part of the measured isolated masses. These are familiar Darwin-order interactions. The construction identifies which low-energy electromagnetic inputs the Hajduch calculation requires. The conventional post-Newtonian treatment provides a cross-check on this limit. [Schwartz and Giulini](https://arxiv.org/abs/1908.06929)

Let $M_0=\sum m_a$ and write $\mathbf p_a=\boldsymbol\pi_a+(m_a/M_0)\mathbf P$, $\sum\boldsymbol\pi_a=0$. Let $T=\sum\pi_a^2/(2m_a)$ and $V=\sum V_{ab}$. In a stationary internal state with center at rest, the part of the energy quadratic in $P$ is

$$
\frac{P^2}{2M_0}
-\frac{P^2}{2M_0^2c^2}
\left\langle T+V+
\sum_a\frac{\pi_{a,\parallel}^2}{m_a}
+\sum_{a<b}V_{ab}n_{ab,\parallel}^2\right\rangle .
$$

The parallel direction is the chosen boost axis. The last two terms sum to zero. They are the expectation of the time derivative of $\sum_a \{r_{a,\parallel},\pi_{a,\parallel}\}/2$ for a stationary, closed Coulomb system with no surface traction. Consequently the coefficient of $P^2/2$ is the expansion of $1/(M_0+E_B/c^2)$, where $E_B=\langle T+V\rangle<0$. This computes inertial mass from the curvature of moving energy. Substituting a mass defect into a prescribed worldline action was unnecessary.

The isotropic result before imposing virial equilibrium is $(5T+4V)/3$ for the signed binding contribution. Direct radial and angular integrations also test directional cancellation. For hydrogen $2p,m=0$, the kinetic and field directional stresses are $+3/20,-3/20$ along the orbital axis and $+1/20,-1/20$ perpendicular to it, in reduced Hartrees. Both yield $-1/8$ for the binding part of inertia. In $1s$, retaining only electrostatics and free relativistic masses gives $+5/6$ in place of $-1/2$. [Exact state and direction checks](dynamics.py)

## What transporting the same molecule measures

At rest the Hamiltonian in optical coordinates, after subtracting isolated rest energies, is $H_N=T/N+\zeta(N)V$, with $V$ normalized at $N=1$. The Coulomb potential has degree $-1$. Scaling all relative coordinates by $1/(N\zeta)$ gives

$$
E_B(N)=N\zeta(N)^2 E_B(1).
$$

This holds for any Coulomb eigenlevel with moving nuclei at leading binding order. For an adiabatically transported preparation the force is $-\partial_N E_{\rm total}\,\nabla N$. Write $\Phi=c^2(N-1)$ and $\kappa=d\ln\zeta/d\ln N$ at $N=1$. Then

$$
M_{\rm inert}=M_0+E_B/c^2,\qquad
M_{\rm passive}=M_0+(1+2\kappa)E_B/c^2,\qquad
\mathbf a=-\frac{M_{\rm passive}}{M_{\rm inert}}\nabla\Phi .
$$

The weights coincide for constant primitive impedance and minimal charged coupling. A stationary interface gives an independent sufficient condition on impedance. Tangential electric and magnetic fields continuous on the same electrical channel give amplitude reflection $r=(\zeta_2-\zeta_1)/(\zeta_2+\zeta_1)$. Two-way transparency then equates its two impedances. The derivation presumes a sharp interface without sheet currents, surface dynamics or a matching transformer. A reversible relabelling of a single compact primitive charge lattice is multiplication by $+1$ or $-1$. Additional channels, smooth matching and distinct optical and electrical carriers require separate information. Light travel times alone admit any positive $\zeta$. At $N=13/15,\ \zeta=6/5$ the speed is unchanged and the binding ratio is $156/125$.

## Finite probes of electric work

On a periodic $2^3$ lattice solve Gauss' law with a positive charge and a negative charge. The zero-mean potential has Fourier eigenvalues $4\,{\rm popcount}(k)$ in lattice units. Summing the field energy over directed bonds gives $7/48$ for nearest sites and $5/24$ across a body diagonal. The explicit divergence at each of the eight sites recovers its charge. [Gauss solve and flux impulses](flux.py)

Another possible record is the energy change from sending one unit of current around a square. Let $W$ add one integer flux quantum on each traversed link. In electric energy $\zeta\sum_l e_l^2/2$, the mean costs of the forward and reverse impulses add to $4\zeta$, exactly, independently of the initial flux. A magnetic energy built from commuting loop shifts cancels. In a cyclic cutoff $-L,\ldots,L$ the correction on a common-circulation state is the factor $1-(2L+1)p_{\rm edge}/2$. On the seven-state witness the impulse sum is $5$ in the interior, and $50/17$ when $p_{\rm edge}=2/17$. For a stationary preparation the costs could be obtained from complete transition probabilities weighted by their signed energies. This is a mathematical test for a specified electrical probe and cutoff.

Allow a second local gauge-invariant interaction $C(N-1)\sum_x\rho_x^2/2$. Closed currents leave $\rho$ unchanged. All photon vacuum records and these closed-current impulse differences survive, yet an opposite-charge pair on the same site has $-C(N-1)$ relative to the separated self energies. A physical interaction of finite range could likewise give a term proportional to $\exp(-r/\ell)$. For $\ell=a_0/4$ its expectation in hydrogen $1s,2s,2p$ is respectively $1/27,13/3125,1/3125$. The chosen range and strength serve as witnesses. Identifying either with a numerical lattice spacing would impose an extra physical scale.

## A finite criterion that sees the charge endpoints

Compare $H_2/N_2$ with $H_1/N_1$ in the same resolved local basis, after transferring lengths, phase conventions and control energies by independent calibration. Write their difference as $D$. A signed impulse taking the local configuration $s$ into $t$ reads $D_{tt}-D_{ss}$. An open charge hop moves the charge and the connecting electric flux together, preserving Gauss' law. On a connected graph of such transfers, the signed work on a spanning tree determines every diagonal difference. If every allowed hop has work at most $\epsilon$ in magnitude, the range of the diagonal is at most $d\epsilon$, with $d$ the graph diameter.

For each allowed Hamiltonian matrix element, preparing $(|s\rangle+e^{i\phi}|t\rangle)/\sqrt2$ and taking energy differences at opposite phases measures its real and imaginary parts. Include all couplings permitted by the stated support. If the sum of absolute off-diagonal discrepancies in any row is at most $h$, the Hermitian norm of this off-diagonal part is at most $h$. Subtract the midpoint of the diagonal range. The variational eigenvalue inequalities now bound the change of **any normalized energy gap** by $d\epsilon+2h$. Exact agreement of both records gives $D=bI$ in the connected sector. This establishes finite-height binding universality in that sector. A common shift of its entire rest energy remains free. Absolute passive mass needs a reference reaction or a rest-clock comparison connecting sectors. A derivative inferred from finitely spaced heights also requires a regularity bound.

The explicit test uses distinguishable charges $+1,-1$ on four periodic sites with electric flux modulo five. Gauss' law leaves 80 configurations. The physical single-charge moves connect all 80, with diameter ten. A contact of strength $2/7$ produces zero closed-loop discrepancy and a normalized open-hop signal of $1/14$ between lapses $1$ and $4/5$. The tree reconstructs every diagonal difference exactly. A separate imaginary hopping perturbation produces zero site-to-site diagonal work and a nonzero phase signal. [Finite charge transfers and phase readouts](open_charge.py)

The same contact changes the work of separating **mobile quantum charges**. Give each particle hopping amplitude $-1/5$, the two winding shifts amplitude $-1/7$ each and each link electric energy $e_l^2/2$ for the least absolute flux representative. Compare the freely moving ground state with the same charges held on opposite sites, including the field's winding fluctuations in both ground states. This models adiabatically pinning the pair, with the work of the external holding control calibrated. The normalized separation work is $1.2941855523$ at $N=1$. Common clock weighting gives the same interval at $N=4/5$. The contact gives $1.2517105262$ there. Its change lies in $[-0.042475026193,-0.042475026010]$. Both laws have identical dynamics at the reference height.

For each Hamiltonian the matrix $12I-H_N/N$ is nonnegative, irreducible and has a positive diagonal. Start from the all-ones vector. Every component ratio after multiplication bounds its largest eigenvalue between the smallest and largest such ratio. Integer iteration with outward decimal rounding yields the intervals above in at most 340 multiplications. This is a certified finite model of separation work. It supplies neither a laboratory measurement nor a microscopic value of $C$. [Separation-work calculation](separation.py) · [Exact intervals and iteration counts](data/research.json)
