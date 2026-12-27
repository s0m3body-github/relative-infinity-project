# Why a phase can prevent binding

[Results](README.md) · [Prior predictions](node-plan.md) · [Test of the local equation](filter.json) · [Packets](nodes.json)

## The initial states agree on all pairs

A site can be empty or contain one, two or three identical bosons. On a one-dimensional chain use nearest-neighbour hopping $-1$ and on-site energy $U n(n-1)/2$. The system is isolated during a collision. There is no reaction variable. Total crystal momentum $P$ is conserved modulo $2\pi$. Equivalently, on symmetric three-coordinate waves,

$$H\psi(x)=-\sum_{j=1}^3[\psi(x+e_j)+\psi(x-e_j)]+U\sum_{i<j}\delta_{x_i x_j}\psi(x).$$

Select the launch branch $A$ in which all three wave numbers satisfy $\sin(2k)<0$. Reflect space to produce $B$. Each slot of $B$ has support in the complementary open set. Hence $\operatorname{Tr}_j |A\rangle\langle B|=0$ for every $j$, including for full off-diagonal matrix elements. The normalized waves

$$\psi_\phi=(A+e^{i\phi}B)/\sqrt2$$

have the **same complete two-body reduced density operator** as the incoherent half-and-half mixture. The same holds for the one-body state. Every measurement confined to these marginals at launch has the same statistics, including all positions, momenta and currents of a pair and the expectation of the plain Hamiltonian. This does not imply equality of the total energy distributions or of joint three-body observables. A measurement of the product of three reflection operators could distinguish the two parities immediately.

Even observables have the mixture value plus a cosine term since reflection interchanges the branches. Odd observables have only a sine term. At zero interaction the propagator factorizes into three identical one-body operators, so the pair equality persists. With collisions, the time derivative of a pair marginal can involve all three particles. An allowed future interaction can expose the difference with just a local count. This gives a concrete test of the [rule for dropping state](../../../simulator/observation.md#which-physical-distinctions-can-we-remove).

## A defect at just one configuration

Use an infinite line and a fixed translation sector. Take three real wave numbers with distinct velocities $v_j=2\sin k_j$. Set $E=-2\sum\cos k_j$, $P=\sum k_j$. In the ordered region $x_1\le x_2\le x_3$ let

$$B_k(x)=\frac16\sum_{\pi\in S_3} A_\pi \exp(i\sum_j k_{\pi(j)}x_j),\qquad
A_\pi=\prod_{i<j}\left(1-\frac{iU}{v_{\pi(j)}-v_{\pi(i)}}\right).$$

Extend by boson symmetry. The six terms solve the free equation at distinct sites, including sites just one step apart. At a single coincidence of slots with wave numbers $p,q$, group terms exchanged across that face. The difference equation requires the swapped coefficient divided by the original to be $(v_q-v_p+iU)/(v_q-v_p-iU)$. The product gives this ratio. One hop can reach the triple from the face. The common value of the six-term expression is used there.

At the origin $B_k(0)=1$. For a fixed first wave number $k_i$ the two coefficients sum to $2\prod_{j\ne i}(1+iU/(v_i-v_j))$. For the last wave number take its complex conjugate. These identities follow by summing the remaining two orderings. Summing over $i$ cancels the linear and quadratic terms at the origin by partial fractions. Substituting the six neighbours at the triple gives

$$
R=\big((H-E)B_k\big)(0)=3U-E-2\sum_i \Re\left[e^{-ik_i}
\prod_{j\ne i}\left(1+\frac{iU}{v_i-v_j}\right)\right].
$$

The constant cancels $-E$. The term linear in the product cancels $3U$ since $\sum_i v_i\sum_{j\ne i}(v_i-v_j)^{-1}=3$. What remains is twice $U^2$ times the second divided difference of $\cos k$ in $v$. The first divided difference is $-\tfrac12\tan((k_i+k_j)/2)$. Subtract successive first differences and divide by $v_1-v_3$ to obtain

$$
R=-\frac{U^2}{4\prod_{i<j}\cos((k_i+k_j)/2)}
  =\frac{2U^2}{E-2\cos P}.
$$

The last step uses $4\prod\cos((k_i+k_j)/2)=\cos P+\sum_i\cos k_i$. At a translated triple multiply by $e^{iPx}$. At fixed $P$ the residual is a single vector supported at the origin of the relative lattice. Equal velocities and singular denominators are excluded from this calculation.

Triple occupation as the obstruction to ordinary Bethe factorization is established work. See [Choy and Haldane](https://collaborate.princeton.edu/en/publications/failure-of-bethe-ansatz-solutions-of-generalisations-of-the-hubba/) and the related SU(N) expression in [Manmana et al., Eq. 5](https://arxiv.org/pdf/1108.2327#page=3). Their displayed formula has a positive prefactor. Here the sign follows from the bosonic coefficients above, hopping $-1$ and taking $H-E$. The [explicit coordinate substitution](energy_filter.py) gives $-1.69689066991456$ at $(1.6,-0.9,-0.7)$ and $U=-2$. We use the sign tested in these conventions without inferring an error in the other model. For an example with two bosons and a fixed impurity see [Braak et al.](https://arxiv.org/abs/1403.6875). Here all three objects move. We make no priority claim.

## What the cancellation proves

At $P=0$, $B_k(x)-B_k(-x)$ is an exact odd solution. The two residuals cancel. Every triple vanishes, and any extra real on-site triple energy therefore has exactly zero effect on this sector. This latter statement holds on a ring too, by invariance of the odd subspace. At $P=\pi$ the same reflection argument applies.

For a scattering statement take smooth wave packets at fixed $P$, compactly supported away from velocity coincidences in an ordered momentum patch. Integrate the exact odd waves with the factor $e^{-iEt}$. Each term in the ordered position region is a restriction of a free packet with a smooth bounded momentum multiplier. The incoming velocity ordering picks a single permutation far in the past and the opposite ordering picks one far in the future. Their coefficients are nonzero and of equal modulus. One can divide by the incoming coefficient to prescribe the incident envelope and subtract its reflection. This specifies a class of three-free incident waves.

To see why no asymptotic pair remains in this construction, fix a pair width $L$. In the strip $|x_i-x_j|\le L$ differentiate the free phase with respect to the momentum transfer between those slots, holding the third momentum fixed. The derivative is their separation minus $t$ times their velocity difference, bounded away from zero in units of $|t|$ at large time. Repeated integration by parts gives arbitrary inverse powers, also in strip norm by Parseval in the remaining relative coordinate. Restricting to an ordered region only decreases this norm. A finite sum over permutations and strips still tends to zero. The bound orbital outside width $L$ is uniformly exponentially small for fixed nonzero $U$. Send $L$ to infinity last. This proves zero outgoing pair amplitude for the constructed packets, without a completeness assumption about the spectrum. General finite-time launches can already contain a pair. The instantaneous projection can grow and shrink during collision.

There is a broader consequence. At any regular fixed $P,E$, the sum of any factorized waves with coefficients whose sum vanishes has no defect, because each has the same normalized triple amplitude and the same $R$. For packets use weights whose energy-shell integral vanishes, including its integration measure. Thus at most one linear combination of incident amplitudes on each shell feeds this local residual. Reflection supplies an especially simple cancellation. Additional interactions at neighbouring configurations can supply more independent residuals. The [adjacent-site control](nodes.json) keeps the exact odd node and still produces outgoing pairs.

## A second cancellation without odd parity

Multiply the matrix elements of the six hops to and from the triple by the same real $g>0$ and add $W$ to its diagonal. These are local changes of a Hermitian Hamiltonian. The isolated one- and two-particle equations are unchanged. Modify only the value of the trial wave on the triple, dividing it by $g$. Every other equation remains satisfied. The new triple defect multiplied by $g$ is

$$D=g^2 R+(1-g^2)(3U-E)+W.$$

For $U=-2,P=0$ an added $W=2$ at $g=1$ gives $D=2(E+2)/(E-2)$. With no extra energy and $g=\sqrt2$, it becomes $D=(E+2)^2/(E-2)$. Thus the *amplitude residual* has a double zero, even though no hop is forbidden. At a regular scattering energy the relative outgoing flux also depends on the local Green function. [Derivation of the flux ratio](bandwidth.md) · [Finite bandwidth tests](filter.json) · [Longer flights](limit.json)

More generally set $b=2\cos P-E_0$. Simultaneous cancellation of $D$ and its first energy derivative at a chosen point requires

$$g^2=\frac{1}{1-2U^2/b^2},\qquad
 W=(g^2-1)(3U-E_0)+2g^2U^2/b.$$

This needs $b^2>2U^2$ for finite real hopping. It also needs an accessible incident band and an open pair channel to test suppression. No constant nonzero $g$ and $U$ cancel the rational residual for an entire energy interval. There is no adaptive tuning in any run.
