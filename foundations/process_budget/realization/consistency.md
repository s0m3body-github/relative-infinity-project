# Can a shared scale change an observation?

[Physical resources](README.md) · [Clock control](count-protocol.md) · [Source matching test](matching-protocol.md) · [Numerical record](matching.json)

## Can a common computational limit affect a clock ratio?

Consider regular canonical action and angle variables, twice continuously differentiable $H_0(J)$, and one smooth positive multiplier of **every** frequency. A new Hamiltonian with the same actions fixed would satisfy

$$
dH=s\,dH_0,\qquad 0=d^2H=ds\wedge dH_0 .
$$

Where $dH_0\ne0$, use $H_0$ as a local coordinate. The derivatives of $s$ in the other coordinates vanish. Therefore locally $s=f(H_0)$ and $H=F(H_0)$ with $F'=f$. Conversely this gives the requested evolution. One must check disconnected energy surfaces, critical points and global exactness separately. This argument assumes the original symplectic structure. A constraint, extra reservoir, external clock or change in that structure requires a new analysis.

Even dropping canonicity, multiplying the entire vector field by a positive scalar preserves the oriented trajectories. A reading obtained by comparing two internal processes at the same events is unchanged. For a varying rate, integrating that common factor changes the computational parameter between those events. Any clock that escapes the multiplier is an additional physical assumption.

In [the clock control](measurements.json) set $H_0=J_1+2J_2$ with no translational degrees of freedom. Around the positively oriented square $[1,2]^2$ the circulation of $s\,dH_0$ is zero for $s=1/(1+H_0)$. For $s=1/(1+J_1)$ the horizontal contributions cancel and the vertical ones give $2/3-1=-1/3$. The latter prescription fails the Hamiltonian test even though both preserve the frequency ratio $1/2$.

A different control uses $H=H_0+gJ_1J_2$. The frequencies $(1+gJ_2,2+gJ_1)$ both change. At $g=1/4$ and total energy 5 take $J_1=1$ or $2$ and $J_2=(5-J_1)/(2+gJ_1)$. The ratios are 0.64197531 and 0.52000000. Ordinary reciprocal coupling produces that difference. No microscopic computational demand has been identified. For a distinctive prediction first derive such a demand, specify the energy recipient and conventional couplings, then freeze the sign and size of an additional clock difference on new data. The [existing drive experiments](../../../clocks/process_rates/README.md) keep their original interpretation.

## What must a reduced body retain?

Take the [archived collective scale fields](../../../quantum/electron_current/radiation/moving/transport/stress/clock/collective/scales.md). The material model is one-dimensional and the static exterior is a supplied three-dimensional scalar medium. The source and receiver share reciprocal couplings. Require a positive kinetic norm and no negative poles. For each rest level $i$ let $Q_{ia}=\partial M_i/\partial X_a$ in the material coordinates $X=(\ln m_f,\tfrac12\ln\lambda_j)$. Use the background derivatives. If $M_i$ is a sum of constituent energies and an interaction energy, the reduced derivative includes the derivative of **each** term. Agreement of two descriptions can be achieved by transferring these derivatives as extra data. It does not force the derivatives to be proportional to mass.

A stronger requirement uses only rest mass to predict every leading interaction. Write $d=n+4$ for the number of fields and $g$ for a connected component without a pin to an external scale. A sum of positive squared differences vanishes just on the component constants. Normalizing those constants gives the massless projections and the dimensionless pair residue

$$
z_{i,g}=\sqrt{d/|g|}\,\frac{\sum_{a\in g} Q_{ia}}{M_i},
\qquad \mathcal R_{ij}=z_i\cdot z_j .
$$

The overall attraction strength has been divided out as in the original calculation. Then

$$
\mathcal R_{ii}+\mathcal R_{jj}-2\mathcal R_{ij}=\|z_i-z_j\|^2.
$$

Every entry equals one exactly when all vectors coincide and have unit length. Include the cross pairs. Two orthogonal unit vectors pass both self tests and have zero mutual residue. Without reciprocity or positivity the squared-distance proof fails. The residue alone also leaves a common rotation and overall sign free.

For the connected case constrain the alternative to two coefficients. Let $A_i$ be the sum of normalized mass derivatives, $B_i$ the sum of normalized strength derivatives. With the sign and normalization fixed, the test is $a A_i+b B_i=1$ for every level. The scale law supplies $A_i+B_i=1$. Subtraction for any two distinct $B_i$ forces $a=b$, and hence $a=b=1$. This identifies binding's weight **within this two-parameter model**. It assumes the shared scale law and cannot explain the origin of the massless field.

[Reconstruction](matching.py) uses component sums instead of the archived eigenvectors. Across both interaction kernels, one to three species with two levels each, and five interventions, all 30 matrices agree within $3.22\times10^{-15}$. With the two integration maps the smallest singular value of the two-column design was 0.00182207. The largest fitted coefficient departure from one was below $9.02\times10^{-11}$. With internal transfer and three species the largest entry errors from unity were 0.17693 for frozen strength, 0.16562 for the split network and 1 for the pin. The connected network with unequal positive link weights retained the common response.

Allow independent coefficients on every coordinate in a given catalogue. There are $2n$ constraints on $n+4$ coefficients. At least $4-n$ directions remain undetermined. The [record](matching.json) includes the projection of those directions on the second grid. This dimension argument concerns a single catalogue. New independent materials or constraints on the allowed coefficients can change the rank.

Even an exact common residue admits a static deformation $Q_i(k)=Q_i(0)+k^2 c_i$ at both vertices. With propagator $1/k^2$ the change in exchange is regular at zero. For polynomial vertices this can be a contact term. A smooth finite-range form factor can also change finite-separation forces while preserving the pole. Admissibility of the deformation at high frequencies needs a complete stable action. Compare [the curvature improvement control](../../../quantum/electron_current/radiation/moving/transport/stress/README.md), [Hudson and Schweitzer](https://arxiv.org/abs/1712.05316) on scalar stress and [Hui and Nicolis](https://arxiv.org/abs/1009.2520) on scalar couplings.

A common static response per rest mass leaves the [inertia, moving-field and optical tests](../../../quantum/electron_current/radiation/moving/transport/stress/clock/collective/motion.md) in force. There is no derivation of general relativity or of Newton's constant here.
