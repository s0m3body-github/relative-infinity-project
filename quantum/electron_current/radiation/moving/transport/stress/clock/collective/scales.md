# Two ways to change binding, and why only one has a common response

[Summary](README.md) · [Test plan](protocol.md) · [Internal transfer](internal.py) · [Field calculation](medium.py) · [Doublet calculation](doublet.py) · [Motion and light](motion.md)

A region in this example carries several positive energy scales. Neighboring regions exchange changes in each scale at unit speed. Local interactions resist changes in their *ratios*. A body changes the surrounding scales through its own binding energy. Can another body experience a force and change its clock rate in the same proportion?

The idea of a scalar associated with a common scale has precedents. [Sundrum](https://arxiv.org/abs/hep-th/0312212) studies a dilaton in a broken conformal theory. [Hui and Nicolis](https://arxiv.org/abs/1009.2520) distinguish universality of scalar coupling from its possible violations. [Belenchia, Liberati and Mohd](https://arxiv.org/abs/1407.7896) obtain a scalar gravity analogue in a condensate. Coupled fields with a surviving common mode also occur in [Giudice and McCullough](https://arxiv.org/abs/1610.07962). Here we can put the hypothesis directly into the earlier two-body equations and test which changes are visible to the internal levels. There is no derivation of spontaneous symmetry breaking in this model.

## 1. Let the original interaction carry momentum

First change only the [local approximation](../dressing/binding.md). Keep continuous laboratory time, one material dimension and $c=\hbar=1$. Let the mixed rung carry momentum $k-k'$ but zero energy. With the earlier free loops $B_f$, put

$$
 A(q)=\sum_i B_{\phi_i}(q),\quad L(q)=\sum_j\lambda_j^2 B_{\chi_j}(q),\quad
 W_j(q)=\frac{g\lambda_j}{1-g^2 A(q)L(q)} .
$$

Here $\lambda_j=\lambda_0(1\pm\eta)$, $\eta=0.01$ initially. For charged mass $a$ and neutral mass $b$, use $u=\sqrt{a^2+(P-k)^2}$ and $v=\sqrt{b^2+k^2}$. The free squared energy is $D=(u+v)^2$. In the continuum take $w^2=(1/u+1/v)/(4\pi)$ and integrate over $dk$. In the finite matrix include the quadrature weight in $w^2$. The new squared generator is

$$
 H^2_{kk'}=D_k\delta_{kk'}-w_k W_j(k-k')w_{k'}.
$$

For a constant rung this gives the original [pole integral](../poles.py). For a trial squared energy $S$ below threshold, find the largest eigenvalue of $wWw$ divided on the two sides by $\sqrt{D-S}$. Set it equal to one. Positivity of every matrix entry gives a simple largest eigenvalue that increases with $S$ and with the multiplier $g$ on the subcritical branch. For the unsplit external rung use $\lambda_0$ in the numerator while keeping both split vacuum loops. In each catalogue fix $g$ once by $a=0.20$, $b=0.80$, $P=0$, $S=0.98^2$.

For a normalized bound vector the derivative of $S$ is the expectation of $\delta H^2$. In the two variations of $w$ use the pole equation to replace the interaction acting on that vector by $D-S$. The remaining term differentiates $W$. At $x=q/(2m)$,

$$
 \partial_{\ln m} B_m(q)=-\frac{B_m(q)+1/(4\pi m^2)}{1+x^2}.
$$

Every derivative of $W_j$ with respect to a constituent mass is negative at all real transfers. Since the ground vector is positive, lowering constituent masses again strengthens binding. This is a sign statement about the internal interaction. The clock ratios themselves require differences of two energies. They were calculated separately.

For the old external neutral force use $J_{if}=\partial M_i/\partial m_f^2$ with both internal and external terms. The forward potential is $-J W_{\rm full}(0)J^t$ with the full [density matrix](../source.md). The held source for the table is the lower lightest level. $D_{\rm clock}$ divides the fractional shift of $M_2-M_1$ by that of $M_1+M_2$. The target is one.

| Charged catalogue | $g$ | Minimum static margin | Local $D_{\rm clock}$ | With internal transfer |
|---|---:|---:|---|---|
| 0.20 | 0.948965 | 0.754927 | −16.0792 | −16.0038 |
| 0.20, 0.35 | 0.933245 | 0.722413 | −16.4105, −37.9790 | −16.3490, −37.9946 |
| 0.20, 0.35, 0.80 | 0.930213 | 0.716872 | −16.4651, −38.0885, −177.8498 | −16.4064, −38.1110, −178.3543 |

The [raw results](internal.json) retain a cost of the new approximation. In the largest catalogue the last level moves by $-9.28\times10^{-6}$ from the original split calibration. The lowest moving energy at $P=0.4$ exceeds $\sqrt{M^2+P^2}$ by $2.10\times10^{-5}$. This spoils the relativistic dispersion check even when the new rest energy is used. Retardation and the rest of the interaction graphs remain absent. Keep the local material as the primary control for inertia.

## 2. A new common mode without a critical density pole

Add one coordinate $x_f=\delta\ln m_f$ for each of the $n+2$ masses and one $y_j=\tfrac12\delta\ln\lambda_j$ for each of the two bare strengths. Write $X=(x,y)$ with $N=n+4$ entries. Each interaction contributes two terms to a quadratic form

$$
 X^t H X=\sum_{i,j}g\lambda_j[(x_{\phi_i}-y_j)^2+(x_{\chi_j}-y_j)^2].
$$

There is one term for each charged species and neutral channel, including repeated neutral edges. These weights are evaluated at the background. The postulated exterior has **three spatial dimensions**, unlike the material integral. For an isolated weak static source use vanishing fields at infinity. In model units the action density is

$$
 \mathcal L_X=\frac{F^2}{2N}\big(\dot X^t\dot X-|\nabla X|^2-X^t H X\big)
              -\sum_i \rho_i(\mathbf r)\,[M_i+Q_i^t X],
 \qquad Q_i=\nabla_X M_i .
$$

Here $\rho_i$ is a prescribed number density of bodies in level $i$. The overall stiffness $F^2$ sets the force strength. It cancels from the normalized tests. We do not predict Newton's constant. The gradient and kinetic costs, the dimension of the exterior and the absence of an absolute restoring term are new inputs. The exterior force below is the contribution of this medium alone. The regular one-dimensional neutral exchange has no such massless residue. Combining both at finite distance would require a common spatial model.

**Why there is a pole.** Each term is nonnegative. It vanishes when the two incident coordinates agree. A connected graph has precisely one zero vector direction $e=\mathbf1/\sqrt N$, independent of the positive edge weights. Every orthogonal mode has positive squared mass. A pin on one coordinate removes the free motion. Cutting the first charged site leaves two connected components when $n>1$ and three when $n=1$. This last case defeated our [first check](first.json). The [repeat](medium.json) compares connectivity with the eigenvalues explicitly.

**Why the residue counts binding.** Under $X=t\mathbf1$, all masses scale by $c=e^t$, the strengths by $c^2$ and $B_{cm}(cq)=c^{-2}B_m(q)$. Hence $W'_j(cq)=c^2 W_j(q)$, with the same $g$. On the rescaled integration grid $w(ck)=c^{-1/2}w(k)$ with scaled masses, so $dk'\,w(ck)w(ck')$ is invariant after including the Jacobian. At rest the whole generator scales by $c^2$ up to the norm-preserving dilation. Consequently

$$
 M_i(t\mathbf1)=e^t M_i(0),\qquad \mathbf1^tQ_i=M_i .
$$

This holds for both binding kernels in the continuum. It is not a consequence of the old neutral force. Giving the local parameters their engineering dimensions and allowing their common displacement are decisive assumptions. The field value is now sourced by a body. There is no adjustment to any clock reading. The common direction is flat in the chosen vacuum action. A material vacuum energy, loop corrections or an absolute scale could lift it.

## 3. Force and clock from the same material charges

Diagonalize $H$ with unit vectors $e_k$ and eigenvalues $\mu_k^2$. Write $c_{ik}=Q_i^te_k$. For point bodies of levels $s,i$, the positive normalized shift $P_{si}=-4\pi F^2 r V_{si}$ is

$$
 P_{si}=N\sum_k c_{sk}c_{ik}e^{-\mu_k r}.
$$

Multiply each term by $1+\mu_k r$ to obtain $4\pi F^2 r^2$ times the inward force. The massless term is exactly $M_s M_i$. Thus both source and receiving level count binding, and the long-distance clock ratio is one for every nonzero gap. The inverse square and the unit ratio here require the three-dimensional static Green function and the shared mode, respectively. Finite-distance contributions need not scale that way. Acceleration also requires the kinetic mass to equal the rest mass. We report force per **rest** mass and keep the dispersion discrepancy.

For two externally supported spherical shells of radius $a$ with $r>2a$, averaging the Yukawa kernel on one sphere gives the point kernel times $\sinh(\mu a)/(\mu a)$. To see this, integrate over the cosine of the polar angle and change variables to the point separation $d$ with $d\,dd=ra\,d(\cos\theta)$. The second angular average gives the same factor. Each mode in both energy and force gains its square. An independent double angular integral checks the result. Shells test the sensitivity to support and do not supply a three-dimensional microscopic wavefunction.

The normalized mean and beat for levels 1 and 2 of a receiving pair are $(P_{s1}+P_{s2})/[M_s(M_1+M_2)]$ and $(P_{s2}-P_{s1})/[M_s(M_2-M_1)]$. Their quotient in beat-over-mean order is $D_{\rm clock}$. At $r=30$, $a=8$ with all three charged species and internal momentum, the unconstrained field gives a worst normalized force error $5.22\times10^{-5}$ and a worst $|D_{\rm clock}-1|$ of 0.03547. The two maxima may refer to different bodies. A nearly universal force can coexist with a large spectroscopic error.

## 4. Which variables really belong to the doublet?

The [follow-up](doublet.md) changes the permitted physical variations. For example, taking the neutral mass to be a single property of the doublet means $x_{\chi_+}=x_{\chi_-}$. Taking the binding strength to be common means $y_+=y_-$ and fixes the relative conversion. Use an orthonormal basis $U$ of the allowed directions. Replace $H$ by $U^t H U$ and $Q_i$ by $U^t Q_i$. A paired coordinate has components $1/\sqrt2$ on the two equal entries. Its original kinetic cost is retained. The common direction survives unchanged. No coupling is fitted.

The table reports worst absolute clock-ratio error across all individual source levels and receivers for three charged species, internal momentum, $r=30$ and $a=8$. We keep $g$ and $\lambda_0$ fixed as the splitting changes.

| Shared changes | $\eta=0.01$ | 0.005 | 0.001 | 0.0001 |
|---|---:|---:|---:|---:|
| Neither | 0.03547 | 0.07061 | 0.35186 | 3.51599 |
| Strength alone | 0.0000948 | 0.000183 | 0.000890 | 0.00884 |
| Neutral mass alone | $2.263\times10^{-7}$ | $2.263\times10^{-7}$ | $2.264\times10^{-7}$ | $2.287\times10^{-7}$ |
| Both | $2.257\times10^{-7}$ | $2.257\times10^{-7}$ | $2.257\times10^{-7}$ | $2.258\times10^{-7}$ |

**Why the small gap matters.** At zero mixing, interchanging the two neutral channels exchanges the two levels. If both changes are shared the allowed material coordinates are invariant under this interchange. In those coordinates $M_2(\eta,X)=M_1(-\eta,X)$. On a smooth isolated branch both the mass difference and the difference of the projected charges are odd in $\eta$. For a nonzero first derivative of the splitting their quotient has a finite limit. If changes can distinguish the channels, the charge difference can have an order-one antisymmetric component even at degeneracy. A source occupying a specific level can excite it. Dividing by the shrinking gap then amplifies the response as $1/\eta$. Equal source populations can obscure that dependence. With neither change shared the mean of the two source populations gives a worst error of 0.000297 at the first splitting, compared with 0.03547 for individual sources.

The neutral mass alone carries most of the numerical improvement on this grid. Only sharing both removes both independent antisymmetric variables by construction. The result does not justify deleting either variable under arbitrary interventions. A channel-selective external perturbation would distinguish them. At $r=10$, $a=2$ and $\eta=0.01$, sharing both leaves a worst error of 0.00249. For point bodies at $r=3$ it is 0.351. The [full record](doublets.json) retains every variant and support.

The fragile assumption is the restriction on the local environment. A next microscopic test should start from a symmetry of the material fields and derive which interactions can distinguish the two levels. A small independent differential response is particularly important for narrow clocks. A second test must put the field through the [physical receiver](../dressing/receiver.md) including the source turn-on. A stationary splitting alone cannot determine the observed transient.
