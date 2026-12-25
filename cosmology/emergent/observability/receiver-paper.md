# What a physical receiver can learn about a wave clock

**Relative Infinity™ · Mathematical manuscript for review · 25 December 2026**

Martin Hajduch founded Relative Infinity and remains the principal source of its scientific ideas. His question about replacing the ideal two-copy receiver with a dynamical detector motivates the comparison below. OpenAI Codex contributed to the formulations, proofs, code and writing. [Evidence, authorship and open checks](validation.md)

## Result

Two equally bright clocks can yield the same oscillator record on every permitted repetition, while their coherent clock phases separate. **What the instrument couples to determines which information is recoverable.** Additional copies provide no sign information if each intervention respects the component phase symmetry. A coherent change of preparation can convert the sign to a population. We give a separate test that moves the phase reference into the apparatus itself.

The exact claims concern smooth unique solutions and bounded observation errors. The sampled margins concern two numerical implementations of a one-dimensional model. A laboratory proposal tests a related mechanism in ordinary optics.

## 1. Prediction with an intervention

[Hidden Phase](../../../foundations/hidden_phase/README.md) asks what information a brightness measurement leaves out. [Extended Clocks](../extended-clocks/README.md) supplies different prediction targets for one prepared body. [Active Observability](intervention.md) allows the observer to change the dynamics. The three experiments can use the following common definition without assuming their equations are interchangeable.

A possible world $s$ specifies the matter, external fields, apparatus, inputs and any uncertain law. Let a finite policy $\pi$ choose instruments, interventions and stopping time from previously acquired records. A terminal record $r$ includes those choices. Let $S_{\pi,r}$ contain all worlds admitting that record, with correlated calibration errors carried jointly. For each required future scalar reading $F_j(s,\pi,r)$ fix a tolerance $e_j>0$. Specify whether it is the disturbed system or an identically prepared fresh copy that must be predicted.

**Conditional label theorem.** On each $S_{\pi,r}$ join worlds by an edge if any target differs by more than $2e_j$. Assume arbitrary coordinatewise predictions and one fixed-length message from an informed encoder who sees the record. The minimum bits for that policy and for a resource budget $\mathcal B$ are

$$
B(\pi)=\left\lceil\log_2\sup_r\chi(G_{\pi,r})\right\rceil,\qquad
B_*(\mathcal B)=\inf_{\pi\ \text{feasible under }\mathcal B} B(\pi).
$$

An unbounded chromatic number or empty policy set gives infinity. Budgets may bound time, energy, worst trajectory disturbance, copies, phase references and bandwidth. More admissible policies cannot increase this optimum. Adding required future readings cannot decrease it when the policies and earlier tolerances stay fixed.

**Proof.** Each message class must be independent by the triangle inequality. Conversely colour each record graph separately. On each colour class predict the midpoint between infimum and supremum for every required scalar. Each coordinate has diameter at most twice its tolerance. Equality works. Reuse the same colours across terminal records. Policies need no probabilities. An encoder that knows only the record cannot supply the missing information. If forecasts must themselves be realizable trajectories, use a cover by admissible output balls instead. For three possible vectors at the vertices of an equilateral triangle of side two, pairwise Euclidean distances of two do not guarantee one unit ball covering all three. The coordinatewise hypothesis matters.

This is a one-shot version of a familiar [graph approach to coding with side information](https://pmc.ncbi.nlm.nih.gov/articles/PMC11049120/). Here both parties see the full record, the vertices may include competing laws, and prediction has an explicit tolerance. [Original conditional bound](information.md)

**Adaptive consequence.** Suppose a transformation leaves the permitted observation sets identical after every possible common record, including all control transitions. Two worlds in the same orbit admit identical terminal records under every allowed policy. Induct on the successive readings. If their targets conflict, at least one additional bit is necessary whatever the allowed observation time. For a finite catalogue and rectangular raw errors, zero bits require that every conflicting target pair be separated by some observation. With simultaneous independent copies and additive costs, selecting the cheapest sufficient collection is exactly weighted set cover on those pairs. This equivalence fails for shared errors when a collection can exclude a pair only jointly. For example, an unknown common offset can hide either coordinate of $(0,0)$ versus $(1,-1)$ separately, while their difference cancels the offset.

## 2. One reciprocal apparatus

Take the [registered Hamiltonian](local-forecast.md). Write $A=gf^2$, $B=I$, $R_B=-2\operatorname{Im}(u^\dagger Bv)$ and $P$ for projection onto component two. The material pair $u,v$ has two internal components for each propagation direction. A real field propagates at front speed one. Oscillators at all positions obey the same law. Initial displacement selects the actuator. A quiet oscillator at $x=1$ is the detector.

$$
\begin{aligned}
(\partial_t+\partial_x)u &=-iv+i\|v\|^2u+i\lambda J_2Pu+ABv,\\
(\partial_t-\partial_x)v &=-iu+i\|u\|^2v-i\lambda J_2Pv-ABu,\\
f_{tt}-f_{xx}+\Omega^2 f+kq&=-2gfR_B,\qquad q_{tt}+\omega^2q=-kf.
\end{aligned}
$$

The physical record is $(q,q_t)$, which can later oscillate away. Repeated samples presume reproducibility or access to the trace. There is no model for irreversible storage or readout electronics. The material clock is the negative unwrapped phase change in the coherent sum at zero. The mechanical diagnostics are the centroid of total charge and the translation momentum. In the rest frame, time is the evolution coordinate. Oscillator time and the wave phase have separate calibrations. In a quiet resting solution all preparations share the phase rate $\cos(0.85)$.

**Balance laws.** Write $P_m=\operatorname{Im}(u^\dagger u_x+v^\dagger v_x)$, $\pi_f=f_t$ and $s=q_t$. Under periodic or decaying boundaries,

$$
\begin{aligned}
\dot H&=0,\quad \frac{d}{dt}\int(P_m-\pi_f f_x-s q_x)\,dx=0,\\
\frac{d}{dt}\int P_m\,dx&=-\int R_B A_x\,dx,\qquad
\partial_t[(s^2+\omega^2 q^2)/2]=-kfs .
\end{aligned}
$$

The matter energy including the interaction receives $R_B A_t$ locally. The field and oscillator system receives its negative. Differentiating the gradient terms gives the boundary fluxes in the [separate derivation](local-review.md). The cancellation extends to a constant Hermitian $B$ because $AR_B$ is local, quadratic in matter and has no explicit spatial dependence besides $A$. The array carries canonical momentum. Deriving the mechanical recoil of its support would require more physical degrees of freedom. Conservation alone gives no positivity or stability theorem for the matter Hamiltonian.

**Clock–force check.** For a stationary pair of branches sampled at a common fixed position with smooth external histories and $F_i=-\partial_z E_i$, define $\Phi=\int(E_e-E_g)\,dt/\hbar$. Commuting differentiation with this fixed-endpoint integral gives $\hbar\partial_z\Phi=-\int(F_e-F_g)\,dt$. Separate any geometric phases, position-dependent endpoints or moving paths. The implementation uses only the drive eigenvalues $\pm gf^2$, differentiates the accumulated splitting and separately integrates $4gff_x$. The full moving matter impulse above is a distinct check. This identity follows from ordinary conservative accounting.

## 3. What the swap cannot do

Set $c=(1-p-ih,p+ih)$ with $h^2=p(1-p)$. Use initial data $(u,v)=c(W,\bar W)$, with the same wave, field and actuator on both copies. Only one interaction acts during a trial.

**Proposition.** With $B=I$ the entire oscillator record and total-density centroid are invariant under $h\mapsto-h$ at fixed $p,\lambda$. This remains true under arbitrary repetitions, component permutations, constant component phases and component-blind interventions, provided their control laws respect that symmetry.

**Proof.** Apply $D=\operatorname{diag}(\bar c_j/c_j)$ on nonzero entries, with one on zero entries. The initial data become the conjugate branch on the component coefficients. The propagation envelopes themselves are unchanged. Both nonlinear densities, $J_2$ and $R_I$ are invariant. $P$ commutes with $D$. Thus $(Du,Dv,f,q)$ solves the transformed initial-value problem and uniqueness identifies the record. A common permutation maps $D$ to another diagonal matrix. There is no need to assume that the interaction treats the two components identically under exchange. Apply the adaptive consequence above. The endpoints have no distinct conjugate. A coherent sum can change because its relative phase is referenced.

**Breaking the preparation symmetry.** Multiplying only the difference port by $e^{-i\varphi}$ sends $\theta$ to $\theta+\varphi$ with $p=(1-\cos\theta)/2$ and $h=\sin\theta/2$. The new occupation is $(1-\cos\varphi)/2+p\cos\varphi+h\sin\varphi$. Thus a swap sends $p$ to $1-p$, while a quarter turn sends it to $1/2+h$. If the oscillator can resolve occupation, the two latter signs now have distinct records. Occupation sensitivity is itself a dynamical question.

The ideal mixing preserves the initial charge, $J_2=0$, resting energy and summed ports. The relative squared change of the state in the original component basis is $2\sin^2(\varphi/2)$ because the normalized difference port carries half the norm. This is a disturbance relative to the original preparation. The work of an actual mixer remains unknown.

## 4. Numerical decision for the physical oscillator

The [frozen test](bridge-forecast.md) reuses the four known controls. At each angle it compares the full oscillator trace on a Fourier grid of 128 cells per unit length with Fourier and separately implemented sixth-order spatial differences at 64. Both use RK4. Reuse of traces under exact angle shifts assumes perfect copy preparation. The allowance for each observable and state is four times the largest discrepancy plus $10^{-10}$. It is a sensitivity estimate. Require a difference above $2\,10^{-6}$ plus both allowances at some sample. Readings are every $1/8$ through 6. The 96 possible inputs are 32 angles at each of three couplings, 0.18, 1/3 and 0.48.

| Allowed preparations | Pairs admitting a common record | Of those, conflicting clock phases | Of those, conflicting centroids | First sampled complete identification |
|---|---:|---:|---:|---:|
| Original only | 156 | 152 | 84 | None through 6 |
| Original and swap | 45 | 45 | 0 | None through 6 |
| Original and quarter turn | 0 | 0 | 0 | 5.125 |
| Original, swap and quarter turn | 0 | 0 | 0 | 3.25 |

[Full receiver records, pair indices and allowances](bridge_results.json) · [277 job receipts](bridge_jobs.csv)

**One bit for the clock and zero for motion.** The 45 surviving pairs are precisely the 15 conjugate pairs per coupling. They are disjoint pairs, with no numerical boundary unresolved. No compatible set has more than two members. All share centroid histories by symmetry, while each pair has conflicting unmodified clock phases. An informed encoder needs and can use one sign bit for the clock. This reverses the relative difficulty of the earlier [nine-preparation task](README.md), where the available passive data and the target clock were different. It says nothing about hidden information outside these inputs.

The prespecified 16-angle test at known coupling passed for the quarter turn at all three couplings. For 48 possible inputs the prespecified three-copy test first resolved at 3.125. The two-copy joint result is exploratory. For the 96 inputs the quarter turn's weakest measured contrast was $5.88264\,10^{-6}$ with a lower estimate of $5.86417\,10^{-6}$. Searching all second-copy offsets found a stronger pair of equivalent choices, $3\pi/4$ and $5\pi/4$, with lower estimate $1.39019\,10^{-5}$ and first complete identification at 4 for the former. These are selected on the same results. They have no out-of-sample validation. Zero coupling, off-grid states, uncertain swaps, common gain and unequal copies require new decisions.

## 5. Cost of acquiring a record

The original actuator starts with $E_{\rm in}=\omega^2\|q(0)\|_2^2/2$. On a bounded regular branch with fixed couplings and common resting $R_I$, the linear field response to a displacement $\alpha\psi$ is common. Matter first feels $gf^2$ at order $\alpha^2$. The returning contrast requires another factor of $f$. Consequently a detector can have a cubic leading response to the actuator even when mechanical disturbance is quadratic.

For the endpoints and the one-dimensional equations, the [conditional energy estimate](cost-review.md) bounds oscillator separation by $G C_T E_{\rm in}^{3/2}$ uniformly over common displacement shapes. It uses finite charge to bound the matter source in a wave cone, then a local Lipschitz estimate along characteristics. A receiver of gain at most $G$ with bounded coordinate error $\epsilon$ therefore needs

$$
E_{\rm in}>(2\epsilon/(G C_T))^{2/3}
$$

when the constants are positive. This is necessary, can be very loose, and assumes fixed time and common undriven response. It supplies no energy cost per bit for arbitrary instruments. A separate [finite-aperture comparison](closed-record.md) measures the tradeoff on a specified menu. [Preparation design and the ideal receiver](design.md) treat a different resource, namely which inputs can be chosen in the first place.

## Scope of review

The symmetry proof requires uniqueness. The physical implementation needs a phase reference where it is used. Numerical separation is not a continuum certificate, independent human replication, or evidence that these dynamics describe gravity. Review the [original specification](local-forecast.md), [receiver code](bridge.py) and [validation register](validation.md) separately.
