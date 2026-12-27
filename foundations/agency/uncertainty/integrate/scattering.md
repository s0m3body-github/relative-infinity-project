# Can we detect the outgoing entanglement once the carriers can recoil?

[Overview](README.md) · [Earlier return theorem](../../../../quantum/energy_exchange/assembly/memory/transfer/repair/bath/return.md) · [Original two carriers](../../../../quantum/energy_exchange/assembly/memory/transfer/repair/bath/pair.md) · [Recoil forecast](motion-plan.md) · [Reproduction](runs.md)

## Two local pointer settings

For an ordered pair define $u=\langle ZX\rangle$, $v=\langle XZ\rangle$ and $m=\langle IX\rangle-\langle ZI\rangle$. Both marginals in $m$ come from the same ZX samples. For a product of spins let $z$ and $x$ be the first Z and second X means. The Bloch bounds give
$$
v^2+m^2\le(1-z^2)(1-x^2)+(x-z)^2=(1-zx)^2 .
$$
By convexity every separable mixture obeys $W=u+\sqrt{v^2+m^2}\le1$. Any fixed unit projection in the square root gives a linear test. Use $F=u+0.6\,s v+0.8m$ with sign $s$ fixed before looking at a sample. The old three-setting $S$ always uses the original axes. Keep the two prescribed speed pairs and the separable control, with independent uniform launch positions. Take the average density operator **before** the nonlinear score.

| Speeds | First in ZX | First coherence $\eta$ | $s$ | $S$ | $F$ | $W$ |
|---|---|---:|---:|---:|---:|---:|
| 3/4, 1 | A | 1 | + | 1.374823 | 1.150709 | 1.155737 |
| 3/4, 1 | A | 1/2 | + | 0.996103 | 1.037093 | 1.044294 |
| −1/2, −1/4 | B | 1 | − | 0.196561 | 1.063058 | 1.064482 |
| 0, 1 | A | 1 | + | 0 | 0.8 | 1 |

The [pointer sweep](carrier-first.json) includes the old 63 phase and axis perturbations with both raw and calibrated readout. [Separate rational checks](exact.py) rebuild the states from the original orbit volumes, test all 15 principal minors of the partial transpose and compare both orderings by the sign of $v^2+m^2-(1-u)^2$. Across 45 pairs the old detector catches 3. Either ordering of the new detector may be used for this exploratory expectation comparison. Their union catches exactly the 20 entangled mixtures. Local Z quarter turns preserve entanglement while making both fixed-axis scores zero on every mixture. This prevents a general completeness claim. A finite experiment choosing order from its own samples needs a separate error allowance.

We use the [two-qubit separability criterion of the Horodeckis](https://arxiv.org/abs/quant-ph/9605038). For precedents see [Yu, Pan, Chen and Zhang](https://arxiv.org/abs/quant-ph/0301030) and [Gühne and Lütkenhaus](https://arxiv.org/abs/quant-ph/0512164). The detector was supplied for this comparison. Mathematical priority has not been investigated.

## The cost of a missing click

For the first orbit the exact $(u,v,m)$ are $(17425/28224,509\eta/1344,10799/28224)$. For the reversed second they are $(8079/12544,-2105\eta/9408,4465/12544)$. Attenuate only the first transverse preparation in that order. Both have $m=1-u$, including at zero coherence. Thus $W>1$ for every $\eta>0$. At zero the dephased first spin makes the state separable.

In ZX let $b$ and $d$ be the probabilities of $+-$ and $-+$. The separability constraint gives $v^2\le16bd$, hence $b\ge v^2/16$. In both target families $b=0$. Fix the sign and $h=|v|>0$ from the target law in advance. For fixed independent copies and perfect pointers require both

* zero $+-$ outcomes on $\lceil64\ln(100)/h^2\rceil$ ZX trials,
* signed sample mean at least $3h/4$ on $\lceil32\ln(100)/h^2\rceil$ XZ trials.

For any fixed separable null with $|v|\ge h/2$ the first event has probability at most 1%. Otherwise the second has probability at most 1% by the bounded-mean tail inequality for signs. Under the target only the second can fail, with probability at most 1%. There is no assumption of independence between tests needed for the null bound. Drift, selection and accidental clicks change this design.

Even a collective test on $N$ output pairs must distinguish the target from its zero-coherence control. The original first inputs have X probabilities $(1\pm\eta)/2$ versus $1/2,1/2$. Their squared purification overlap can be $(1+\sqrt{1-\eta^2})/2=f$. The remaining inputs and channel agree. Trace distance is at most $\sqrt{1-f^N}$ by taking the norm on the purified pair and discarding the environment. Two errors each at most 1% require distance at least 0.98. Thus $f^N\le0.0396$. The order **$\Theta(\eta^{-2})$** is sharp under this contract. The constants for the explicit test need not be optimal.

At half coherence on the first orbit, 12,330 copies suffice by the missing-click rule, against 154,236 by a midpoint bound for the fixed $F$. A false click rate of $10^{-6}$ over the 8,220 ZX shots already loses about 0.82% of ideal attempts. At one tenth coherence it loses about 18.6%. At full coherence the old $S$ is competitive. [Corrected sample accounting](risk.json) gives 2,361 old versus 3,083 missing-click copies. The initial `trial.old` value 591 is withdrawn. For the linear scores allocate shots in proportion to the per-setting ranges, $18/5,6/5$ for $F$ and $2,2,2$ for $S$. With sum of ranges $R$ and excess $g$ the two midpoint tails are each bounded by $\exp[-Ng^2/(2R^2)]$. Round up to a whole allocation. The initial old comparison used the whole excess in the tail bound. These are sufficient sample budgets, independent of any claim of measured counts.

## Allowing momentum exchange

[Scattering code](motion.py) · [64 endpoint trials, 32 coherent trials and four spin-blind controls](motion.json)

Use the unit ring for 12 periods, four register masses at $(0,5,22,25)/28$ with velocities $(1,2,3,5)$ and two carriers at the specified velocities. Six distinguishable unit masses have degenerate spins. Keep the register gate and mixed CZ. At each mixed contact, for occupied carrier spin apply the additional scattering matrix
$$
U(t)=\cos t\,I+i\sin t\,\mathrm{SWAP}
$$
on the two assignments of the incident velocities. Spin stays with its label. Other spins transmit. The control applies the same scattering to both carrier occupations. Two carriers pass freely. This is a new postulate for point collisions. It conserves momentum and kinetic energy branch by branch. It supplies neither smooth interaction forces nor a relativistic field model.

At equal masses the six straight ray slots persist, while the labels on them can change and entangle with the spins. At each crossing look up the occupants on each branch. Apply the corresponding internal gate and coherently combine all paths with the same assignment. The common free phase drops out. At deterministic endpoints an independent event search follows named masses by their current velocities. The event lists agree. Simultaneous disjoint collisions commute. Exclude triple contacts. At time 12 each ray has returned to its site. Treat distinct assignments as orthogonal records.

Let $U_{bs}$ be the 16-dimensional register operator for carrier occupation $b$ and assignment $s$, starting in the original assignment. Start the carriers in $|++\rangle_X$ and the register maximally mixed. Compute
$$
\rho_{bb'}=\frac1{64}\sum_s\operatorname{tr}(U_{b's}^\dagger U_{bs}),\qquad
F_e=\frac1{1024}\sum_{bs}|\operatorname{tr} U_{bs}|^2 .
$$
Here $F_e$ is register entanglement fidelity to the identity, using a maximally entangled reference for that diagnostic. The same final path is required in both amplitudes of $\rho$. There is no conditioning on successful return. Norm and endpoint discrepancies were below $2.4\times10^{-13}$.

**Complete conditional reflection.** The vacant branch returns to the original assignment. With just one occupied carrier, the other stays on its own ray. No register crosses the active carrier. If that carrier returned to its own site, the sum of the four positive oriented gaps measured from it would be unchanged, even after a permutation of registers. Each gap stays continuous without a winding jump at reflection. The total winding of the five masses would therefore equal five times the active carrier's integer winding. The possible totals 141, 144, 126 and 129 all fail divisibility. Thus the two single-occupation branches differ from each other as well as from the empty one. With two active carriers a complete return would force equal integer windings along every register-carrier edge. This connected graph would require divisibility of 153 or 123 by six, also impossible.

Only the double branch and at most one single branch could still coincide. Such a single off-diagonal block shares one fixed spin and is separable. Mixtures over regular launches stay separable. In the 64 tested launches all four assignments differed. No perfect register return survived. $F_e$ ranged from 0.25 to 0.270508 on the first pair and 0.25 to 0.257813 on the second. The spin-blind complete-reflection control also lost carrier entanglement on the sampled launches, so changed contacts alone are a competing cause. No all-launch proof is claimed for that control.

**Weak conditional recoil.** For the two original entangled example launches, at $t=0.02$ the negativities remain 0.470652 and 0.450569 while $F_e$ falls to 0.961704 and 0.935596. This is a finite example. A uniform check is also possible. There are 339 or 459 ray contacts, independent of the regular launch. At each, the operator change is bounded by $2|\sin(t/2)|$. Telescoping the product and bounding the change of an expectation gives at most $4n\|O\||\sin(t/2)|$ for $n$ contacts, also after averaging. Use $\|S\|\le3$ on the first pair, $\|F\|\le3.2$ on the second. At $t=10^{-5}$ both bounds are smaller than the respective excesses 0.374822 and 0.063058. Hence sufficiently weak recoil permits outgoing entanglement even when perfect return has been lost on individual launches. Intermediate angles across the whole continuous launch distribution remain open.
