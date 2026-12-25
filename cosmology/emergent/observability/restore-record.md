# Can a finite pilot restore a useful reference?

**Relative Infinity™ · 25 December 2026 UTC · Internal assessment**

**Yes for the specified sign task.** After one real measurement had transferred angular momentum to the simulated apparatus, a finite pilot tied to the next source restored first-use decoding. No simulated site met the stricter requirement of holding the two rotors within $22.5^\circ$ throughout the wait. The original decision rule later fell to chance. A frozen decoder using the current oscillator trace recovered all three signs in each of 32 new histories, without retraining on the moving apparatus.

The pilot supplies a physical relation to the new source. When a fair hidden half-turn removes that relation, no decoder can exceed chance on an individual fresh sign. The result separates the presence of the relation, the mechanical angle, delivery by a deadline and successful use of the record.

[Three-use forecast](restore-forecast.md) · [Inertia forecast](deadline-forecast.md) · [Decoder forecast](transfer-forecast.md) · [Mechanical theorem](hold-record.md) · [Right-angle response](weak-record.md) · [Pinned jobs and public receipts](runs.md)

## 1. What the apparatus was given

Martin Hajduch proposed testing a second physical rotor, controller recoil, a hidden common orientation and the physical cost of recovery. OpenAI Codex contributed to the design, simulations and mathematical review.

* Retain the [measured angular fields](restore_starts.json) after the old known-positive calibration at $p=1/2$, $\lambda=1/3$, $g=1/2$, $b=1$ and peak 3. This uses the actual computed angular momenta, with no reset. The old source is at either $+\pi/2$ or $-\pi/2$ relative to the future material with equal probability. Changing coordinates into that frame leaves the scalar calibration record unchanged.
* Every site receives one pilot at rest and one finite controller. The pilot starts at zero relative to the new source. The controller encounters three pairs of [smooth gates](pilot-forecast.md), spaced 78.25 units between starts. Normalize energy by $\mu=1/2$ with both inertias one. Use the incident speed one only for the first station. The field, pilot and track positions are local arrays. Total controller energy across the line of length 48 starts at $24E$.
* Use the same deadlines with no spring, a timed spring and a controller that drives the spring by moving through the gates. The spring must be off everywhere by 42.375 after each nominal start. Leave it off for 24 units and through the six-unit wave shot. A late trial loses the appointment. No adaptive delay buys an extra reading.
* Supply fresh material, field and oscillators for each wave shot. Signs are independent and fair. Neither rotor nor the controller is replaced. Record the full cost of the new wave state and what leaves with the old one. External timing, the prepared pilot, three track stations and replacement states remain resources. The simulator does not price their manufacture, readout electronics, memory or disposal.

The unknown old offset is a controlled loss of registration to a new source. The experiment establishes recovery under that uncertainty after a real simulated torque. It cannot attribute the original loss solely to torque.

## 2. A limit set by the source relation

Let $U_\pi$ add a common half-turn to both rotors and transform any other phase-bearing apparatus variables with them. Reversing the fresh sign at the same time leaves the oscillator history unchanged. Indeed $B(\phi+\pi)=-B(\phi)$, the sign change conjugates $B$ to $-B$, and the relative spring and its reaction on the controller are unchanged. The symmetry also maps retained states into corresponding retained states. It therefore pairs entire sequences when all fresh signs are inverted. A scalar calibration record in the old frame supplies no orientation tag for this transformation.

Let $P_+,P_-$ be the record laws for the two possible current signs with the pilot anchored, averaging any earlier independent signs. A hidden half-turn with independent probability $r$ changes these to $(1-r)P_++rP_-$ and $rP_++(1-r)P_-$. Their difference is scaled by $1-2r$. With equal priors, optimal success is $(1+\mathrm{TV})/2$, so

$$
P^\star_r=\tfrac12+|1-2r|(P^\star_0-\tfrac12).
$$

This assumes symmetric observation noise, no orientation label and a decision on every trial. A fair flip gives chance even for a perfectly aligned pair. A known opposite relationship permits reversed labels. A 10% hidden flip permits at most 90%, attained by the first-use signals under the stated separation. Conditional statements about delivered signals are separate from the operational score, where missed appointments earn zero. One hidden flip shared across the history can leave relations between signs accessible even when each individual sign is ambiguous.

In the free comparison only the old apparatus changes orientation. The uncoupled pilot cannot affect its oscillator. In the mobile comparison an opposite pilot **and** the opposite old offset constitute the common half-turn. The paired wave records differed by at most $2.84\,10^{-15}$ on all delivered branches. The mobile work discrepancies stayed below $2\,10^{-13}$ and maximum relative excursions agreed within $5.1\,10^{-13}$.

## 3. Recovery with a one-sample decision

Use only oscillator velocity at $x=1$ and time 5.5 within a shot. The original threshold is the midpoint between two older zero-offset traces. Lower indicates positive, except for reversed labels with a known opposite pilot. Enumerate the sign tree for both old offsets. The entries count guaranteed correct decisions over all scheduled cases including misses. These prefixes share calculations and are dependent.

| Intervention | Use 1 | Use 2 | Use 3 | Missing on use 3 |
|---|---:|---:|---:|---:|
| No spring | 2/4 | 4/8 | 8/16 | 0 |
| Timed H | 4/4 | 4/8 | 16/16 | 0 |
| Moving H, $E=4$ | 4/4 | 4/8 | 10/16 | 4 |
| Moving H, known opposite, $E=4$ | 4/4 | 4/8 | 10/16 | 4 |
| Moving H, $E=16$ | 4/4 | 4/8 | 16/16 | 0 |
| Moving H, $E=64$ | 4/4 | 4/8 | 16/16 | 0 |

For $E=4$ the full trace first separated all available opposite signs by 2.375, 2.25 and 2.375 on the respective uses. The smallest second-use pair distance after numerical allowance was 0.01459064 against a required $0.000002$. A poor fixed threshold had discarded an observable difference. This comparison used the simulated set itself and motivated a fresh transfer experiment.

No site in any of these active preparations at the first use stayed within $\pi/8$ of its pilot throughout the wait. The mechanical success fraction of the [uniform rotor experiment](hold-record.md) applies to a different input ensemble. In particular these old offsets lie outside its initial angle range.

### Where the appointment was lost

At $E=4$ both positive-positive prefixes lost the third use, with both possible last signs. Opposite-pilot failures occurred for the matching negative-negative prefixes. The worst site on both old offsets was $x=-1.34375$. For the positive offset, 0.059786 of inherited delay and 0.094690 of new transit delay together exceeded the 0.125 slack by 0.029476. For the other offset the miss was 0.010687. All four grids reproduced both misses. On the first offset 54 fine sites were late. Increasing inertia at the same incident speed raised the minimum third-use slack to 0.08994 at 16 and 0.11640 at 64. This changes the initial resource budget. It leaves the original failure in place and the second-use threshold at chance.

[Original histories and failed appointments](restore_results.json) · [Per-use scores](service_correction.json) · [Timing breakdown and inertia comparison](deadline_results.json)

## 4. A fixed detector rule on new inputs

Before testing the new hardware, freeze templates from the **timed** fine-grid simulation only. Group records by use number and current sign. Each class includes every old offset and earlier binary history. Use the 66 coordinates of the current sampled oscillator trace alone. The decoder sees the use number and no labels, registration error, controller energy, earlier readings or rotor state.

For each sign take the smallest maximum-coordinate distance to its templates. Choose the nearer class. Each distance is 1-Lipschitz in the observed trace. Thus a positive signed margin after subtracting twice the error radius guarantees the decision under that bounded perturbation of a fixed table. The radius is $10^{-6}$ plus four times the largest discrepancy from fine Fourier across the other three calculations and $10^{-10}$. This numerical allowance is empirical.

The unseen moving device used $E=32$. Add $\pm\pi/128$ once to each of the two initial apparatus offsets, keeping the pilot tied to the new source. The four combinations and eight three-sign strings give 32 histories. Training included no moving traces. The peak and observation times stayed fixed.

| Use | Frozen trace table | Original threshold | Smallest margin after error allowance | Status |
|---|---:|---:|---:|---|
| 1 | 8/8 | 8/8 | 0.01350643 | Registered |
| 2 | 16/16 | 8/16 | 0.01430735 | Registered primary comparison |
| 3 | 32/32 | 30/32 | 0.00450741 | Exploratory |

No tested site met the uninterrupted relative hold criterion on any of these uses. There were no missed appointments, failed fine-grid balances or clock flags. The weakest case was the negative old offset with positive perturbation and signs $+,-,+$. Its distances to the two classes were 0.0153011 and 0.0198105. A separately implemented scalar calculation reproduced all 56 signed margins exactly from saved records. These are shared prefixes of 32 histories. No statistical claim about a continuum of offsets follows.

[New observations and per-case decisions](transfer_results.json) · [Decoder and scoring](transfer.py) · [Independent coding check](expense.py) · [Audit](expense_results.json)

## 5. What the apparatus paid

At each site, with $I=I_p=1$, carry the centre angle at rate $(\ell+m)/2$ and evolve $(\phi-\psi,\ell-m)$ under the relative torque. Reconstruct both physical momenta. Between gates advance $y$ with the current controller speed. In the wave interval the pilot and controller coast, while the first rotor receives the wave torque. Use the [old translation and angular generators](rotor-record.md) with the added densities

$$
\delta\mathcal P=-m\psi_x-Py_x,\qquad
\delta\mathcal J=m.
$$

Here $P$ is the physical momentum along the controller track. It contributes to translation along the wave line through $-Py_x$. The controller's kinetic loss during preparation pays for the pair's kinetic gain. For timed preparation the switch work is external. Integrate both signs of $(1-\cos\theta)d\kappa$ separately. The table gives mean work across the full line, in model energy units, over the complete initial ensemble for the original smooth pilot.

| Use | Gross supplied at 4 | Recovered at 4 | Net at 4 | Net with timing supplied externally |
|---|---:|---:|---:|---:|
| 1 | 8.462394 | 8.421486 | +0.040908 | +0.041759 |
| 2 | 39.188815 | 39.221039 | −0.032224 | −0.029563 |
| 3 | 17.395340 | 17.310198 | +0.085142 | +0.031310 |

The [expense audit](expense_results.json) continues the late passages mechanically through the scheduled wave start. It counts their work and withholds the wave. The original use-three averages over delivered shots alone would give a different number. On use two the pilot returned net work while changing the reference substantially.

Each installed wave brings approximately 4.772547 units of energy, including 1.767426 in the actuator. The outgoing system carries its own energy, translation momentum and charges away. The code records both sides and their difference at every swap. The cumulative balance over the transferred histories, including replacements, had worst absolute residuals $1.64\,10^{-10}$ in energy, $1.08\,10^{-10}$ in momentum, $1.96\,10^{-12}$ in material charge and $2.17\,10^{-12}$ in joint angular charge. This is bookkeeping for the specified model. An external system still supplies and removes those fields.

### Corrections and review

The first aggregate stopped scoring when some later rows were absent. All raw records survived. The [first per-use pass](service_results.json) added an erroneous equality test on the free relative angle when only the old rotor shifted. The [corrected pass](service_correction.json) requires that equality only for the common half-turn, preserves the free oscillator symmetry and keeps both families of late branches. Coarse-grid defects remain recorded. In particular some free third shots failed coarse momentum checks. The protocol uses fine balances and the multi-grid spread for signal uncertainty.

[Bartlett, Rudolph, Spekkens and Turner](https://arxiv.org/abs/quant-ph/0602069) define the operational lifetime of a quantum reference by the number of measurements it supports at a specified accuracy. [Ahmadi, Jennings and Rudolph](https://arxiv.org/abs/1005.0798) study a directional quantum reference with retained outcomes and use polarized particles to counter drift. Here the controller and pilot are classical, and the task is a sign in a nonlinear wave interaction. No quantum lifetime scaling, new fundamental interaction or laboratory confirmation follows. The mathematical checks and second implementations were internal. External replication remains open.

**Next physical question.** A prepared pilot still arrives with a known relation to the future material. Can a finite signal from that source establish the relation locally, and with what loss of sign margin after propagation and recoil? This would charge the resource that the present control supplies at the start.
