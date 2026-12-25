# What leaves with a reset memory?

**Relative Infinity™ · 25 December 2026 · [Universal simulator](../../../../../simulator/programme.md)**

[The observer](README.md) · [Access and physical equivalence](../../../../../simulator/observation.md) · [Study ledger](phase-runs.md) · [Assumptions](phase-inventory.json)

**A reset can move a record out of the body and leave it readable elsewhere. Interrogating that record can even send it back.** In this classical model, the body after zero and nine nominal writes has identical population and coherence. Reset transfers a relative sign to the outgoing blank. A second encounter with a coherent reference produces two different outcomes. Changing only the reference phase can put the distinction in motion while its internal energy remains the same.

Martin Hajduch proposed the sign comparison, the coherent reference, the 4° and 5° controls, the single-channel test and the equal-action challenge. The subsequent orientation search, mechanical test and return calculation followed those proposals. [Order of decisions and failures](phase-runs.md)

## 1. What the storage body actually records

In the common rotating frame, with real initial pairs, compact contacts, complete unit-speed traversals and a quiet, stationary body, the amplitude after writing is

$$
a=(\cos\theta,\sin\theta),\qquad \theta=\frac{\pi}{9}\sum_i C_i.
$$

Here $C_i$ is the writer's population difference. It can vary at fixed energy. The write Hamiltonian is proportional to this difference times the body's imaginary coherence. The latter remains zero. Hence the force vanishes and the oscillator rotation integrates the contact profile. A count is recoverable only for a calibrated family of inputs. At other constant speeds the contact integral also depends on transit time.

The [equal-action histories](observer-geometry.json) used eight carriers each. Two fully active writers and seven writers at $C_i=2/7$ each supplied the same sum. Every carrier had unit action. An active writer used real amplitudes $\sqrt{(1+C_i)/2}$ and $\sqrt{(1-C_i)/2}$. The change was in polarization.

| Prior preparation | Sum of writer differences | Stored real pair | Later target speed after three more writes |
|---|---:|---|---:|
| Two full | 2 | (0.766044, 0.642788) | 0.00000020 |
| Seven partial | 2 | (0.766044, 0.642788) | 0.00000020 |
| Seven full | 7 | (−0.766044, 0.642788) | 1.33333316 |

The two equal-action bodies agreed to $1.03\times10^{-14}$ in the complete quiet state. With all nine subsequent trains, both readouts and both target speeds agreed within $2.04\times10^{-14}$. Exporting these two states into a separate 4° experiment gave the same energy within $1.89\times10^{-15}$. The old writers still differed and were moving away. The exact conclusion for arbitrary identical future inputs requires that those differences never reach the body again.

## 2. One well-chosen contact can be sufficient

The [earlier inference](prediction-protocol.md) held the first population channel C fixed. We removed that physical contact, kept S, and isolated the unused first target to avoid the balanced barrier threshold. The later apparatus was unchanged. For $n=0,\ldots,8$ the S reading alone is

$$
R_S(n)=\sin[(\pi/3)\sin(2\pi n/9)].
$$

The outer sine is strictly increasing on the relevant interval. Equal inner sines at distinct labels would require their angles to sum to $\pi$ modulo $2\pi$, impossible on this odd grid. The [81 comparisons](observer-geometry.json) reproduced the previous later speeds at both resolutions.

| First instrument | Pairs ambiguous at ±0.01 | Extra information for predicting the later target, given its future inputs |
|---|---:|---|
| C only | 4 | Zero or one bit depending on the future train |
| S only | 0 | Zero bits |
| C and S | 0 | Zero bits |

The nominal S gap is 0.07036436044, including the pairs 2,3 and 6,7. Error must be strictly below half that gap, 0.03518218022. With ±1% writing-action uncertainty the [continuous S intervals](observer-alignment.json) retain a gap of 0.05228109. The latter guarantee uses an interval-aware decoder.

A disconnected S channel on a balanced reader produces the legitimate zero reading. With C present the two-channel calibration rejected the failed S reading for every nonzero nominal count. Zero remained indistinguishable from healthy operation. Redundancy buys a particular fault check.

## 3. The sign that leaves with the blank

For full writes $a_{n+9}=-a_n$ and $a_{n+18}=a_n$. The isolated quadratic coordinates $C,S,J$ repeat after nine. The vector repeats after eighteen. A common rotation of **all** the complex amplitudes cancels in every interaction used here. Negating the stored pair alone changes its phase relative to the reference.

The [registered experiment](phase-protocol.md) starts all bodies together with eighteen writer slots, a blank and a coherent reference. No outcome is supplied to the dynamics. At unit relative speed the existing exchange rotates the body and blank by $\pi/2$. It leaves the body in its original state and exports $a_n$ into the blank. The same interaction at relative speed two mixes that blank with $b=-u_\alpha$, where $u_\alpha=(\cos\alpha,\sin\alpha)$. For these real preparations the exchange generator produces no force. The outgoing reference has vector $(a_n+b)/\sqrt2$ and mode energy

$$
N_r=1-\cos(n\pi/9-\alpha).
$$

The direction $\alpha$ sets relative populations of the two real components. The **complex phase** between carriers is a separate setting.

| Writes | Quadratic record | Reference energy at 0° | Reference energy at 4° |
|---:|---|---:|---:|
| 0 | (1,0,0) | 0 | 0.002436 |
| 9 | (1,0,0) | 2 | 1.997564 |
| 18 | (1,0,0) | 0 | 0.002436 |

The [trajectories](observer-phase.json) agreed with the exchange predictions within $6.49\times10^{-14}$. Without the exchange the reference stayed at unit action. A further wait of 1024 units left the aligned reading unchanged. The added reference starts with unit action and 0.5 kinetic energy. The same costs apply to the blank. Including the blank body and all writers the nominal single-use assembly starts with energy 31 and momentum 18. Opposite energy changes in the two recipients account for the signal.

A fair hidden sign reversal of the reference interchanges the two nominal energies for $n$ and $n+9$. Their conditional energy distributions coincide exactly under this idealization. A decoder of that energy alone facing fair alternatives has success probability 1/2. Matched outputs agreed within $2.23\times10^{-14}$ and the seeded trial scores ranged from 49.39% to 51.86%. The exact statement concerns the symmetry of the distributions. Count-dependent errors, leaked orientation tags or additional phase-bearing instruments require a fresh comparison.

## 4. How accurate must the reference be?

The eighteen labels are 0 through 17. Eighteen is the recurrence control. For independent errors up to 1% in each active writer's action, the amplitude angle in degrees is in $[19.8n,20.2n]$. Test the full image under the cosine before adding the independent ±0.01 read error. The gain controls change the incident mode energy. Equal-energy slots apply to the nominal histories.

| Reference direction | Smallest nominal gap | Smallest gap with gain errors | Guaranteed decoding |
|---:|---:|---:|---|
| 0° | 0 | 0 | No |
| 4° | 0.03630235 | 0.02423415 | Yes |
| 5° | 0.03026887 | 0.01859544 | No |

At 5° with a common −1% error the readings after 9 and 10 writes are 1.99296551 and 1.97437006. Either can yield **1.98366779** within the allowed read error. At 4° the limiting pair changes to 1 and 17. The positive margin after both read errors is 0.00423415.

### An improved setting

The [interval search](alignment.py) covered a half-turn. The second half complements the energy around one. For each label fold its nominal angle relative to the reference to distance $d_n\in[0°,180°]$. With unknown reference-direction error ±u the folded interval is

$$
[\max(0,d_n-0.2°n-u),\ \min(180°,d_n+0.2°n+u)].
$$

In each open 10° sector the order is fixed. Adjacent folded angles have opposite slopes. For the upper endpoint of the lower label and lower endpoint of the next, let their mean be $m$ and their signed half-distance be $s$. Around the separation threshold the energy gap is $2\sin m\sin s$. The mean is constant and $s$ changes by one degree per degree of reference angle, falling by u on both types of constraint. Only adjacent gaps need checking. At the sector boundaries at least one nominal pair coincides.

The [certificate](observer-alignment.json) solves these inequalities and checks the boundary brackets using rational bounds on π and cosine. It also bounds the best possible minimum gap in each sector. At each trial direction the smallest increasing gap bounds all directions to its left and the smallest decreasing gap bounds those to its right. Taking the larger gives an upper bound. The minimum at that direction is a lower bound.

* Around 4°, the acceptable actual angle lies strictly between approximately 3.6154774° and 4.7655945°. A symmetric unknown orientation error at 4° must stay below about 0.38452°.
* For **maximum worst-case energy separation**, the search found 163.9615157°. The optimum gap lies between 0.0260123560 and 0.0260123567. The [new trajectories](observer-motion.json) reached 0.0260123560 at the limiting endpoints for 8 and 9.
* For **maximum angular tolerance** at the fixed read error, centre the widest window at about 164.1905359°. Its half-width is about 0.7750586°. At ±0.77° the measured limiting gap was 0.02003031. At ±0.78° it fell to 0.01994558. These directions were chosen after the interval search and [registered before the trajectory checks](motion-protocol.md).

The asymmetry comes from increasing angle uncertainty with accumulated action. These choices optimize this particular label set and error model.

## 5. A reference is a changing physical resource

In three successive encounters the same incoming reference meets three departing blanks in order. All three trains and all three blanks are paid for at initialization. The vector obeys $b_{j+1}=(b_j+a_{n_j})/\sqrt2$. At 0°, a first zero-write history sends its action entirely into the outgoing blank. The next reference energy is then 1/2 for **every** second count. No phase tag is left in the empty reference.

| Direction | Known first count | Ambiguous second-count pairs at ±0.01, nominal writes |
|---:|---:|---:|
| 0° | 0 | 153 of 153 |
| 0° | 9 | 8 |
| 4° | 0 | 47 |
| 4° | 9 | 0 |

Reuse depends on what was read. Preparing blanks, supplying coherence and restoring the reference remain separate costs. The [detuning study](observer-drift.json) also charged a constant extra $\delta N_r$ in the Hamiltonian. All 45 detuned trials missed the original angle-only calibration by more than 0.01 in mode action. Thirteen encounters reflected. Describing detuning only by a phase correction misses the change of motion. [Diagnostic correction](phase-runs.md)

## 6. An energy-blind measurement and a returning record

Set the incoming reference to $i u_\alpha$ at 4°, keeping frequencies equal. This changes a phase by a quarter cycle. The two unit-action vectors now have purely imaginary inner product. Their real orthogonal mixing keeps their individual actions fixed during the isolated encounter. Yet their conserved generator produces a potential $G w(r)$, with $G=\pi\cos(\theta-\alpha)$, $r$ the blank position minus the reference position, and $w$ the original compact profile. Since $p^2+G w(r)=1$, the bodies reflect for $G>1$ and cross for $G<1$.

| Nominal writes | Reference energy | Reference position relative to initial centre at elapsed time 8 | Reference momentum |
|---:|---:|---:|---:|
| 0 | 1 | +7.87959 | +1 |
| 9 | 1 | −7.82015 | −1 |
| 18 | 1 | +7.87959 | +1 |

The [flight-time integral](motion-protocol.md) gives a minimum position gap of 0.00377607, including the ±1% gain intervals. Even the conservative lower bound 0.002258 exceeds twice the position error of 0.0005. The reference mode action changed by less than $10^{-13}$. The position read uses an external time gate and spatial origin. This comparison spends different measurement resources from the energy protocol.

**The original blank check failed.** In eight launch settings, including the 18-write control, the reflected blank travelled back into range of the reset body. The interaction stayed active. We had incorrectly extended the isolated pair's conservation statement through that additional encounter. The failed histories remain in [the first report](observer-motion.json).

We then [predicted the return](return-protocol.md) and [followed all links](observer-revisit.json). For zero writes the blank reached the body about 7.12 time units after initial reference contact. The body's action was 1 at time 4, about 0.03691 at time 8 during the return, and 0.29162 at time 16 after separation. The blank carried the balance. For nine writes the blank departed and the body retained action 1. Moving the first encounter sixteen units farther away delayed the return and reproduced the final transfer. An independently coded three-body integration agreed within the specified tolerances.

Resetting a subsystem therefore need not isolate it from its old record. The earlier theorem about matched observers assumes identical future inputs. A returning carrier changes those inputs.

The [stationary reference experiment](isolation.md) keeps the blank–body contact live. A different preparation guarantees that the blank crosses the reference and escapes. The original body completes a fresh assignment while the exported distinction determines a later target's motion. [Evidence, budgets and adverse controls](isolation-runs.md)

## What this permits us to simplify

The operation that distinguishes a local sign was already present in the reset Hamiltonian. We supplied a new reference, trajectory, connection and verification instrument. The [simulator rule](../../../../../simulator/observation.md#which-physical-distinctions-can-we-remove) now asks which distinctions survive **all admissible interventions**. The common phase of this closed assembly factors out of its invariant records. A sign relative to another prepared body cannot be discarded.

The eighteen distinguishable labels apply to calibrated accumulated action in this classical model. No strength-independent counter, permanently reusable reference, physical implementation of the external decoder, relativistic merger, new measurement of nature or Level 5 simplification has been established.
