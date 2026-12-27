# Can a controller choose when to be predictable?

[Study](README.md) · [Protocol](control.md) · [Controller](choice.py) · [All action tests](choices.json) · [Release experiment](handoff.md)

The target is a bit. For a while it repeats. For a while it changes every time. The observer never sees the schedule. It learns whether it was wrong only after acting. If the last prediction failed, it opens a gate that can let a physical alternative reverse the next prediction. The question is whether the observer's own history matters once the average number of correct predictions has been held fixed.

## The local interaction

Train on quiet zero. Store three bits $M,D,E$ holding the last target, its last change and the last comparison error. Each starts at zero. Commit

$$
A_t=M_t\oplus D_t\oplus(E_t Z_t).
$$

The comparator has the target $X_t$ and returns only $E_{t+1}=A_t\oplus X_t$. The observer sets $M_{t+1}=A_t\oplus E_{t+1}$ and $D_{t+1}=M_t\oplus M_{t+1}$. These two bits recover the target and change even after a wrong prediction. No information about the next regime is supplied. Twelve stages use constant regimes or alternate between them every 1, 2, 3, 4 or 6 stages, with both starts. Each trial has a prescribed schedule independent of the choices.

| Device | How an alternative enters the action | Extra preparation or traffic |
|---|---|---|
| A | Predict with the gate shut | None required |
| B | Use the high bit of $x$, then set $x\gets(5x+1)\bmod16$ | All 16 private starts tested, no further draws |
| C | Read a balanced qubit in the computational basis | A new preparation and measurement per stage |
| D | Two modules each use an independent fair local bit when enabled | The left sends the error gate, the right returns its perturbed $D$, the left combines it with perturbed $M$ and later sends the learned change |
| E | Use the same two modules with local X measurements on a phase-controlled pair | A new pair with a controlled phase and the same classical traffic |

All have the same target port, comparison, action budget, three control bits and space for four source bits. Stages allow the slowest preparation, message exchange and update. The external reservoirs, unused supply, clocks, tape, pair production, gates and physical memory reset are distinct resources. No timing or energy equality has been measured. The distributed model uses prescribed local updates and classical messages. A general stochastic network or a controller maintaining coherence across decisions would add capabilities.

## Two equations for regulation

Let $s_t$ indicate that the regime changed relative to the preceding stage, including the training regime. Then $E_{t+1}=s_t\oplus(E_t Z_t)$. If $Z_t$ is independently one with probability $q$, and $p_t=P(E_t=1)$, then

$$
p_0=0,\qquad p_{t+1}=s_t+(1-2s_t)q p_t .
$$

Now run two copies with the same past, flip just $Z_t$ between them and keep the future inputs identical. The immediate action differs precisely when $E_t=1$. The difference becomes a difference in the next gate, while both copies recover identical target and change. Each subsequent step transmits the difference exactly if its new alternative is one. Hence

$$
P(A_{t+k}\ne\widetilde A_{t+k})=p_t q^k,\qquad
\Delta E_{t+k+1}=\Delta A_{t+k}
$$

where $\Delta$ is XOR and the horizon ends at the twelfth action. This separates initial sensitivity, subsequent memory and regulation of future sensitivity.

For every schedule the simulator enumerated the 4096 fair raw words, then forced every position in turn. With a flip first and a regime change every step, a perturbation at the second action changes all 4096 second actions, 2048 third actions, 1024 fourth actions and four twelfth actions. With quiet targets the same fair source never changes an action. A closed gate insulates the controller even if its source is intrinsically random.

## Same score, different control

Borrow the entire gate schedule from an independent run on the same targets. On each stage the borrowed gate has probability $p_t$ of being open and is independent of the recipient's current alternative. The mean error recurrence is unchanged. The feedback from the recipient to its next gate has disappeared. With the borrowed sequence fixed, a changed alternative has zero subsequent effect. The [cut test](split.json) checks this.

The [joint score](choices.json) weights all $4096^2$ donor and recipient pairs on each schedule using the multiplicity of each gate word. At every stage the two mean rewards coincide exactly. For the alternating example above, the total variation distance between the two distributions of complete action sequences is $1322951/2097152$, about **0.631**. Total variation is the largest difference in probability for an event defined on the action record. The mean score has hidden a large, accessible distinction.

Even the full action distribution can miss a causal input. With device D, disable only the right module's enable. The left still supplies a fair bit when the gate is open. The entire marginal action law survives. Hold both original local tapes fixed across the cut and ask how often at least one action changes. Conditional on the original XOR tape the right bits are independent and fair, so the probability is $1-2^{-g}$ for $g$ open stages. Averaging gives $2083705/2097152$ in the same example. Suppressing the return or the learned change separately changes the action distribution there by $781/1024$ in total variation. The paired test needs control of both sources.

## A fair comparison with deterministic control

Scores below are fractions of correct actions, weighting all 12 stages and both starting regimes equally within each split. The [registered rule](control.md) also searched the 256 deterministic maps on $M,D,E$ with the same update. It selected the lowest indexed maximizer on the eight training schedules. It never used block lengths 3 and 6 for selection.

| Action rule | Training | Reserved periods 3 and 6 |
|---|---:|---:|
| A, predict the last change | $7/12$ | **$19/24$** |
| B, finite deterministic source | $37/64$ | $81/128$ |
| C or D, independent fair input | $4737/8192$ | $31631/49152$ |
| Always invert on error | $1/2$ | $1/2$ |
| Always open to a fair alternative | $1/2$ | $1/2$ |
| Selected deterministic table 0, always act zero | **$11/16$** | $5/8$ |
| No comparison reply, quiet start | $11/16$ | $5/8$ |

The no-reply control stays at zero. That it wins on the training scores exposes an imbalance in the targets. A's success on the reserved schedules comes from predicting continuation within longer regimes. With regimes changing every step and a flip first, A never succeeds while C gets $2579/8192$ and always inverting on error gets $1/2$. Opening to chance helps against a particular predictor. No general advantage over deterministic control was established.

## Coherence and replay

Device E prepares $(|00\rangle+e^{i\phi}|11\rangle)/\sqrt2$. Each X result is fair. The XOR is one with probability $q=(1-\cos\phi)/2$. Unread dephasing in the computational basis removes the off-diagonal terms and gives $q=1/2$ at every phase. This gives five policies with intact phase, $q=0,1/4,1/2,3/4,1$ at $0,\pi/3,\pi/2,2\pi/3,\pi$. Each single-port marginal stays fixed. At phase zero with alternating regimes and a flip first, dephasing changes the action distribution by about 0.999512 in total variation.

A density-matrix path sum and independent weighting of every classical word agree to within $4.7\times10^{-15}$ in total variation across all 60 phase cases, including the dephased comparisons. For a fixed setting, every observed action here can be reproduced by a classical parity source with the same conditional law. The pre-measurement phase and dephasing interventions need their own physical implementation. This comparison imposes no separated, independent choice of measurement settings as in the [two-station experiment](../learning.md).

There are two distinct replay questions.

* **Replay the raw inputs.** A tape drawn independently with the same law at preparation is operationally equivalent to fresh draws at this classical port. Couple the tapes bit for bit. Equal controller states receiving the same current alternatives and replies give equal successor states. Induction covers any subsequent intervention based on the same accessible past, provided the tape itself, unused quantum systems and source timing cannot leak. A finite generator with a short seed need not reproduce the required joint law.
* **Replay the original gate outputs.** These pulses depend on the old history. They replay the original actions on the same targets. Flip a single target and repeat. In 380,928 of the $12\times12\times4096$ comparisons the resulting action history differs from allowing the controller to gate its original raw inputs again. The last target cannot change a later action inside this trial. Replaying a consequence can conceal the process that produced it.

The controller can regulate its own susceptibility while operating on a deterministic tape. Whether a source creates new physical alternatives, and whether such creation has any subjective significance, require separate evidence.
