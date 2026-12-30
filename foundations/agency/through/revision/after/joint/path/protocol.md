# Putting the private operation on a physical path

[Overview](README.md) · [Proof and scope](bound.md) · [Rounded checks](rounded.json) · [Optical evidence](photons.md)

## Why the first intervention can fail

The [earlier construction](../bound.md#how-to-duplicate-every-probability) used two types of preparation, each capped at one of the two comparison times. At the two-type critical visibility it duplicated all 64 entries of the ordinary conditional table. A hidden reversal or replacement then separated **that implementation** from the target.

Give the device a second path. Keep the residual spin, first setting and earlier observation available there. Send a spare $|0\rangle$ through the switch. Read it in the Z basis and multiply the ordinary late sign by the result. Identity keeps the sign. A half-turn about Y inverts it. A maximally mixed replacement gives an independent fair sign. The joint distribution with the original first and distant results agrees in all three cases. No inspection record is needed.

An entangled probe goes further. Keep one half of a local Bell pair and send the other through the switch. The four Pauli gates give four orthogonal Bell outcomes. A fixed local measurement supplies the two corrections for the requested axes. A complete reset gives a uniform Bell outcome. With a basis exchange the same decoding rule loses the required response. At strength 0.821 in the distant-noise example, the largest cell discrepancy is 0.189816 for an exchange and 0.134220 for a 45° turn. A [comparison over 204 strengths and three noise laws](probe.json) retains the ordinary classical writer as a control. These examples establish a weakness of the earlier protocol. Failure of those two decoys alone would give no general exclusion.

## One bit can hide a connection

After the first measurement let a private fair bit select identity or a Y half-turn on the actual spin. Store the bit in a local register. It flips both Z and X so the decoder can undo it by a sign correction, even when the switch secretly permutes the axes. Averaging over the unknown bit dephases the travelling spin in the Y basis. The resulting two-site marginal is separable, since it is a mixture of states projected onto the two local Y eigenstates. The full extension still contains a usable key.

In the [explicit replay](switch.json), at strength 0.8218 the ordinary late score is 2.219999. It survives the signed permutation with or without the correctly used key. Discarding the key instead gives zero. The Bell probe without the original spin on the tested path gives 1.109999. A separable observed marginal can therefore coexist with the full score. Losing the bit and keeping it are physically different preparations even if the limited observer sees the same two-site state.

## An intervention to reserve before measurement

1. Herald the trial. Draw the first and distant questions independently and uniformly. Each trial has a physical default if readout fails. Commit the actual delivered first sign $R$ and store its mark. Protect a scoring copy. The distant station answers only once. Isolate the sites through all commitments.
2. Randomly select **keep**, **overwrite** or **write** in equal shares as in the [masked challenge](../../protocol.md#one-launch). In overwrite, substitute a fair bit in the mark. In write, make the complementary measurement before the new requests, keep the clean first sign and that result, and disable further quantum access. Supply a blank to the switch and answer from the two saved signs. Keep the [distinct reported-sign writer](../protocol.md) as a separate earlier control.
3. At the specified cross-section perform a privately chosen signed permutation on exactly one arriving qubit. The gate is independent of every preceding state and all setting draws. A second mode bearing the setting, a reflected control pulse or a second call to the gate violates this interface. The actual late receiver can have other memory and channels.
4. Flip the mark with a fresh private bit. Deliver a second independent bit. Their combination with the mark selects the physical late measurement. Deliver and commit sign $S$. Only after this, let the analyst compute the intended physical question $z$ from the original action and protected draws. Translate $z,S$ to $k,S'$ using the gate as in the [proof](bound.md#hide-both-signs-and-the-exchange). The receiver never reads these scoring records.
5. Keep all raw and translated signs. Archive the time ordering, gate verification, arm draws and the complete herald record. Before interpreting the score, check the occupancy of the admitted mode, timing, defaults, losses, correlations between calibration errors and the possibility of a gate label reaching the receiver.

If the late device learns the gate, it can send a dummy, measure the retained qubit on the translated axis and multiply by the corresponding sign. [The direct replay](review.py) checks this escape on every simulated setting. A second reader can also take over the actual qubit and classical registers and implement the single reader's operations. Neither a count of subjects nor the metaphysical origin of the outcomes follows from the test.

## Scoring and cost

Choose **one** design before learning the new results. Use the [four coordinates](bound.md#two-disks-and-one-sign-constraint) and $J=(1-d)a+bm+co+dh$. The early measurement is the previous unsharp instrument on a Bell pair. The late measurement is sharp. The remote axes are $(Z\pm X)/\sqrt2$.

| Design | Strength | $b$ | $c$ | $d$ | Ceiling |
|---|---:|---:|---:|---:|---:|
| Four terms | 0.8201 | 0.184 | 0.697650877 | 0.697650877 | 1.38442046 |
| Three terms | 0.8212 | 0.206 | 0.694776480 | 0 | 1.40438796 |

Let $A=1-d$. The [implemented rule](rounded.py) sets $q$ to $A+c-\max(b,d/\sqrt2)$ clipped to $[0,2A]$. On a logical match count $\sqrt2(qU+2bV)+2dUV$ and on a mismatch count $\sqrt2((2A-q)U+2cV)$. Subtract one quarter of the sum of the maximum and minimum match outcomes on matches and add that amount on mismatches. This centers both ranges together without changing the mean on equally probable groups. Map the combined range linearly onto $[0,1]$ for the keep test. Apply that same map to the ceiling.

Keep the [three earlier test products](../../protocol.md#a-decision-rule-valid-with-earlier-device-memory), each starting at one, with threshold 300 and activation probabilities $1/3,2/3,2/3$. The last two tests compare the signed late product $V$ on keep with overwrite and write respectively. The sufficient launch budgets retain the conditional 1% family false-alarm and 10% combined miss limits. These require the null or alternative mean assumptions conditional on the past, protected assignments and preselected tests. Do not select among statistics after observing the outcomes.

The earlier training model has 32 addresses, four sign reversals, 360 probes and independent pilot errors of $1/8$. On each action draw fresh distinct addresses and take a majority. If $p_i$ is the vote error given the residual training state, use $g=E[1-2p_i]$ and $l=E[(1-2p_i)^2]$. The same training is used twice. At five links these are 0.99986684 and 0.99973482. Copying classical signs costs additional hardware. No copy of an unknown spin is required.

For visibility $v$ and strength $\eta$, the three ordinary means are $vg(\eta,1,\sqrt{1-\eta^2})$. The matched product is $l\eta$, $vl\eta$ or $v^2l\eta$ respectively for remote sign noise, uniform background or independent noisy reports with sign reliability $v$ on each action. An independent wrong-axis probability scales all but the first coordinate by its success probability. Overwrite halves the unperturbed late score. The classical writer has zero translated late mean because the hidden sign is fair and never supplied to it.

| At 99% visibility | Four terms, distant noise | Four terms, background | Four terms, two noisy reports | Three terms, all three models |
|---|---:|---:|---:|---:|
| One address | No gap | No gap | No gap | No gap |
| Three | 15,698,567 | No gap | No gap | 404,680,333 |
| Five | 4,490,336 | 22,664,801 | No gap | 33,401,906 |
| Seven | 4,280,398 | 20,401,529 | No gap | 31,064,638 |

At five addresses and 99% remote sign visibility, increasing each unit null by 0.001 raises the four-term budget to 12,854,715 and exhausts the three-term margin. Separately, a 1% physical axis reversal exhausts both margins. In the 0.001 visibility scan the first positive five-address gaps occur at 0.978, 0.987 and 0.991 for four terms, and 0.987 throughout for three. These are grid values. The [previous 51,339,646-launch example](../protocol.md#like-for-like-forecasts) used a different interface and writer response. The new intervention needs independent loss calibration. No quoted photon visibility establishes these whole-launch conditions.
