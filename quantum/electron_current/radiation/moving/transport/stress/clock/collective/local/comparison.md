# Can another clock replace the programmed rotation?

[Overview](README.md) · [Detector plan](protocol.md) · [Two-copy implementation](copies.py) · [Full study](parity.json) · [Joint transfer](together.json)

The [earlier analyzer](../cavity/clock.md) required a unitary tailored to the two bound waves. Here each specimen supplies a second physical preparation, independently made from the same material. A detector can compare the complete pairs by mixing the two input ports separately for each constituent. It uses no table of wave shapes. The same apparatus can also detect excitation that the phase alone misses.

## Observable and apparatus

Each copy contains a charged boson and a neutral boson. The two species are distinguishable. Corresponding species in the two ports are indistinguishable apart from their modes. The neutral particle carries the two channels. Assume coherent preparation in an equal superposition of the two flat ground states. Expose one at 2, the other at 30, or use a flat control. Time is laboratory time in the rest frame of the supports. At each endpoint use a fresh pair of clocks. Turn off binding and the perturbation, and bring corresponding modes together with equal free evolution. Any common unitary on the two specimens preserves the overlap. For the upper phase plate it must also preserve the channels or transport the plate with the state. Equal transport, prompt release and registration are assumptions. Propagation to the comparing apparatus and the removal of the incident field are not simulated.

Apply the phase $i^k$ on the upper channel of one input. At each site let the two copy ports mix by angle $\theta$ for each species. A local generator proportional to $i(a_2^\dagger a_1-a_1^\dagger a_2)$ suffices with a pulse of area $\theta$. It conserves total occupation. For matched free ports the uniform rotation commutes with the free Hamiltonian. This requires identical free dynamics during mixing and negligible residual interactions. Toggle a blank bit for each particle detected in the second output. Only its final parity is used. Combining local counts also requires a return path to the bit.

This uses the [two-copy interference method of Daley et al.](https://arxiv.org/abs/1205.1521), demonstrated with bosonic atoms by [Islam et al.](https://arxiv.org/abs/1509.01160). Those experiments establish the general technique. The present clock, two-species release and incident field are model assumptions.

Pulling the parity operator through a balanced mixer exchanges the two inputs. In a sector with exactly one particle of a species per input, at arbitrary angle its restriction is

$$
 -\cos^2(2\theta) I+\sin^2(2\theta) S ,
$$

where $S$ exchanges the two wave states of that species. This follows by transforming the creation operators and retaining one particle per input in the matrix element. The two species give a product of the two restrictions. At balance the product is the full copy exchange. The [independent occupation test](test_copies.py) enumerates four creation operators, including repeated occupations, complex states and five angle choices. Blocked ports and charged mixing alone give no phase. A single neutral mixer probes a partial overlap. A discrete momentum bin is a physical mode in these partial tests. The partial contrasts depend on how the modes are resolved.

## What the four bits can measure

Let $D_j=\langle B_j|A_j\rangle$ for normalized internal waves in channel $j$. $A$ denotes the probe, $B$ the reference. With coherent, equally occupied channels the probability of an even output count is

$$
 p_k=\tfrac12+\tfrac18|D_1+i^kD_2|^2,\qquad
 Z=p_0-p_2+i(p_1-p_3)=\tfrac12 D_1 D_2^* .
$$

At zero drive these four probabilities are $(1,3/4,1/2,3/4)$. Only parity distributions enter the phase estimate. The two copies' flat clock phases cancel. The read still requires the relative phase settings, known endpoints and a flat gap calibration to quote a fractional response.

The [previous internal propagation](../cavity/clock.md) gives first-order amplitude derivatives $a_j,b_j$ after stripping common ground evolution. With $v_j$ the original ground wave and $d_j=a_j-b_j$, the derivative of $D_j$ at zero is purely imaginary with imaginary part $\alpha_j=\Im\langle v_j|d_j\rangle$. Excited components are orthogonal separately in each channel. Define the signed clock comparison over $[t,t+T]$ by

$$
 B=\frac{\Im(Z'/Z)(t)-\Im(Z'/Z)(t+T)}{T\Omega},\qquad
 \epsilon=\frac{\gamma\sqrt{2E M_s}}{64\,\omega} .
$$

The prime means the derivative in $\epsilon$. $\Omega$ is the flat gap, $E=0.00005$ is the nominal launch energy and $\omega$ the previous continuum carrier. $\epsilon$ normalizes the record even when the transferred source delivers slightly different work. Positive values indicate slowing relative to the reference.

**A second test follows from the same bits at any amplitude.** While both branches keep their populations, the combination

$$
 \frac32-p_0-p_2=\frac{(1-|D_1|^2)+(1-|D_2|^2)}4
$$

is nonnegative and independent of the phases. It vanishes exactly when the two waves in each occupied channel coincide up to phase. If the reference is flat this tests for a departure from its ground rays. If both copies are exposed, common excitation is invisible. This test assumes perfect overlap of the transported modes. Distinguishability, losses or dephasing could also change the probabilities.

The nominally dark event is an odd count at $k=0$. Expanding the normalized rays gives

$$
 P_{\rm odd}(0)=\epsilon^2\left[
 \frac14\sum_j\|(1-|v_j\rangle\langle v_j|)d_j\|^2+
 \frac18(\alpha_2-\alpha_1)^2\right]+o(\epsilon^2) .
$$

The first term also gives the quadratic coefficient of the phase-independent combination. The real parts of second-order overlaps are fixed by normalization, so the first derivatives suffice. The calculation checks the total against half the squared norm of the tangent perpendicular to the complete two-channel state. Using the dark setting alone avoids adding the counting noise of $p_2$ but admits the phase term. A single dark event cannot by itself identify a cause.

## The earlier field

For the local upper shared emitter, equal-mass clock and window 47 to 111 on the original prepared source, the ordinary channel mixer gave +0.027735. The two-copy value with a flat control is −0.076639708. The reference exposed at 30 changes this to −0.076639705. Transferring the calibrated rotation from another material previously gave −0.166257.

| Analyzer on the earlier field, flat control | Normalized late response |
|---|---:|
| Balanced constituent mixing | −0.076640 |
| Opposite angle errors of 0.05 radians | −0.076648 |
| Relative displacement of eight length units | −0.015738 |
| Neutral port alone | +0.036903 |

The displacement multiplies opposite relative momenta by opposite phases before overlap. The folded overlap acquires $\cos(8p)$. The sudden common shift and pure Hamiltonian multiplier both give +1 at the full gate. Only the former excites internal waves. Freezing the bare strengths gives −3.425061 for this material. Two equal exposures give zero. Each of 576, 768, 1152 and 1536 momentum nodes uses both kernels and all three species. The largest change in the relative two-copy reading from the last refinement is below $2.08\times10^{-8}$ on the original histories. Imbalanced results changed by up to 0.000336.

## One launcher, two exposed copies

Use the [constant spring construction](mechanics.md), then fix the pinning rate, pulse frequency and acceleration using **only** the lower local shared emitter. At pitch 1/32 this gives a rate squared of 0.318169452647, step angle 0.008813401468, acceleration coefficient 0.0002064363634 and 11,407 steps. The [joint implementation](transfer.py) uses the linear response to a unit force, multiplying only by the calibration amplitude. The eight delivered works range from 0.00004999926 to 0.00005003655. The exposed clocks start at release. The transient before that time still counts against source cost.

For each field mode integrate the history difference $\gamma[u_\mu(t,2)/2-u_\mu(t,30)/30]/\epsilon$ over the window and divide by its duration. Call this $I_\mu$. The independently calculated mean shift and splitting use the earlier charge projections,

$$
 A=\sum_\mu I_\mu\,7c_{s\mu}\frac{c_{1\mu}+c_{2\mu}}{M_1+M_2},\qquad
 B_{\rm pole}=\sum_\mu I_\mu\,7c_{s\mu}\frac{c_{2\mu}-c_{1\mu}}{M_2-M_1}.
$$

The two projected coefficients for a pure common field must both be $M_s$. The [first reduction](first-transfer.json) reused coefficients already divided by $M_s$ before applying this new normalization. It missed the common control by about 0.0326. Recomputing both vertices directly from the raw charges removes that extra division. The two-copy calculation itself never consumed these projections.

For the upper local emitter and equal-mass receiver at the finest pitch and momentum grid, **the same launch settings** give the following readings. All values are normalized derivatives in the calculation. A large number in this table does not mean a change in frequency of order one.

| Fields | Interval | Clock from counts | Mean shift | Common component alone |
|---|---|---:|---:|---:|
| Shared | 0 to 2 | +1.545158 | +1.573255 | +1.567401 |
| Shared | 0 to 64 | +0.086933 | +0.088512 | +0.088183 |
| Shared | 47 to 111 | −0.066389 | −0.067593 | −0.067342 |
| Unrestricted | 0 to 2 | −4042.735760 | +1.571092 | +1.565551 |
| Unrestricted | 47 to 111 | +171.091322 | −0.067450 | −0.067212 |

The [full transfer](together.json) at pitch 1/32 has maximum $|B-A|$ of 4044.31 unrestricted and 0.054925 shared. Keeping just the common component gives agreement within $7\times10^{-11}$. Removing massive components in analysis is a diagnostic, inaccessible to the detector. The largest differences from the separate pole computation are $8.21\times10^{-7}$ and $5.68\times10^{-10}$. Mesh refinement from 1/16 changes the readings by up to 0.663 and 0.000267 respectively. Over the new and saved launches the changes from 1/4 to 1/8 time knots and from 1152 to 1536 momenta reach 0.001239 and $1.81\times10^{-8}$. These comparisons test numerical sensitivity. They supply no certified continuum bounds.

The earlier opposite signs persist in the joint run. On the shared late example ordinary mixing gives +0.023994 versus −0.066389 with the full comparison. Changing the emitter to its lower level in the unrestricted case changes the early equal-mass reading to +3984.131835, with mean +1.571170. That is a sensitive intervention on the energy stored in the emitter. An equal population can hide a failure, as in the [stationary test](../signals/levels.md).

## What the experiment would cost

At equal populations the work to release two flat copies suddenly is $\sum_j(\langle v_j|H_{{\rm free},j}|v_j\rangle-M_j)$. For the equal-mass local receiver this is 0.0143330 per comparison in model units. The source calibration uses 0.00005. The work estimate excludes return, preparation, detector operation and the signal-dependent correction to switching. The measurement destroys the bound pairs.

With $N$ independent trials per phase and endpoint, the variance of the phase difference near the flat inputs is $3/N$ to leading order. The shared late example has phase magnitude $1.6960\times10^{-10}$ radians. Unit signal to noise would require about $1.04\times10^{20}$ trials per setting. The unrestricted example, where the model fails badly, gives $4.3709\times10^{-7}$ radians and requires about $1.57\times10^{13}$. These are ideal statistical estimates.

For the shared example at time 111, the predicted odd probability is $1.2627\times10^{-14}$. Its pure phase contribution is only $2.92\times10^{-24}$. With zero background, $\log(20)/P_{\rm odd}$ gives about $2.37\times10^{14}$ trials for a 95% chance of at least one event. The expected pure phase count in that sample is below $7\times10^{-10}$. This tests additional motion without resolving the sign of the clock shift. Finite alignment, backgrounds, imperfect release and higher-order response must be bounded before this could become a practical test.
