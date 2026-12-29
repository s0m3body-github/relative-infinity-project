# A drifting reference and the value of knowing when to measure

[Overview](README.md) · [Protocol](protocol.md) · [Checks and reproduction](runs.md)

## A physical clock and two hidden signs

At slot $t$ a known command $u_t$ leaves one actuator as $A_t u_t$. A pickup with polarity $C_t$ can sample the input I or output O. Multiply the result by the remembered command. For a live reply the local mark is

$$
Y_t=C_t A_t^{s_t} E_t,\qquad s_t=0\text{ for I},\quad s_t=1\text{ for O}.
$$

The independent error $E_t$ has mean $c$. With probability $c$ the contact copies and otherwise it supplies a fair replacement, so its probability of being correct is $(1+c)/2$. Each head returns with probability $r$. On a simultaneous visit both heads share $C_t$ with independent errors and returns. A skip, single reading or simultaneous reading occupies one slot. Every slot advances the two signs once, including a failed visit.

$$
A_{t+1}=A_t U_t,\qquad C_{t+1}=C_t H V_t,\qquad E[U_t]=a,\quad E[V_t]=g .
$$

All innovations and initial fair $A_0,C_0$ are mutually independent. The persistent $H$ is either known positive or independent and fair. It describes whether the pickup usually keeps or reverses its orientation. The controller knows $a,g,c,r$ and the law of $H$. The signs and innovations are hidden. The request to emit a sign comes at tick $n$, one tick after the last practice slot $n-1$. The terminal estimate concerns $A_n$. The controller can act on its evidence by multiplying the request by the more probable actuator sign. The estimates, switch logic, clock and physical access are supplied. Predrawing the independent tickets produces the same laws for all causal policies.

## What observations cannot determine

**Moving output only.** Before contact error $C_t A_t$ starts fair and has independent multipliers $H U_t V_t$ conditional on $H$. Only the product $Hag$ enters their law. Swapping $a,g$ preserves every output-only transcript even under adaptive stopping. The correlation of two live inputs one tick apart is $c^2 E[H]g$. This separates distinct rates when the convention is known positive and $c>0$. With a fair convention use two ticks and the correlation is $c^2g^2$. Identifying a distribution differs from assigning a particular observed reversal to a unique cause.

**An exact ambiguity created by the schedule.** Suppose $H$ is fair, and the observer alternates sides on every tick. Replace the hidden history by

$$
H'=-H,\qquad A'_t=-A_t,\qquad C'_t=(-1)^{s_0+t}C_t .
$$

The new history has equal probability and gives exactly the same marks, silences, clock and reserves. The signs flip together on output visits and the pickup is unchanged on input visits. The terminal actuator is opposite. Coupling all remaining tickets extends the argument to arbitrarily long records, predetermined gaps respecting that same parity assignment, adaptive stopping and record-dependent payments on such a schedule. Alternating only on successful returns can break the assignment. With no other path to the actuator, the posterior is exactly fair on every compatible record. This equivalence ends with a simultaneous reading or another allowed schedule. It does not identify the two complete physical states.

**A single timing intervention.** Read I, then O $d$ ticks later, with use one tick after O. The expected product of the two marks with the target on live returns is $c^2 a g^d E[H^d]$. Each mark alone is fair and supplies no actuator information. The joint likelihood has only the product contrast, by reversal of the initial pickup. Hence optimal accuracy over all starts of this instrument is

$$
P_{\rm IO}(d)=\frac{1+r^2 c^2 a g^d |E[H^d]|}{2}.
$$

For O then I replace $a$ by $a^{d+1}$. A simultaneous split replaces $g^d E[H^d]$ by one. Two unrelated orientations, one use of each, give chance. With a fair $H$, one tick between readings gives chance and two ticks can work. With a biased prior, among positive delays and fixed final O time the best delay is one or two according as $|E[H]|$ is above or below $g$ for $0<g<1$. This timing comparison excludes the mortality cost of a wait. For a fixed schedule, observing both locations on ticks of the same parity suffices for a nonzero correlation if $a,g,c,r$ are positive. Otherwise either one site is missing altogether or the parity assignment applies.

## The earlier calibration chain reappears in time

Let $a=c=r=1$ and $H$ be fair. Write $A=A_0$ and choose one side every tick. The first mark is independent of $A,H$. Each successive product is

$$
Y_tY_{t-1}= V_{t-1}
\begin{cases}
H & \text{same side},\\
HA & \text{other side}.
\end{cases}
$$

The two unknowns $H,HA$ are independent fair signs and their product is $A$. The observer can choose either experiment simply by repeating or switching. The products and first mark reconstruct the original transcript. Thus $n+1$ slots are equivalent to exactly $n$ slots of the [two-interface experiment](../actuator/math.md) at contact quality $g$ and availability one. Use the interface with the smaller absolute vote difference. This exact reduction assumes consecutive, clean replies. In particular with noisy contacts the products share errors at adjacent times.

**Sharp limit with a cap.** For $0<g\le1$ let $V_m$ denote the total variation distance of the two binomial count laws at probabilities $(1\pm g)/2$ on $m$ trials. Give the observer the exact sign $HA$ for free and the first $m$ potential repeat readings on a tape. It can simulate any adaptive schedule with at most $m$ repeat transitions, generating switch readings independently conditional on $HA$. Its accuracy is $(1+V_m)/2$. Hence no such schedule exceeds that bound. Using $m$ repeats and $n-m$ switches gives $(1+V_m V_{n-m})/2$, approaching the bound by concentration as $n$ grows. Perfect asymptotic calibration for $0<g<1$ needs the budgets of both types to diverge. Any arbitrarily slowly diverging repeat allowance suffices if enough switches are made. A cap on switches obeys the symmetric result. With $g=0$ no such measurements help.

**Confident error.** Under strict alternation, a decoder trained with $H=1$ chooses by majority over the transition products. With fair tie breaking its success is $(1+V_n)/2$ on the training law and $(1-V_n)/2$ when $H=-1$. For $0<g<1$, the magnitude of the decoder's purported log odds is the absolute vote sum times $\ln((1+g)/(1-g))$. The magnitude diverges almost surely in both regimes. In the reversing regime the sign is eventually wrong almost surely. The observer using the correctly specified fair prior stays at chance instead.

## Can one collect the evidence before learning the stakes?

The [earlier result](../actuator/math.md) concerns fixed signs and independent equal contacts. For drifting signs, a hidden-state belief $w$ has eight nonnegative masses on $(A,C,H)$. A control multiplies by the mark likelihood and then propagates by the physical transition above. Denote the resulting unnormalized masses by $w_y$. They sum over replies and states to the previous mass. The backward update of any terminal score is $\max_s\sum_y V(w_y)$. Skipping a free measurement can be simulated by ignoring it. The implementation uses integer likelihood factors.

Let $N=\sum w$ and $X=(N+|\sum A w|)/2$. Ordinary success has terminal mass $X$. An optional sure payment $b$ gives $\max(X,bN)$. A fair hidden question, revealed after acquisition, gives terminal mass $(X+\max(X,bN))/2$. Early notice instead averages the two separately optimized experiments. The difference is nonnegative. It is positive exactly when no acquisition policy attains both individual optima. The separate topic comparison replaces the fallback decision by a guess about $H$.

**A counterexample with perfect readout.** For $a=7/8$, $g=3/4$, $H=1$, $c=r=1$ and four slots, write $V_I-V_O$ for the advantage of requiring I first with all later acquisition and decoding reoptimized. Ordinary guessing gives $-7413/1048576$. With a sure alternative $b=7/8$ the sign reverses to $+21/4096$. The ordinary optimum is $875765/1048576$ and the fallback optimum is $14771/16384$. Knowing which task will come gives $1821109/2097152$ versus $28339/32768$ for late notice. Only the payoff menu changed.

The [exact envelope](stakes.py) stores affine segments on $[1/2,1]$. At a leaf take the maximum of the two lines. At a chance node sum on their common partition. At a choice node insert any interior crossing of the two lines on each segment and keep the upper one. This recursion covers every finite adaptive program, including randomized mixtures since they cannot exceed the maximum. The first action is strictly opposite to ordinary guessing for

$$
\frac{102005}{183808}< b <\frac{4561}{4964},\qquad b\ne\frac{53}{64}.
$$

At the excluded point the initial choices tie for the fallback task. The cost of late notice is still $7413/2097152$. The incompatibility then occurs later. The same cost holds across the plateau $54709/91904\le b\le576395/635392$. The loss outside the plateau is linear down to zero at the outer endpoints and zero beyond. Agreement on the best first action alone cannot certify equivalence of complete policies.

**Robustness.** Change each of $a,g,c,r$ and the prior probability of $H=1$ by at most $\epsilon$ within the physical domain, with the same conditional independence. Couple with common uniforms for each binary innovation. Until histories disagree a policy takes the same actions. Per slot the disagreement probability added is at most $(1/2+1/2+1/2+1)\epsilon$ including availability. The initial prior costs at most $\epsilon$. For four slots each policy's expected bounded score changes by at most $11\epsilon$, and so does each optimized first-action value. Both strict signs persist for $\epsilon<21/90112$ at the two stated payoffs. This bound allows reoptimization and excludes clock slippage and dependent innovations.

## Charging the observer

The reserve process is [unchanged](../actuator/math.md#what-changes-with-a-cost). Each practice slot debits zero, one or two energy units while keeping a positive balance. One six-unit pulse reaches either reserve with equal probability up to the cap of eight. Each loses two. Energy loses another two with probability $1/4$ and maintenance one with probability $3/4$. Death at either nonpositive balance is absorbing. Each head also uses a fresh (6,6) body paying two and returning with probability $7/8$. The two heads share a pickup orientation. A terminal single traversal costs one, a double traversal two if allowed. A double uses $A_n^2=1$ before the sign changes again. The final supply round must also be survived. A death earns zero. The requested sign is independent and supplied only at delivery.

For reserve cell $z$, let $P_d(z,z')$ be surviving mass under debit $d$ and $s_d(z)$ its total. At delivery compare $s_1(z)X$ with $s_2(z)N$ when a loop is installed. Sum over independent transitions $P_d$ as well as replies in the practice recursion. When acquisition sees only availability, carry the distribution of signed posterior records conditional on that selector's information. Maximize the acquisition choice once per such group. Maximize the final delivery separately for each signed record. A blind skipper still sees actual terminal reserves.

For the conditional switch intervention, fix each observable prefix including reserves, commands and availability. Replace its selected final practice control by an independent draw from that control's conditional distribution in the same cell. The real marks are retained for delivery, including the newly chosen last reading. In the one-pass arm, survival and the full distribution of physical spending agree because the next reserve transitions depend only on current reserves and selected charges. The selected correlation with evidence can change. Optimization with a sign-blind last choice includes any such mixture, so the intervention cannot beat the strongest availability-only comparator when all earlier acquisition is also sign-blind.

## How can a useless guess support a useful purchase?

In the three-slot comparison take $a=1$, $H=1$, $g=c=3/4$, $r=7/8$. Consider two live inputs. The actuator is independent of every input reading. Let $s$ be the product of those two marks. Its mean is $gc^2$. The probability of agreement is $91/128$. The magnitude of the predicted pickup mean at the next tick is

$$
d_s=gc\frac{1+sg}{1+sgc^2}.
$$

Indeed the two prior marks $x,y$ give posterior mean $c(y+gx)/(1+gc^2xy)$ for the pickup at the second reading, and the next tick multiplies its mean by $g$. Thus $d_+=9/13$ and $d_-=9/37$. This is an estimate about the instrument, available while the actuator is exactly fair.

Let $L_j$ be the probability of surviving one more practice slot with debit $j$ and the final one-pass delivery, conditional on the reserves at this choice. Waiting earns $L_0/2$. Buying I alone earns $L_1/2$. Buying O earns $L_1(1+rcd_s)/2$. At (2,6) the reserve transitions give $L_0=11/32$ and $L_1=1/4$. The output is worthwhile precisely when $d_s>4/7$. Only agreement clears that threshold. For any context with these same inputs and a strict crossing, conditional spending has positive value. If $p$ denotes agreement probability and $D_s$ the gain of buying over waiting in that branch, the advantage over the best constant of those two actions is

$$
\min\{p D_+,(1-p)(-D_-)\},\qquad D_+>0>D_-.
$$

Randomizing the purchase with probability $p$ independently in the same context instead costs $p(1-p)(D_+-D_-)$ relative to the informed switch. This identity does not require the contact law.

At (6,4) the simultaneous option matters. With independent returns it earns

$$
\frac{L_2}{2}\big[1+rc\{(1-r)d_s+r\max(c,d_s)\}\big].
$$

If the output is missing there is no information about the actuator. Given a live output, the input, if present, updates the estimate of the common pickup. Averaging the absolute updated mean of a sign with prior magnitude $d$ over one reading of quality $c$ gives $(|d+c|+|d-c|)/2=\max(d,c)$. Here both prior magnitudes are below $c$. The distinction remains useful because the input can fail to return. The [full branch weights](driftmenu.json) show that the extra option beats waiting only after agreement. Both heads still cost energy in every such attempt.
