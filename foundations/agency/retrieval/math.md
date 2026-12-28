# What the receiver can know and what it can control

[Study](README.md) · [Evidence](runs.md) · [Original dynamics](../retention/math.md) · [Costs and assumptions](inventory.json)

## The physical event and its cost

Keep [the same two bodies](../continuity/replacement.md). Each starts at energy five and maintenance eight. Their polarities are $K_A$ fair and $B=K_A\oplus Z$ with $P(Z=1)=z$. Each sees a fair first report, flips a line, observes movement through the noisy gate and commands zero. Energy four requires that the six-unit pulse reached energy and the large drain occurred, of probability $1/8$ per body. This leaves the local switch $T_0=B$ at the receiver's original position. With no movement at the sender, its first report A is the locked answer. The sender transmits with probability $9/128$. Requiring energy four at the receiver gives the scored event of mass $9/1024$ for every z. Knowledge of the actual polarity, correctness and disturbances is restricted to the world and scoring.

The receiver travels L sites from the switch. The donor message travels from zero to L in the last L slots of the wait t. Its arrival acts on a three-state cell and a latch as in the [previous reversible transfer](../retention/loan.py). The latch flips independently with probability $1/16$ each slot until arrival. The cell and protected answer are stable thereafter. An outgoing bit carries the distinction displaced at receipt. The local state can trigger a trip. A compulsory launch and an always-passive route are controls.

One edge takes one slot. A fresh fair challenge R is kept at the receiver. A bit travels to the old switch. The contact returns a movement bit Y through a gate with $P(G=1)=7/8$. The receiver waits until the common deadline $t+2L$. Transit failure or timeout after purchase costs the whole delivery. Contact can occur even if the answer never returns. [Forward execution](world.py) charges each attempted edge and exchanges the switch with a fresh fair bit in the destructive arm. Its non-destructive control leaves the switch unchanged. A later immediate inspection at that site distinguishes the two, although the first delivery distributions coincide.

With independent per-edge survival s, round-trip survival is $s^{2L}$. For a purchase fraction p on qualifying returns, mean transport work per birth on a full-length single line is

$$
L(1+9/128)+(9/1024)p\sum_{j=0}^{2L-1}s^j .
$$

Positioning is allocated for every birth. The first preparations and commands cost four energy across the pair. One body energy pays for the probe, including failed launches. A surcharge can leave energy two. At that energy no test followed by a command can be paid while staying live, and the maximum survival is $1/2$. This gives the extra-charge exclusion. In the copy arm, an extra sealed cell initialized at the original switch travels with the body. It is interrogated locally at t. In the priced control, one energy is deducted per copy after the initial round, leaving three before a possible read. All arms have the same supplied final pulse and action window.

The alignment of the old trace is $h=\rho^{t+L}$ for independent fair refreshes at rate $1-\rho$ a slot, so $P(T=B)=(1+h)/2$. The copy has alignment $\rho_{\rm copy}^t$. Both use the same gate. For a quiet actuator and free storage the equal-decay copy has at least as much alignment as a visit. It can simulate any smaller nonnegative alignment by a randomized reversal of the challenge before the gate, or an equivalent relabelling of its fair reference. Optimal deterministic control is at least as good as this mixture. A faster-decaying copy can lose. With the specified $7/8$ copy retention versus $15/16$ in the environment, $L\le t$ gives $(15/16)^{t+L}\ge(225/256)^t\ge(7/8)^t$. This comparison alone omits losses in transit.

The receiver gets one challenge reference during the diagnostic and a paid status in its energy reading. After the probe, a three-state cell stores the index of a terminal action for the paid branch. The extra sealed copy, external switch, message lines, protocol clock, gate and spent registers are additional resources. The calculations assume a supply for the longest route. They count actual use. They do not model combustion, microscopic isolation, a global reset cycle or a conversion between line fuel and body energy.

## One hidden launch

The local launch jointly changes the polarity to $B'=B\oplus F$ and sends $R\oplus F\oplus U$, where F is an independent fair bit and $E[(-1)^U]=\lambda$. A and the task remain unchanged. The returning bit is

$$
Y=G(R\oplus F\oplus U\oplus T).
$$

Condition on any previous history, including both actual original polarities, and on a completed trip. The payload at emission stays inaccessible. Averaging over F gives

$$
P(R=r,Y=0)=9/32,\qquad P(R=r,Y=1)=7/32.
$$

This also holds for a fair replacement trace. Thus neither the original polarity nor the sign relationship is revealed by the new port record. This claim concerns a fixed launch policy. If calibrations differ, the controller installed by the designer or the decision to launch may already differ. Even an adaptive sequence of these record-only tests on fresh preparations has identical transcript laws under opposite signs, by induction. Observing the effect of a subsequent actuation changes the experiment.

For action, the relevant bit is now $B'$. It is fair given the original history. Write $x=|\lambda|h$. The guess $R\oplus Y$ (reversed for negative relation) has posterior bias x on a hit and $7x/9$ on a miss. A hit rules out a closed gate. A miss does not. The two probabilities are $7/16$ and $9/16$. The acquired record can guide the changed body even though the old body is no better known.

## What makes an observation worth buying?

At energy three all [327 final programs](../lifetime/mark.py) have an upper envelope with survival vectors $(7/8,7/8)$, $(15/16,1/16)$ and its reflection in polarity order. One can wait, or diagnose a fresh switch and steer for either preferred polarity. The [forward kernel](../lifetime/forward.py) checks both maintenance levels. With absolute posterior bias d the best survival is

$$
W(d)=7/8+(7d/16-3/8)_+ .
$$

A hit can change the best action above $x=6/7$. A miss cannot. The optimal paid survival given successful transit is therefore

$$
W_{\rm before}=7/8+g(x),\qquad g(x)=\frac{7}{256}(7x-6)_+ .
$$

On an obligatory trip the task multiplier is $121/144$ and route survival multiplies once more. A controller built for perfect positive alignment that always uses the hit pays for a wrong sign. Its conditional survival is $7/8+7(7\lambda h-6)/256$. In a selective purchase the task multiplier is the probability of correct A **in the retained cell**. The posterior for the new polarity after purchase separates from that probability. On the skip route the original polarity can still correlate with correctness.

[The controller compiler](line.py) pools live and correct weights by polarity and by accessible record. It compares the best local paid and unpaid actions before choosing the encoder or the receipt permutation. It enumerates nine distinct encoders and all fifteen output pairings per incoming answer. A route is never chosen on the basis of an unseen error. The [continuous certificate](curve_study.py) solves for the entire z interval. A fixed controller has affine score in z because the event mass is constant. A maximizing line meeting the convex optimum at both ends of a segment is exact throughout. At a crossing of proposed support lines the solver tests the actual maximum and subdivides if necessary. It checks all endpoints by independent forward executions at both maintenance levels. The union of the two sets of corners suffices for comparing buying with skipping, even though their difference need not be convex.

At $t=L=1$, $h=225/256$ and positive shared reversal, paid survival on a returned trip is $57617/65536$. The smallest optimized advantage over skipping is $21203/805306368$ per qualifying return. With $s=255/256$, $s^2 W_{\rm before}<7/8$. A passive action always provides at least $7/8$, so no launch is justified for any z. At $t=L=2$ even reliable transport fails the bias test. The quiet arm has different bounds because its old information about B still applies.

The continuous controls also explain why optional access can be more valuable in a damaged observer. At z zero the perfect immediate apparatus has zero purchase advantage. Reducing the effective probe alignment to $225/256$ while preserving the original internal record still gives zero. Making the latch noisy alone gives an advantage of $1435/4718592$. With both changes the advantage is positive but smaller. This is a comparison of the **marginal value** of an extra port. It does not show that damaging memory improves total performance.

## Cancelling an unknown sign without calibrating it

Let the launch pair flip the actuator by F and the payload by $F\oplus S$, for an unknown fixed orientation S. In a second pass the flips are $F_2$ and $F_2\oplus S\oplus D$, with independent fair $F_2$ and $E[(-1)^D]=v$. The orientation cancels in the combined parity. The second pass is an extra device use. We allow a fresh mask on each use, a shared orientation and one extra slot. No record of a mask or S reaches the controller.

**Both before the gate.** The resulting polarity is $B''=B\oplus F\oplus F_2$ and the transmitted challenge is $R\oplus F\oplus F_2\oplus D$. The previous calculation applies with $x=|v|\rho^{t+1+L}$. If the relation changes independently and fairly, $v=0$ and there is no benefit. In a single uncalibrated pass the fair prior over S gives the same absence of benefit, averaged over that prior.

**One on each side.** The reply now passes through the second inversion after the gate. For a closed gate that inversion presents a fair masked bit. For an open gate the same parity cancellation works. The received bit is fair in either case. The combined guess $R\oplus Y$ now has the same absolute posterior bias $7x/8$ on every outcome. The gate status cannot be inferred. Its conditional survival is

$$
W_{\rm after}=7/8+(49x/128-3/8)_+ .
$$

This reaches the steering threshold at $48/49$. Both placements give optimal actuator guessing accuracy $(1+7x/8)/2$. The full joint law of polarity and the single guess is identical. If the first receiver discards everything except its guess, it attains exactly the second value. [Physical enumeration and checks](fold_study.py) use each sign and both maintenance readings. For the matched comparison the second receiver holds one slot before emitting. The early arm instead emits at t. Its trace is one slot younger.

## Sharp bounds on the value of confidence

Consider any record about a fair actuator with posterior absolute bias d bounded by x, independent of the correctness of the locked answer once the entry cell is fixed. Let $a=E[d]$. The best guess is correct with probability $(1+a)/2$. Convexity of W and the chord from zero to x give, for $x>0$,

$$
W(a)\le E[W(d)]\le 7/8+(a/x)(W(x)-7/8).
$$

At x zero both sides equal $7/8$. The lower bound is attained by constant confidence. The upper is attained by a mixture of confidence zero and x. These are sharp for the stated cap and mean. The cap comes from the declared noisy physical link. A channel exposing the hidden masks or the switch directly requires its own bound.

In the two-pass problem $a=7x/8$. Return the status G along with Y. Closed gives bias zero and open gives x. Thus the ternary record attains the upper bound. G alone is independent of the polarity. Since the best guess on a closed gate is a fair guess, the flag cannot improve guessing accuracy, even jointly with the old reading. It identifies exactly when it is worth spending the final command.

The raw site has three possibilities, closed, open zero and open one. A binary deterministic output can isolate one or none of them. Isolating closed gives only gate status. Isolating either open class is the original before-gate observation up to relabelling or reversal of the challenge. Randomized encoders are mixtures of deterministic ones. A mixture cannot beat the best component with its decoder optimized. Hence

$$
W_1=7/8,\qquad W_2=7/8+g(x),\qquad W_3=7/8+2g(x).
$$

This is the best paid survival on a completed trip for one, two or three return letters. At $x>6/7$ all three letters are needed for the largest value. The controller still needs only the three paid programs. [Exhaustive coding](flag.py) tries 1, 8 and 27 maps and tests the terminal programs. A constant return still consumes the timing and contact resources. No route treats silence as a free letter.

### What changes when the extra wire can fail?

This post-computation explanation assumes independent equal reliability s on each line and edge. One payload crosses L edges each way. A flag adds a second line back. Both return lines move together and stop if either fails. Their loss-adjusted paid values are $u^2(b+g)$ and $u^3(b+2g)$ where $u=s^L$, $b=7/8$ and $0\le g\le7/256$. A compulsory trip can favour the binary device. For example, [row r10](replyflag.json) uses one edge and $s=31/32$. Neither trip justifies replacing passive survival.

If a paid binary choice improves the task on any cell, it has to beat passive survival. A correct answer has positive conditional probability and its weight factors out on both paid routes and on waiting. Hence

$$
u>\sqrt{b/(b+g)}\ \ge\ (b+g)/(b+2g).
$$

Squaring the weak inequality gives a nonnegative difference $g(b^2+bg-g^2)$. The extra wire therefore improves every such paid choice. Where the binary controller skips, the other controller can skip too. The argument survives reoptimizing the entire code. The flag can increase fuel use. A fuel constraint, a slower second line or a different loss rate could reverse the comparison. A common time and a supplied transport reserve matter.
