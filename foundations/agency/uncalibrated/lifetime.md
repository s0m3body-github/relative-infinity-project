# Can the receiver afford to learn?

[Findings](README.md) · [Calibration algebra](math.md) · [Runs](runs.md)

## A finite body

Each slot spends its fee before a fair pulse supplies six units to energy or maintenance. The recipient saturates at eight, then both accounts lose two units. Energy also loses two with probability $1/4$, maintenance loses one with probability $3/4$, independently. Both balances must remain positive, including after prepayment. The [earlier supply kernel](../receipts/bridge.py) retains the missing probability as death. Each attempted reading costs the observer one energy unit unless externally powered. Each fresh head separately starts at $(6,6)$, spends two and returns with probability $r=7/8$. A wait also consumes a supply slot. The final traversal costs one. A dead receiver never scores. We compare correct deliveries per birth at the **same deadline**.

Following any pilot time, deployment requires two paid input visits, an optional output visit or wait, then the traversal. The actuator is fixed and the reference keeps evolving. For the relative pilot interface let $B(z)$ and $B(z)+U(z)$ be optimal deployment scores from reserves $z$ with the two laws equally likely and with the true law supplied, respectively. They include the two compulsory visits. [All last decisions](lawbody.json) cover five input masks or agreements at all 64 reserves, including unreachable states. After two payments both reserves are at most six and at least one is at most four. The only reachable conflict between laws is agreement at $(2,6)$. The two gains there are equal and opposite. Thus an orientation-blind pilot with conditional variation $V$ adds exactly $VU(z)$. This identity also holds if the number of pilot attempts depends on reserves and availability alone, by applying it conditional on that history. A matched independent donor retains the purchase frequency and removes the gain.

## One earlier sign

The release of a single raw input sign changes the task. Its own distribution gives no evidence about the law, but its product with a later sign carries information. At $(2,6)$, conditional on two later positive signs, a prior live positive mark gives gain $3/8000$ and a negative one gives $-3/3200$. These conditional decisions need not explain the largest gain at birth.

For each hidden law the [receiver calculation](trace.py) propagates the likelihood $p$ and its signed moment $v=p\,\mathbb E[c C_t\mid h]$. At a live mark $x$, update to $((p+xv)/2,(v+xc^2p)/2)$, then multiply the second entry by $g$ each tick. An absent mark leaves only the tick. The hidden-law controller averages **unnormalized** pairs before taking the better of $L_0p/2$ and $L_1(p+r|v|)/2$. The sign of $v$ sets the final correction on a live output. At each previous pilot slot it maximizes over idle and input visits with independent supplies and returns. Erasures are weighted on the edges, sign likelihoods in the leaves. The relative controller instead starts deployment at $v=0$ separately for each law, keeping its pilot likelihood. The law-given control optimizes each law before averaging. A donor experiment replaces the signs of the fixed all-input routine while preserving availability, with the original policy frozen. Reserve debits at the last decision can change when this disrupts correlations.

For one paid slot, only $(3,5),(3,6),(3,7),(3,8)$ improve. At energy three the first energy pulse saturates the account with or without payment. A maintenance pulse leaves a waiting organism with at most one energy unit. Even if alive, it cannot pay for the next compulsory input visit. Consequently the **unconditional** mass arriving at the choice is identical for the two schedules in these four starts. Equal mass does not imply identical earlier mortality or energy use.

[The independent attribution](backup.py) expands the signs as products on a fixed tape. Odd factors vanish and an ordered even subset of $2j$ observations contributes $(c^2)^j g^{(t_2-t_1)+\cdots+(t_{2j}-t_{2j-1})}$ times its observed signs in the binary probability expansion. It separately removes, replaces and flips the older sign. In all four winning starts, discarding it whenever either new input arrives achieves the full optimum. At $(3,8)$ all of the gain $40131/3355443200$ occurs when both newer contacts fail. Inverting the backup produces an equal loss. Other starts have uses for the earlier sign even with two returns, but those uses fail to justify the extra payment. This is a distinction between the usefulness of a memory and its net purchase value.

## Why a proposed impossibility failed

The first test compared waiting with a very generous alternative. At the first debit, supply the true law, then let the receiver wait until deployment. Under the relative interface, further debits cannot improve information beyond this gift or improve reserves. The upper bound already beats idle at 24 pilot ticks from three starts including $(8,8)$. [The attempted exclusion](lawprice.json) remains in the evidence. Its second bound additionally reveals the orientation one tick before deployment and rounds the slow contact quality upward to $49/60$. The real channel can be produced by adding independent contact errors. Neither gift demonstrates acquisition.

The missing detail concerns even energy. Couple an idle body with one that pays at an even level, using identical pulses and drains. From any positive pair $(2i,2i-1)$ a following common idle slot either kills both, resets both to the same energy, or leaves another such pair. The energy drain is even, and on an energy pulse even the lowest pair becomes $(6,5)$ before the extra drain. Maintenance is identical. When the paying body again has even energy the paths have merged. Spending again only at even energy preserves this property. Thus survival agrees through the idle tail, although deployment can distinguish the budgets. This observation motivated the [second policy](reserve-plan.md).

## Two actual visits

Start at even energy. Attempt I at tick zero. Attempt I at tick $d$ only on a first return and even current energy. All other pilot and delay slots are idle. If both marks arrived retain whether they agree. At the disputed cell buy on agreement of the pilot endpoints and otherwise wait. Elsewhere use the common deployment decision. For $d=1$ the endpoints cannot inform the choice. The receiver needs a temporary sign and a missing status, a clock, the energy parity and a retained gate bit. Its later two signs and control logic remain separate resources.

Let $w,p,j$ be row vectors of surviving reserves immediately after the second opportunity under waiting, the pilot, and pilot histories with both replies. Let $T$ propagate one idle tick, and $n$ count **additional** waits. From a birth the exact net gain is

$$
G_n=V_d j T^n U-(w-p)T^n B .
$$

The first term vanishes under independent replacement. The second prices the identical schedule with no useful evidence. [The forward check](tail.py) propagates the receiver and return bits instead, sums all four live pilot sign assignments and decodes the final marks without using the variation formula.

## An indefinite certificate

In the original supply law restrict $T$ to the 18 even states with energy at most six and maintenance at most six. For each such state $s$, write $s^-$ for its partner with one less energy. The matrix $Q$ propagates only paths still separated after a common idle transition. It equals the odd-ending part from the lower partner projected upward. Thus $0\le Q\le T$ entrywise. Let $a$ be the odd-ending part of $p$ projected upward, $v=V_d$ times the upward projection of $j$, and $H(s)=B(s)+U(s)-B(s^-)$. All are nonnegative. The projection of $p$ equals $w$.

$$
G_n\ \ge\ v T^n U-a Q^n H.
$$

While the deficit survives we charge the entire difference between an informed high body and an uninformed low one. Once it disappears there is no such penalty. To prove positivity for every $n\ge k+l$ it suffices to find $t\ge0$ with

$$
aQ^k\le t vT^k,\qquad t Q^l H\le T^l U .
$$

Insert any number of further powers between the bounds using $Q^m\le T^m$. Strictness follows from the accessible positive two-cycle $(4,6)\leftrightarrow(6,4)$ with strict terminal margins at both ends. At full reserves and $d=2$ the [returned witness](lawtail.json) is $k=0,l=44,t=1976/49$. Direct rational checks cover the shorter waits, with the first gain at 40. All 206 winning settings have such certificates. Both probabilities still go to zero. After one slot both reserves are at most six, and three successive supplies to the same account kill the body with probability at least $1/4$ per disjoint three-slot block.

## Changing the drain while keeping its mean

For this **post hoc** challenge change only the $n$ idle slots after the second opportunity. Use drains $(0,1,2)$ with probabilities $(3/4-\eta/2,\eta,1/4-\eta/2)$. Keep every other rule and the mean energy drain $1/2$. Now $T$ acts on all 36 states. Put $D=w-p$ and $J=V_d j$. At depth $l$ enclose $T^l U$ between $aT^l B$ and $bT^l B$ using the component ratios, checking zero denominators separately. If $DT^k\ge bJT^k$ the gain is nonpositive at every $n\ge k+l$. Conversely $DT^k\le aJT^k$ proves nonnegative gain. Strict comparisons use the same accessible cycle. These are row and column inequalities, so no extrapolation of fitted slopes is involved.

[The first pass](lawuniform.json) used $l=16$ and certified through the tail for 18 of 40 disturbed settings. [The longer check](lawextend.json) used $l=32$ and common integer denominators for the other 22. At $\eta=18/4000000$ the negative certificate begins at 133, with direct checks through 224. No continuous monotonicity in $\eta$ is assumed.

For the comparison without the parity gate, the second purchase is attempted after a return whenever payable. In the undisturbed tail round its active energy **up** to even after the second opportunity. This can only improve both terminal values and all intervening survival. The same row comparison bounds this more generous competitor. In the remaining weak cases either $d=1$ and the records tell nothing, or neither route survives the prefix. This comparison rules out a gain for that particular ungated policy. It does not optimize every possible long controller.
