# Bits reaching a subsequent operation

[Study](README.md) · [Initial plan](protocol.md) · [Return simulator](returns.py) · [Intervention plan](tag-plan.md) · [Calibration](tag.py)

## What is counted?

Consider an ideal clocked apparatus in a fixed preparation. An event supplies a word B of n independent fair bits. A bit can be fixed in a hidden source before this episode or genuinely unresolved. For example, an open implementation can prepare independent equal-amplitude qubits for computational-basis measurement and take single Born outcomes as fundamental. A closed implementation stores a tape with the same ensemble law. No participant can read the hidden tape. The random mask F of open positions belongs to the initial world and is independent of the realized B. Let D be its complement.

For a fixed circuit, let $R=f(B)$ be the **joint** record actually used in a later operation after a specified physical return. Hold all pre-existing variables, other drives and unrelated randomness fixed in each comparison. In this experiment their only additional information about B is $F,B_D$. Count

$$
 U = H(R\mid F,B_D)\quad\text{bits per episode}.
$$

This is an ensemble average of the remaining alternatives at the specified internal boundary. For a schedule of nonoverlapping independent episodes of length L ticks the rate is $U/L$. Reusing or simultaneously displaying the same record adds no new bits to the joint entropy. Correlated episodes require the joint history or its entropy chain rule. An observer can have $H(R)>0$ even when $U=0$. No statistic on the ordinary records can distinguish the all-tape and all-open realizations here, including when future commands depend on earlier visible records. For each command history the next visible conditional law is identical.

**The route has to be checked separately.** An open bypass can change the very same local action. The cutoff for counting a return and the choice of which internal operation matters are physical hypotheses. No entropy convention makes those decisions for us.

## A sharp interval

Let each position have open probability x. Use the same input order for all masks. By the chain rule, for a fixed stored set D,

$$
 I(R;B_D)=\sum_{i\in D}I(R;B_i\mid B_{D\cap[1,i-1]})
 \ \le\ \sum_{i\in D} I(R;B_i\mid B_{<i}).
$$

Independence keeps the first entropy of $B_i$ fixed. Conditioning on additional earlier bits can only decrease the entropy remaining given R. Averaging gives $I(R;F,B_D)\le (1-x)H(R)$ since R is a deterministic function of B. The event $F=\varnothing$ contributes zero uncertainty. Thus

$$
 xH(R)\le U\le \Pr(F\ne\varnothing)H(R).
$$

For independent mask entries the upper multiplier is $1-(1-x)^n$. Reading one fair input attains the lower bound. Reading their XOR attains the upper, since a single unrevealed input makes parity fair. Both have precisely the same fair output for **every** x. For four inputs and $x=1/2$ this gives 0.5 versus 0.9375 bits. The mask probabilities here are an explicit sensitivity analysis, with no inferred quantum fraction.

* If exactly one of two independent bits is open, both marginals give $x=1/2$ but XOR has a full bit. The independent-mask upper multiplier would give only 3/4.
* If the two positions copy a single fair bit and exactly one is revealed, the other is already known. The independent-input lower bound would give a spurious half bit. The physical source needs counting once.
* For a choice among the four positions with exactly k open, uniformly, substitute $x=k/4$ and upper multiplier $\mathbf1_{k>0}$. [Integer enumeration](throughreturn.json) of all 65,536 four-input binary rules found ten attaining the lower bound at every k (constants, projections and complements) and four attaining the upper at every k (constants and the two parities). For a conditional cell of size s with j ones, exponentiating s times its entropy gives $s^s/[j^j(s-j)^{s-j}]$. Products and integer powers compare the bounds without rounded logarithms. A second computation uses ordinary conditional histograms.

These are applications of entropy chain rules and random subsets. See [Madiman and Tetali](https://arxiv.org/abs/0901.0044) for related subset inequalities and [Samorodnitsky](https://arxiv.org/abs/1508.01464) for entropy and noisy functions.

## A local use and the hidden route

A launches its four-bit word and clears the source register. Each tick advances a word by one link. At distance d the second station B computes parity and can flip the reply with one test switch. At tick $2d$ the bit reaches A's latch. On the next tick it toggles A's selector. The selector chooses the first of two binary cells to read. The final task ORs both bits. For unequal cells changing the selector changes the first value read. The completed answer stays correct on every branch. The diagnostic switch is supplied at B. A never sees a circuit label, remote trace or tape.

| Installation | A's ordinary (latch, selector) | Signal bits in selector when the launch is open | Fraction of selectors changed by B's switch |
|---|---|---:|---:|
| Round trip | 00 or 11 equally | 1 | 1 |
| Matched bypass around B's switch | same | 1 | 0 |
| Replay from an independent tape | same | 0 | 0 |
| Severed, tied low | 00 | 0 | 0 |
| Received but unused | 00 or 10 equally | 0 | 0 |

The bypass implements the same parity with the same delay. The spare replay is held fixed when scoring the launch. The last column compares *matched* physical histories. Flipping all replies on independent fresh launches leaves their marginal frequency unchanged. The [six distances](throughreturn.json) run from 1 to 32. There is no remotely induced change before arrival. The simulated links cost d four-bit word slots out and d bit slots back, plus a local latch and selector, a gate, synchronization, two task bits and a source. The raw launch, spare and commands are separate preparations. There is no costed reset, energetic dynamics or relativistic implementation.

## Calibrating causal transmission without seeing the private state

Use a binary launch x here, independent of the apparatus state h and of the remote switch j. With the local launch copy cleared and no other wire, one action has the form

$$
 a=g_h(f_h(x)\oplus j).
$$

A unary binary gate is constant, identity or reversal. Consequently the sign of a for fixed h is one of $\pm1$, $\pm(-1)^j$, $\pm(-1)^{x+j}$. Only the last pair passes the launch all the way through. Call its total mixture weight T. The four measured means have the form

$$
 E[(-1)^a\mid x,j]=c+d(-1)^j+t(-1)^{x+j}.
$$

Each coefficient is the signed difference of one pair's weights, obtained by averaging the means against that sign pattern. A lone input term is forbidden. Nonnegative weights require $|c|+|d|+|t|\le1$. Conversely put each required absolute weight on its signed program, then put the leftover mass in opposite-sign pairs. This proves sufficiency and the sharp bounds

$$
 |t|\le T\le 1-|c|-|d|.
$$

Place all remaining mass outside or inside the transmitting pair to attain either endpoint. At resolution 1/32 an opposite-sign pair takes two units. [Enumeration](throughtag.json) grouped 435,897 mixtures into 23,969 frequency tables. Only 4,098 tables identified T uniquely. The all-zero means allow the full interval. This is a restricted binary version of a response-function identification problem, related to [Tian and Pearl](https://arxiv.org/abs/1301.3898).

**A way to measure T.** Prepare h once. Send a zero and a one with unchanged j, retaining the first local action for comparison. Their XOR is precisely the transmission indicator. This needs one extra local memory, a comparator, two trips and preservation of both maps through the first use. If at most e of the pairs change maps, the disagreement frequency differs from the original T by at most e in population. Concentrating changes on one response type can attain either sign of the error. Finite samples add uncertainty. With independent renewal, a fair mixture of opposite constants and one of opposite parities give identical paired records despite T being zero and one respectively. A hidden copy of both commands at A can also fake a perfect return. Link isolation is essential.

**Connecting the two quantities.** With a genuinely open fair launch, known j and all other variation fixed, $U=T$ bits. If only a fraction x of launches are open, independently of h, $U=xT$. With just the marginals, and a fair launch conditional on each open configuration, the sharp bounds are $\max(0,x+T-1)\le U\le\min(x,T)$ by overlap of two events. Calibration pulses identify a functional capacity. Assigning actual open bits to it still needs a source model and a stable distribution of maps between calibration and use.
