# Two living carriers and one capped reserve

[Overview](README.md) · [Protocol](protocol.md) · [Original dynamics](../lifetime/math.md) · [Archived scores](toll.json)

## What is shared?

At birth choose a route and two integer energy allocations between one and eight. Each body also starts with eight units of maintenance. Both get a six-unit pulse in the first round. Only the chosen carrier gets the final round. The shared budget fixes the initial energy, two maintenance allocations and three pulse opportunities. The unused body cannot donate energy. There is no second attempt. Personal delivery does not require the unused body to survive. Transfer needs a live sender and a live receiver at the first return, then a second successful receiver round. The receiver carries the received bit unchanged. Its own earlier calibration remains available.

Each body has an independent persistent fair polarity K. In each round it can pay one energy for a fair report R, choose flip F and see $L=G(R\oplus FT)$ for a fresh fair hidden switch T and independent gate $P(G=1)=7/8$. An optional command C costs another unit. It directs the pulse to reserve $O=C\oplus T\oplus K$ (zero for energy). Waiting gives an independent fair route. Without testing it can wait or direct blindly. This gives $3+2^2 3^4=327$ deterministic local programs. Randomizing cannot improve an unconstrained expected maximum.

After charges the energy must remain positive. Add the pulse and cap each reserve at eight. Subtract two from both, then an extra two from energy with probability $1/4$ and one from maintenance with probability $3/4$, independently. End if either reserve is nonpositive. The observer sees its surviving reserves and permitted local records. The external task asks for the original K with probability $r=7/8$, else an independent fair bit. The mechanism behind the task stays hidden. A correct delivery earns one, failure zero. Keep all births.

## How to optimize

Pool indistinguishable histories before choosing the latch and final program. For one local first record with joint masses $i,j$ for the two polarities, a personal delivery program with survival probabilities $a,c$ earns at most

$$
\frac{ia+jc+r|ia-jc|}{2}.
$$

Choose the better latch at the same time as that program. Neither can see the second-round history in advance. For sending, b is the probability of copying the latch, else the receiver gets an independent fair substitute. Before the receiver's mortality the optimal contribution is $(i+j+br|i-j|)/2$. Summing over records then optimizing the initial rule gives an envelope $D_A(b)$ of straight lines.

Let $S_B$ be the receiver's best survival through two rounds. **The transfer optimum is exactly $S_B D_A(b)$.** Fix the sender history, target and channel noise. Whatever bit arrives, the receiver is left with an admissible two-round policy using its own observations. Its independent physical inputs retain their original law, so it survives with probability at most $S_B$. The score on this history also requires a correct incoming bit. Ignoring the bit for control and using a survival maximizer attains the bound. Correlated wirings, pooled reserves or rewriting the answer break this argument. [Correlated control](replacement.md)

[The calculation](bodies.py) uses 2,048 tickets per round and polarity before an added sensor. Every transfer line and four personal scores match the [earlier optimizer](../surprise/carry.json) at all 64 single-body starts and four relevances. The old failed per-polarity forecast and balanced implementation remain under test.

| Initial energy | Best personal | Best perfect transfer | Transfer first ties at b |
|---|---:|---:|---:|
| Fixed 5 + 5 | 307/512 | 5537/8192 | 1776/2401 |
| Any split of 10 | 1635/2048 | 5537/8192 | Never |
| Any split of 14 or 15 | 1635/2048 | 3503/4096 | 1286/1519 |
| Forced 8 + 8 | 46123/65536 | 12493/16384 | 4793/6076 |

At five each the sender has $D_A=\max(1/2,7/16+343b/1024)$ and $S_B=7/8$. With ten available the original can take seven and leave three to the spare. The best perfect transfer uses five each. Fourteen is the first mandatory total allowing transfer to win when each route may optimize its own split. These are preparation choices before observations. At the old $(3,8)$ with guaranteed successor arrival, $48/49$ is a **purchase** crossing. Both choices send.

## Timing the same unit of expenditure

Use eight each and $b=2/3$. Debit one sender energy unit on transfer only. No observation of the fee is allowed. At this start even the lowest live sender energy before a post-lock fee is two. Insolvency cannot select which records get transmitted. A separate [forward execution](bodies.py) fixes the sender's command to zero after a flip. It locks $R\oplus L\oplus\widehat O$, with the more likely pulse type inferred from energy. The receiver waits twice. Both original wirings independently attain the optimum.

| When sender pays | Mean overflow from both sender stores | Mean final sender energy | Polarity accuracy | Correct deliveries per birth |
|---|---:|---:|---:|---:|
| Before first round | 9/2 | 4 | 15/16 | 4495/6144 |
| After commands, before cap | 9/2 | 4 | 15/16 | 4495/6144 |
| Immediately after cap | 5 | 7/2 | 53/64 | 5487/8192 |
| After locking | 5 | 7/2 | 53/64 | 5487/8192 |
| No charge | 5 | 9/2 | 53/64 | 5487/8192 |

The common maintenance mean is $21/4$. For each sender trajectory the two final reserves, two action charges, four routine drain units, random drains, fee and overflow sum to the initial 16 plus six supplied units. There is no recycling. Paying early reduces overflow by half a unit on average. Equal nominal fees therefore have different net costs.

On the early branch, energy-pulse readings are 6 or 4 and maintenance-pulse readings 3 or 1. On the late branch the latter become 4 or 2. Paying just after the cap shifts both sets down one while retaining the collision. The two transfer lines before multiplying by $31/32$ are $1/2+49b/128$ and $1/2+147b/512$. The original's $46123/65536$ falls strictly between the two transfer scores at $b=2/3$.

**The reversal depends on the action set.** Allow the original to discard a unit before operating. It can reach $1635/2048$ by emulating seven, beating both transfers. Maximum survival optimized separately is $31/32$ at either start. Added energy hurts the use of a capped reserve as a record when disposal is prohibited.

## When does a noisy local sensor help?

At eight, a pointer to the incoming pulse restores the seven-unit optimum. So does marking the extra two-unit energy drain only on returns reading four. This second sensor needs no access to the pulse source. Both assume free undisturbing readout. A matched fair bit has no value. Across 64 starts at $r=7/8$ each perfect sensor strictly improves personal delivery at just two starts, $(8,7)$ and $(8,8)$.

At $(8,8)$ let the drain bit flip independently with probability $x\le1/2$. Conditioned on energy four after the paid command, the maintenance pulse is three times as likely as the energy pulse. In the two sensor bins write their masses and signed excesses in units of one quarter as

$$
(m,d)=(3-2x,3-4x),\quad (1+2x,4x-1).
$$

The optimal sender value before successor mortality is

$$
D_A(b,x)=\frac12+\frac{49b}{128}\left(1-\min(x,1/4)\right).
$$

At error $1/4$ even the less common reading ceases to change the preferred latch. **The sensor still informs the choice of action.** For a first hit or miss let g be 1 or $7/9$. The signed reliability of the preferred latch is $v=g|d|/m$. Among correctly answered tasks its reliability becomes $(7/8+v)/(1+7v/8)$. On a second miss it pays to steer when this exceeds $27/28$, equivalently $v>4/7$. In the stronger bin after a first hit this holds until $x=9/20$. Thus error between 25% and 45% can improve personal delivery while leaving the best transferred answer unchanged. At 40% the personal score is $184527/262144$ versus $46123/65536$ without the sensor.

[The explicit rule](sensor.py) waits on final energy six or two and uses the above conditional decision at four. Its value is piecewise affine in x. Kinks arise from a sign change or $g|d|=4m/7$. [Exact enumeration](sensor.json) checks all corners $0,13/268,1/12,1/4,39/124,9/20,1/2$ and additional grid points. For a fixed policy and b the score is affine in x, so the optimum is convex and below the chord between successive corners. The exhibited rule attains that chord. This certifies the full interval within the stated sensor law.
