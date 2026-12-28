# Who should carry the answer?

[Overview](README.md) · [Local observations](math.md) · [Calibration](learning.md) · [Runs](runs.md)

In every comparison the objective is one correct answer to the **original** wiring task. Failure before delivery scores zero. No individual receives a benefit for being alive at the end. Transfer ends the original's operation. A successor costs no reserve and arrives for certain unless stated. It receives one bit, copied with probability b and independently redrawn fair otherwise. Thus the raw match probability is $(1+b)/2$. The population denominator is births.

## The importance of the order of commitments

**Compulsory diagnostic.** From $(3,8)$ use either [symmetric implementation](math.md). First survival is $1/2$, conditional polarity accuracy $(1+q)/2$. Independent personal delivery succeeds with probability s. Under a route chosen before evidence, the two task scores conditional on first survival are

$$
s(1+rq)/2,\qquad (1+brq)/2 .
$$

At $s=3/4,r=q=7/8$, the crossing is $b=83/196$. Per birth this gives $339/1024$ for the original, $1/4$ for an uninformative copy and $113/256$ for a perfect copy. If the task instead concerns an independent new polarity the successor always gives $1/4$.

**Allow one routing flag.** On a hit the payload's signed reliability is $v=1$. On a miss it is $v=q/(2-q)$. Use the original when $b<s-(1-s)/(rv)$ for positive $rv$. Between $75/196$ and $13/28$, keep on a hit and send on a miss. At the old tie this gives $343/1024$, a gain of $1/256$ per birth. An extra independent delivery loss of $4/343$ erases that gain. In the symmetric preparations, movement alone predicts K at chance. Letting the address depend on the payload instead would expose it with $15/16$ accuracy. The latter is a separate communication channel. [Exact routing trials](relay.json)

**Optional diagnostic.** Restore commitment before evidence and let successor arrival probability be t. Over all 327 initial rules, the optimum is

$$
\max\left\{7s/16,\ 7t/16,\ s(1+rq)/4,\ t(1+brq)/4\right\}.
$$

Without a diagnostic the unknown switch masks K. Waiting has survival $7/8$ and any blind command survives only half the time. Buying a diagnostic gives survival $1/2$ regardless of command. A directed return provides at most the evidence about T from the full flip. Always directing attains mean signed reliability q. The [4,480 cases](entry.json) also vary arrival risk on both routes.

At the proposed rates with $t=1$ the original **never strictly wins**. Even the uninformed successor gives $7/16$ against the informed original's $339/1024$. The new switch is between skipping and buying the diagnostic for a successor at $b=48/49$. Giving the symmetric sender movement for routing does not restore a personal advantage. Below $13/28$ the best flag policy is bounded by its value there, already below $7/16$. Above that point it always sends. The [learning study](learning.md) treats the channel law as hidden.

## Replace s by another physical round

[Protocol](continuity-plan.md) · [Implementation](carry.py) · [Full reserve scan](carry.json)

Keep the route commitment, optional diagnostic and certain successor delivery. After a successful first round lock the bit to be scored. The original now has to operate through a **second** ordinary reserve round with a new independent switch, report, gate, pulse and drains. It may pay to steer this pulse. There is no update to the locked answer and no new observation at the receiver. This gives an internal use for information already acquired.

For live joint polarity masses $i,j$ at a first local record, take one second-round program with survival probabilities $a,b'$ for the two polarities. The best **preselected** bit contributes

$$
\frac{ia+jb'+r|ia-jb'|}{2}.
$$

Maximize over complete programs, then sum across first records and optimize the first policy. This is equivalent to choosing the bit and program together before any second-round observation. The survival control instead maximizes $ia+jb'$ and uses the best task score among ties. A separate control requires waiting during delivery. For the successor, replace the expression by $(i+j+br|i-j|)/2$ before summing and optimizing. The optimizer knows possible polarities, never the realized one.

| Relevance | Personal delivery strictly beats uninformed replacement | Of these, active delivery strictly helps | Of these, maximizing life loses task score |
|---|---:|---:|---:|
| 0 | 0/64 | 0 | 0 |
| 1/2 | 16/64 | 16 | 16 |
| 7/8 | 20/64 | 20 | 20 |
| 1 | 26/64 | 26 | 26 |

Here uninformed means $b=0$ and the successor still gets its best first rule. These are counts of reserve pairs under this model. They carry no population weighting. At the original start $(3,8)$ personal delivery gives $889/2048$, below $7/16$ even with a useless copy. A switch becomes possible with more initial energy.

## One executable example

At $(5,8)$ and $r=q=7/8$, flip and command R. Energy 6 or 4 implies an energy pulse. Energy 1 implies a maintenance pulse. Lock $A=L\oplus 1_{\{E'=1\}}$. The return masses of energies 6, 4 and 1 are $3/8,1/8,3/8$. The remaining $1/8$ die. For the fair initial mixture the answer is correct about K with probability $15/16$ in each energy group. It matches the target with probability $113/128$.

Wait if energy is 6 or 1. This gives delivery probabilities 1 and $1/2$. With energy 4 pay two for a test and command $C_2=A\oplus R_2\oplus L_2$ after flipping. Living then requires an energy pulse. Its probability is $15/16$ when the latch matches K and $1/16$ when it differs. The expected second expenditure per birth is $1/4$. The total correct mass is

$$
\left(\frac38+\frac{3}{16}\right)\frac{113}{128}
+\frac18\left[\left(\frac{15}{16}\right)^3+\left(\frac1{16}\right)^3\right]
=\frac{307}{512}.
$$

| Same starting reserves | Correct deliveries per birth | Still functioning after round two |
|---|---:|---:|
| Maximize survival, best tie for answer | 7/16 | 7/8 |
| Best answer, must wait on delivery | 4859/8192 | 43/64 for the exhibited policy |
| Pay for steering | 307/512 | 689/1024 |
| Scramble only the actuator's copy | 565/1024 | 5/8 |

The optimal successor earns $\max(1/2,7/16+343b/1024)$. This gives the personal-to-successor threshold **$166/343$**. At the tie the two routes reach the same external score. No inference about continuity of experience follows from a change of route.

## A wrong prediction about the two wirings

I initially required the command $C=R$ to achieve that same average for each K. The [first run](issued/carry.json) failed this test. Among energy returns $R\oplus T=K$. A miss is certain under K=0, whereas under K=1 it requires a failed gate. The actuator can accordingly preserve correct records preferentially.

| First command | K | Correct delivery | Probability of energy 4 and first miss |
|---|---:|---:|---:|
| R | 0 | 1263/2048 | 1/8 |
| R | 1 | 1193/2048 | 1/64 |
| Zero, relabel as below | 0 | 307/512 | 9/128 |
| Zero, relabel as below | 1 | 307/512 | 9/128 |

**Balance using a local report.** With $C=0$, define a bookkeeping polarity $K'=K\oplus R$. Then the pulse kind is $(R\oplus T)\oplus K'$ and movement is $G(R\oplus T)$. For either fixed K the fair report is independent of $R\oplus T$. The controller can therefore implement the earlier mixture by flipping the latch and directed continuation commands by R. Waiting stays unchanged. In the example it simply locks $A=R\oplus L\oplus 1_{\{E'=1\}}$ and uses the same actuator. It needs no knowledge of K and no additional random source. The controller still needs the report until the latch is set.

The [recheck](orientation-plan.md) used a concrete continuation optimized after a fixed paid flip and directed first action. At $r=7/8$ its two wirings had unequal score or survival at 44 of 64 starts before relabelling. The correction balanced both quantities on all 64, keeping the previous averages. Its personal score reached the unconstrained optimum at 41 starts, including ties. Balance alone cannot guarantee an optimal action.

**What is being protected?** Among first misses at energy 4, the original type weights are 8 to 1. With the correction these conditional odds describe the internally relabelled types within *each* actual polarity. Under the frozen policy the following rates condition on reaching this group.

| Delivery action | Survival | Correct delivery |
|---|---:|---:|
| Wait | 7/8 | 847/1152 |
| Steer using the latch | 121/144 | 1801/2304 |

On this branch steering decreases survival while increasing correct delivery. An incorrect latch tends to steer the pulse away from the energy needed to continue. The actor has no prior access to whether it is correct. This effect would be hidden by averaging over every return, where steering slightly increases survival. It is an instrumental use of a vulnerable carrier under a specified task.
