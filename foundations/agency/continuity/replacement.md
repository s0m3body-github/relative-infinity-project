# Which relationships have to survive replacement?

[Overview](README.md) · [Matched protocol](replacement-plan.md) · [Order challenge](order-plan.md) · [Runs](runs.md)

## A third strategy changes the comparison

Use the [earlier first miss at energy four](../surprise/delivery.md). The polarity-balanced controller's answer A agrees with the original wiring K with probability $p=8/9$. Maintenance is five or six. The latch is fixed. Let a and c be probabilities of living through delivery when the answer matches and differs from K. The target asks for K with probability $7/8$, else a fair bit. Hence

$$
 S=pa+(1-p)c,\qquad J=(15pa+(1-p)c)/16.
$$

| Final strategy | (a, c) | Survival S | Correct delivery J |
|---|---|---:|---:|
| Wait | (7/8, 7/8) | 7/8 | 847/1152 |
| Test and steer only on a hit | (119/128, 63/128) | 1015/1152 | 4781/6144 |
| Test and steer on both outcomes | (15/16, 1/16) | 121/144 | 1801/2304 |

The hit-only policy beats waiting on both criteria. It maximizes survival here. Always steering maximizes correct delivery. Moving between the two optima costs $47/1152$ of survival for $65/18432$ in correct delivery. The earlier comparison to waiting understates the survival cost and overstates the score gain.

[Both maintenance levels, all 327 programs and both answers](frontier.json) satisfy

$$
J+\frac{65}{752}S\le\frac{2891}{3384}.
$$

Both active policies attain the bound. Requiring $S\ge7/8$ leaves the hit-only optimum among deterministic programs with this record. An independent draw using always-steer with probability $7/47$ and hit-only otherwise attains $J=42161/54144$. Randomization and its source are additional resources.

### How experience can change the price

Vary the reliability p of the retained answer. Write $v=2p-1$, $r=7/8$, $w=(1+rv)/2$ and $u=(r+v)/(1+rv)$. For a hit or miss the new switch estimate has reliability $h=1$ or $7/9$. Survival prefers directing if $vh>3/4$. Correct delivery prefers it if $uh>3/4$. These tests follow by comparing directed survival $(1+vh)/2$ or $(1+uh)/2$ to waiting at $7/8$. The second calculation weights by the chance the task is answered correctly. The controller never observes that fact. Flipping reveals at least as much about the switch as leaving the two reports identical.

When $7/8\le p<55/56$, hit-only maximizes survival and always-steer maximizes J. The supporting price for one unit of survival in correct deliveries is

$$
\lambda(p)=w\,\frac{7u/9-3/4}{3/4-7v/9}.
$$

At $p=7/8,8/9,15/16,31/32$ it is respectively $25/384,65/752,17/64,205/192$. This compares evidence states. The model supplies their reliability. It does not show the controller learning the pricing law.

## What if only the actuator changes?

Hold the original record, reserves and task fixed. Independently reverse the final actuator with known probability z, hiding the event. At $p=8/9$ the task-weighted reliability becomes $(119/121)(1-2z)$. The optimal program for $0\le z\le1/2$ goes from directing on both outcomes to hit-only at $65/6664$, then to waiting at $113/952$. Beyond half, swap the command labels and use $1-z$. A known complete reversal is reversible by control. Keeping the original always-steer rule unchanged ties waiting already at $107/1666$.

At the first boundary, the one-sided optimal survival rates are $907/1088$ and $955/1088$. At equality a third deterministic program can achieve $931/1088$ at the same optimal score $7139/9216$. The limiting jump is $3/68$. The probability at the tie depends on how ties are broken. [The certificate](frontier.py) checks every program at both ends of each interval with one fixed attaining rule between them. The program scores are affine in z.

## Transferring an answer can overwrite useful local evidence

Run two bodies at $(5,8)$ with independent disturbances. Set the receiver polarity to $K_B=K_A\oplus Z$ with $P(Z=1)=z$. Both flip and command zero. Select the event that the sender returns at energy four with a miss, the receiver also at four. It has probability $9/1024$ for every z. Copy the sender's locked answer perfectly. The receiver's local record is its own report and movement $(R_B,L_B)$. Its earlier pulse is known from the energy reading. Maintenance five and six give identical attainable final probabilities.

The table reports correct deliveries **conditional on the event**. The [archive](inherit.json) also scores every birth by assigning zero outside that event. This focused comparison does not estimate an unrestricted population benefit.

| Receiver history classes kept before receipt | Same wiring | Independent wiring |
|---|---:|---:|
| 1, complete overwrite | 1801/2304 | 847/1152 |
| 2 | 231233/294912 | 9317/12288 |
| 3 | 462865/589824 | 448063/589824 |
| 4, full local evidence | 14477/18432 | 224455/294912 |

One useful local bit is $R_B\oplus L_B$, the receiver's wiring estimate. Retaining whether the estimate was certain also matters. Independent replay of the receiver's local history conditional on the donor answer preserves its distribution and loses the advantage. At independent wiring, even full local evidence falls short of a matched actuator with just the donor record. Conversely, a matched actuator with its own extra observations can outperform the donor alone.

On the specified event the donor report equals its latch, its movement is zero, the paid decisions are fixed and maintenance carries no wiring evidence. Copying these additional accessible donor records cannot substitute for receiver calibration. We did not copy the inaccessible objective state or provide a general learned-controller transfer.

## The order of compression matters

There are 15 partitions of the receiver's four local records. The protected answer is always separate. With a fixed code before receipt, each pair of merged histories must admit a common optimal final program for **each** answer. The program itself may use the answer. If compression can wait until receipt, the partition may also depend on the answer.

**Four classes are necessary before receipt for every z.** After receipt exactly three suffice when

$$
\frac{119}{121}|1-2z|\ge\frac{47}{63},
$$

and four are necessary elsewhere. This saves one memory state in the favourable regions. Three and four both require two fixed binary digits. Waiting also requires preserving the original sensors until the answer arrives.

To see the threshold, orient the candidate actuator toward the more likely setting given a correct task. Let its absolute bias be d, the left side above. A local hit identifies either orientation exactly. A local miss yields bias $7/9$ toward one of them. When aligned, combining that evidence gives $(d+7/9)/(1+7d/9)$. It reaches the always-steer cutoff $27/28$ at $d=47/63$. An aligned miss can then share a program with a hit of that orientation. The conflicting miss has bias $(d-7/9)/(1-7d/9)$, with magnitude at most $7/8$ in that range. Which miss aligns depends on the donor bit.

[Exact lower-bound check](order.py) groups the 327 programs by affine correct mass for each of the eight answer and record combinations. It finds every intersection on the upper envelope, preserving ties. At each boundary and one point between consecutive boundaries it tests every partition by intersecting the maximizing program sets within each class. Those sets are constant on the open pieces. The [certificate](order.json) gives all eight boundaries and seven intervening tests. Ticket products are multiples of 256 and final survival denominators divide 256, so the recorded integer coefficients are exact.

This is a finite test of which history must remain available for an external purpose. The replay intervention has a conceptual precedent in [Kolchinsky and Wolpert's study of correlations and viability](https://arxiv.org/abs/1806.08053). Our objective is correct delivery. If a replacement preserves the joint law of all future-relevant states and couplings, using the same controller and inputs gives the same future score by induction. Deciding whether a replacement preserves subjective identity is outside this calculation.
