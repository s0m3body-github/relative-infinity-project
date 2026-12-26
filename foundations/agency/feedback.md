# Can we infer the organization of an observer from its actions?

[Programme](README.md) · [One-round contract](loop-protocol.md) · [Gates](loop.py) · [Single-decision results](loop.json)

## Compare interventions before pooling

Take two modules, one holding the learned rule $C$ and the other a persistent objective $G$. Give them a single outward and return route, followed by reversible cleanup. For each direction independently replace the travelling bit by a fresh fair donor. This preserves the unconditional distribution on that wire for fair independent $C,G$. We retain the displaced state and specify what can interact with it during the return. The [reversal study](echo.md) shows why those details matter.

With $Z$ the decision, compare

$$
\mathbb E_{c,g}\operatorname{TV}\big(P(Z|c,g),P_{\rm replay}(Z|c,g)\big)
\quad\text{and}\quad
\operatorname{TV}\big(P(Z),P_{\rm replay}(Z)\big).
$$

The first is available to an experimenter controlling the preparations. Those labels are absent from the local readout. The second can vanish when opposite changes cancel. These are interventions on the route with matched public bit statistics. They need not preserve internal correlations or act identically on coherent messages.

| Arrangement | Intact decision | Replace outward | Replace return | Pooled TV on either cut |
|---|---|---:|---:|---:|
| Passive, ignores the reply | $C$ | 0 | 0 | 0 |
| Partner sends its own goal | $C\oplus G$ | 0 | 1/2 | 0 |
| Relay returns the message unchanged | $C$ | 1/2 | 1/2 | 0 |
| Partner acts on this message | $C\oplus G$ | 1/2 | 1/2 | 0 |

All intact decisions are deterministic given $c,g$. Replacing an indispensable bit by a fair one makes the decision fair and costs exactly 1/2 in TV. The relay uses both directions but ignores the objective. The one-way device achieves the objective without reciprocal dependence. Thus even a *conditional* minimum over directions can reward a needless detour. A system that merely talks a great deal while ignoring the answer scores zero. Report the two directions, the task and the score under goal changes separately.

Both orders of decoding gave the table. Keeping a decision after a real replacement can itself disturb the entangled probe when the transmitted bit still contains the alternative. The two failures of the initial return forecasts are [preserved and explained](echo.md).

## Six decisions

[Predictions](forecast.md) · [State updates](prediction.py) · [Exhaustive comparison](prediction_study.py) · [Evidence](forecast.json)

Each round $j$ the primary sees a fresh independent fair challenge $u_j$ and declares $D_j=u_j\oplus M_j$ **before** receiving a remote reply $v_j=u_j\oplus G_j$. Initially $M_0=0$. On a delivered reply the correction bit is $e_j=D_j\oplus v_j$, so the next predictive bit is $M_{j+1}=M_j\oplus e_j$. On a missed reply the correction is zero. Retain the action, the error and the incoming port history separately. The physical experimenter specifies routing and delivery. A goal sequence is held fixed across matched runs. The predictor never receives that sequence.

Compare a single repeatedly updated cell, a directed chain of six cells and a frozen predictor. Give every apparatus six blanks, including idle ones. Both adaptive implementations start with the same logical bit and implement the same recurrence. Induction therefore gives the same visible histories even under arbitrary missed replies, the two donor treatments, and a flip of the **current logical bit** before the third action. Yet a flip of **cell zero** at that instant changes the third action of the recurrent implementation only. The chain has passed the bit along twice even if both replies were dropped.

For an intact delivered reply $M_{j+1}=G_j$. Full delivery gives average accuracy $11/12$ on the two constant goals, $1/12$ on the two alternating goals and $1/2$ over all goals. The first action is right half the time in each average. Each later action anticipates the last goal. The same adaptation is useful on one ensemble and harmful on another.

### When a large intervention looks like zero

Cut either stream and replace it by an independent fair six-bit word. For fixed goal, mask and donor, the map from the challenge word to the action word is triangular with unit coefficient on the current bit. One can recover each challenge in turn from the actions. Therefore the pooled action word is uniform even under replay.

Conditional on the challenge and goal, the intact action word is a point mass. Every delivered replay bit in the first five rounds imposes one independent fair constraint to keep the next action identical. The sixth response comes too late to affect this word. If $k$ first-five replies arrive, the replay probability of the intact word is $2^{-k}$. Hence

$$
\operatorname{TV}_{\rm conditional}=1-2^{-k},\qquad
\operatorname{TV}_{\rm pooled}=0.
$$

At full delivery this gives **31/32 versus zero**, in both directions. The frozen action ignores every reply and gives zero either way. These statements concern the action word. Dropped messages and internal cells remain part of the world.

All $64^4=16{,}777{,}216$ combinations of challenge, goal, donor and availability confirmed the predictions by integer comparison. The first run failed on two scalar unit tests. [Both versions](runs.md) agree on every batched comparison.

This is a finite-horizon example of a material distinction that survives equality of an entire intervention family at selected ports. The chain spends new storage and the recurrent implementation spends repeated access. We have supplied clocks, bit operations and route selection. We have neither priced a physical reset nor demonstrated that the machine has a subjective model of itself.
