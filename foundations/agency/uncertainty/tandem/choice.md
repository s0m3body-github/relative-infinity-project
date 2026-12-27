# Can action reveal what the entire calibration stream misses?

[Overview](README.md) · [Receiver](apparatus.md) · [First protocol](protocol.md) · [Hidden switch forecast](choice-plan.md) · [Evidence](runs.md)

Two experiments use one game every three outputs. In both, a joint control chooses the policy before the private questions. At the end, a target is launched on a win. The [previously tested collision and downstream flag](../circulation/play.md) supply a record in time for the next dispatch. This calculation uses the same measured exit and free-motion criterion, a ten-tick latch window, four ticks for return and an ideal update. A two-tick latch is an adverse control. The objective, clocks and control table are prepared in advance. The receiver has no access to the actual damage.

## First use the second chain as a monitor

Use independent marks with a fixed but unknown $d$ uniform from 1 to 10. Let $x_d=(15/16)^d$. Play either the uncorrected game with probability of winning $p_d=1/2+x_d/(2\sqrt2)$ or the fixed answer with probability $3/4$. The companion signs are independent of the game errors at given $d$, with probability $q_d=(1+x_d)/2$ of a positive sign. Use them to choose the policy. Applying them as phase corrections would hurt in this model.

At game $t+1$ the receiver has $2t+1$ companion observations. The first current sign reaches the hub by tick 25, five ticks before dispatch. The second arrives by tick 89. It can change later decisions only. Measuring and retaining the two boundary signs conditions the next triple on a known frame. Two adjacent checks may use the same recorded boundary, but after frame correction they report separate mark signs. With ideal storage and independent fresh marks this yields the stated conditional independence.

With only the monitor available, choose the larger posterior success at each game. Actions do not affect that evidence stream. With returned motion, record also how many active plays $r$ produced how many launches $w$. Denote the number of positive companion signs by $j$. For one ordered history use weights

$$
m_d=q_d^j(1-q_d)^{2t+1-j}p_d^w(1-p_d)^{r-w}.
$$

Fixed-answer outcomes drop out because their distribution has no dependence on $d$. Compare two continuation values on these weights. The fixed answer adds no excess over 75% and branches on the two next monitor signs. The active play adds $\sum_d m_d(p_d-3/4)$ and branches on both monitor signs and its actual win. The two middle monitor branches have identical counts and multiplicity two. Future gains vanish at the deadline. The [program compiler](learn.py) clears denominators and compares integer pairs representing $a+b\sqrt2$. A separate forward calculation follows the winning and losing masses through physical target and feedback probabilities. Without motion the program uses just the trained count threshold at every depth.

| Scored games | Motion only | Earlier monitor signs only | Include first current sign | Monitor and motion | Both current signs available early, hypothetical monitor only |
|---:|---:|---:|---:|---:|---:|
| 1 | 75.2193% | 75.2193% | 75.4947% | 75.4947% | 75.6919% |
| 4 | 75.3807% | 75.7108% | 75.8314% | 75.8398% | 75.9156% |
| 16 | 75.5801% | 76.2301% | 76.2807% | 76.3031% | 76.3178% |
| 20 | 75.6267% | 76.3163% | 76.3587% | 76.3815% | 76.3905% |

[Exact decision comparisons and forward scores](learn.json) use equal flight budgets in each row. Over 16 games the combined policy can use a table with 19,992 entries and up to 1,695 occupied states at a common depth in the forward calculation. No minimality is claimed. The 48 flights include all calibration. The [old 16-sign policy](../circulation/play.md) spends 32 flights before play, leaving just five complete games at these resources. Its 76.3351% is a per-game figure after training. The new receiver pays for extra gates, signals and memory.

Replace the monitor by an independent tape with the same prior over exposures. The monitor-only policy at 16 games falls to 75.1120%. Reverse the live exposure to $11-d$ after preparing the monitor and it falls to 73.9762%. With a new independent exposure drawn each game **for both paths together**, ignore all old signs but keep the one timely sign. Every game then has the same 75.4947% opportunity as game one. The early sign can help even when there is no predictive persistence between games.

## Now make the monitor alone completely uninformative

Each game has hidden type 0 or 1. Its two internal legs both use fresh, fully dephasing marks. Type 0 gives the paths separate marks. Type 1 gives them common marks. The companion signs are independent fair bits in either case. For any hidden type history their entire distribution is the same. The same holds for the first path viewed alone. Only their relationship changes.

Use the joint readout, direct delivery and **both** corrections, or issue the safe zeros. Conditional on either type, every companion sign pair gives the same corrected game law. The motion probabilities are

| Play | Separate | Common |
|---|---:|---:|
| Fixed answers | 0.75 | 0.75 |
| Corrected pair | 0.5 | $(2+\sqrt2)/4$ |

The first active game gives only 67.6777% on average. A receiver paid for a single question should decline it. If the hidden type persists and the service is long enough, observation of the moving target itself is worth paying for.

Take a fair initial type and probability $s$ of a flip after every game. Let $m$ be the two unnormalized probabilities of the current type, $p$ the active probabilities above and $F$ the symmetric flip transition. Write $V_n(m)$ for the optimal total excess over always taking the safe answer, weighted by the mass of the history. With $V_0=0$,

$$
V_n(m)=\max\left\{V_{n-1}(Fm),\quad
m\cdot(p-3/4)+V_{n-1}(F(m\odot p))+V_{n-1}(F(m\odot(1-p)))\right\}.
$$

Here $\odot$ is componentwise multiplication. With $s=0$ safe plays can all be moved to the end and the first branch can be replaced by zero. Under alternation this shortcut fails. A safe play may give time for the unfavourable type to change. The [finite program](choice.py) chooses safe on ties and uses only actual outcomes from active play. Every action, including a safe play, consumes one full triple.

| Hidden law | First horizon with a strict gain | First act | After loss | After win | Mean success at this horizon |
|---|---:|---|---|---|---:|
| Persistent | 8 | Try | Safe | Try | 75.1791% |
| Alternating | 9 | Try | Try | Safe | 75.0750% |

These next acts apply at the first profitable horizon. A loss makes separate marks more plausible now. With alternation that means common marks are more plausible **next**. At a different horizon the same evidence can produce a different decision.

[All service trials](choice.json) retain the shorter horizons. With persistence over 256 games the score is **79.5268%**, with 129.26 expected active plays. If a separate donor with the same prior supplies the observed flags it falls to 71.3029%. The donor is not consulted about unplayed outcomes. Closing the physical latch too soon gives 74.9142%. A safe controller can always obtain 75%. These reduced scores use the learned policy without refitting it to the fault. The conditional score with advance disclosure would be the mean of 75% and 85.3553%.

## When history cannot help at any horizon

No prior outcome record can supply a posterior probability for the *next* common type above $\max(s,1-s)$, even if the previous type is revealed. The current companion signs supply no further update. The active answer can beat 75% only when that probability exceeds $1/\sqrt2$. Thus throughout

$$
1-1/\sqrt2\ \le s\le\ 1/\sqrt2
$$

every conditional expected increment is nonpositive. Summing over any finite policy gives a ceiling of 75%, attained by zeros. The first game starts at probability one half. This is a sufficient interval of impossibility. It need not exhaust all losing cases at a given horizon.

A physical obstruction is also possible. Via the hub even common marks give only 67.678% with the specified settings and one timely correction. With the direct path and *fresh independent* parity errors the best common score is at most 75% when the two correction visibilities are at most $1/\sqrt2$. A persistent faulty boundary could be informative. The single-game fault sweep alone cannot prove that stronger multi-game bound.

The concealed law can be drawn in advance, with prewritten fair signs consumed at the appropriate contacts. Indeed even a two-bit classical link between quantum preparations suffices at the completely common endpoint. The active observation distinguishes a relationship between the channels. It does not determine the origin of the draws. The apparatus has an assigned objective and installed program. No inference about conscious intention follows.
