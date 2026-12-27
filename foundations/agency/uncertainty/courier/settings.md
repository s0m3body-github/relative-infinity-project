# Predicting the choice that reaches the switch

[Study](README.md) · [Plan](return-plan.md) · [All paths and controls](returning.json) · [Earlier choice law](../swap/challenge.md)

Suppose an observer will check if a detector really responds to a physical source. The observer retains seven settings. A detector detached from the source can supply a convincing set of replies if it learns which test the observer will perform. Can a local interaction do that when a setting itself is changing?

## One moving sign

Label the initial X sign $H$, an early probe result $A$ and the readout of body 0 at lap 12 $B$. Each is ±1. The setting is $B$. Use [the previous noise convention](../../../../quantum/energy_exchange/assembly/memory/transfer/dependence.md) with an independent Z flip of probability $r$ on each participant just after each two-spin meeting. There are 312 opportunities on one ring. The probe and its contacts are ideal. Use one co-moving probe, one fixed body, at most one controlled Pauli per lap through a given deadline. Require the exact noiseless sign. A separate [reference test](reference.md) considers arbitrary observers.

A fixed history of Pauli errors changes a probe path's relative operator only by a sign. To find the flips that affect $A$, propagate the initial XIII through the contacts, multiplying out each local probe letter when reached, ignoring phase. At each step this is the remaining product of future probe letters carried back to that step. A Z error changes $A$ exactly where the remaining letter on the struck spin is X or Y. For $B$ propagate the initial product straight through the free circuit and count in the same way, since the free X return is exact. This gives two masks $S_A,S_B$. The probe with either control value leaves the home X sign unchanged for this fixed history. Indeed, relative to the noisy free branch the other branch is still proportional to the input X.

For $t=1-2r$, independence of flips gives
$$
\mathbb E[AH]=t^{|S_A|},\qquad \mathbb E[BH]=t^{160},\qquad
\mathbb E[AB]=t^{|S_A\triangle S_B|}.
$$
Each agreement probability is one half plus one half its corresponding correlation. The last exponent counts errors that matter to **only one** result. Both outputs can agree because the same event changed them. The [path search](returning.py) exhausted all coherent words satisfying the sign test (4,096 per body at lap 10). Dense evolution of both signs independently checked the optimal schedules under both criteria at every feasible deadline and four error rates.

## A decision made on the wrong input

Compare two visitors on body 0 at $r=0.01$. The early path best estimates $H$ there. The late path best predicts $B$.

| Path, with lap subscripts | Predicts launch | Predicts actual switch | Predicts all seven switches |
|---|---:|---:|---:|
| Z₁ Y₃ X₄ | 67.14% | 53.40% | 1.24% |
| Y₇ Y₈ Z₉ | 55.64% | 64.88% | 4.84% |

On the second path the mask sizes are 108, 160 and 60. The home sign alone agrees with the launch only 51.97% of the time. A detector need not remember the world at launch to anticipate the later switch. Body 3, always silent in single snapshots, can predict all seven with probability 4.27% using visits 6 through 10. For either path seven perfect rings give certainty. At $r=1/2$ each listed path returns to the independent-guess value.

## How to score seven settings

Take two clean 19-slot blocks of the [earlier experiment](../swap/challenge.md). Use first pattern 11 in integer notation, with ones on slots 0, 1 and 3. All 18 nonzero multipliers produce distinguishable rotation classes. For an integer $s$ encoded by the seven home signs, the switches use the remainder and quotient on division by 18. The final quotient after both blocks is zero. Each of the 128 settings has a unique pair of accepted classes. Testing all $128^2$ setting and reply pairs gives 128 diagonal hits and zero others. We deliberately choose two complete menus so no inconclusive first pattern hides the effect.

An independent response to uniform settings can succeed with probability at most $1/128$. With independent rings and copies of one probe the response indexed by the seven $A$ signs succeeds with probability $\Pr(A=B)^7$. This uses the same transcript test. It changes what the detector can touch. The comparison supplies feedthrough from the seven local readings, a protected first pattern, exact menu operations and an ideal late decoder. It does not simulate their physical construction. The earlier theorem for a detector independent of the settings survives. Shared disturbances and a joint initial state invalidate the product calculation.
