# Can an observer challenge a detector with seven private bits?

[Overview](README.md) · [Drift and local gates](drift.md) · [First prediction](quiz-plan.md) · [Revised prediction](wheels-plan.md) · [Initial results](quiz.json) · [Final results](wheels.json)

## The game

The [earlier switch](cross.md) allowed an instrument to generate arbitrary signals, including a coordinated plan made years in advance. Here the instrument can even choose the first word of each new block and use everything disclosed after earlier replies. Its constraint is that no current control signal, or any other information about the private supply beyond past choices, reaches it before it commits its next reply. A session has a fixed deadline. Missing answers or a mismatch cause failure. No restart is allowed.

1. Acquire and retain the first binary pattern $x$ on $m$ slots. Its contents determine which questions can be reliably distinguished. The operator selecting the questions needs no origin or phase label.
2. Build an ordered menu of $K(x)$ different physical routings from $i\mapsto ai$ modulo $m$. Every item must be distinguishable from every other after any allowed slip and damage.
3. Choose one menu item privately, apply its [adjacent gates](orbitshift.py) and collect the second word. The honest source carries a slipped copy of $x$ through the network. A detached instrument can supply any word without learning this choice.
4. Infer the item **from the two records** by testing membership of the allowed return sets. Compare it to the retained choice. Failure to obtain a unique answer is a miss. Keep the final private-register check described below.

For the miss calculation, independently prepared uniform first words are assumed. The slips can be arbitrary. The false-acceptance guarantee also covers nonuniform and adaptive first words. The claim concerns a trusted first record, an intact measurement boundary and a single session. It does not require that each setting contain new physical indeterminacy.

## Which questions can we ask?

With arbitrary rotations, each candidate produces a set of possible second words. With possible reflection include both handednesses. In either case these sets coincide or are disjoint, so one representative per distinct set suffices. For one damaged bit allow every word within Hamming distance one of an ideal return. Join menu candidates whose allowed sets overlap. Choose a maximum independent set of this conflict graph. [One implementation](quiz.py) includes or excludes the first available multiplier. A [second solver](quiz_study.py) normalizes one choice to the identity and branches using relative multipliers. Composition with a common multiplier preserves Hamming distances and carries rotations to rotations. This proves that the normalization loses no solutions for the rotation and damage test. The tests of unknown handedness and of one damaged bit are separate.

A rotation of the first word preserves the menu size. Summing all orbits with their multiplicities covers every first word, including the two constants. At 19 sites the clean menu has all 18 choices for 502,740 first words, while 40 permit one choice. Allowing one bit of damage leaves 292,068 words with all 18 choices and 382 with one. Some patterns offer a perfectly good binary distinction but fewer than 18 reliable choices.

**First design.** Use the first $2^b$ entries of an optimum, where $b=\lfloor\log_2 K\rfloor$ capped by the remaining private bits. On each proposed answer the isolated instrument has at most one matching digit. It therefore has at most one passing string of seven private bits if the entire supply is spent. Stop unsuccessfully if the deadline arrives earlier. For independent uniform source words, multiplying the distributions of $b$ and accumulating totals below seven gives the exact miss probabilities. A one-choice block spends zero bits and still costs one pair of readings.

## Spend the same private supply more efficiently

The first design narrowly missed the clean 1% requirement at two blocks. It threw away two choices from a menu of 18. The [follow-up](wheels-plan.md) was designed after observing this failure.

Use one private, uniformly prepared integer $s$ from $0$ to $L-1$ with $L=128$. At each block use the remainder of $s$ divided by $K$ as the choice and retain the quotient for the next block. The experiment can run the complete fixed number of blocks even after spending the private supply. Require the final quotient to equal zero. The [implementation](wheels.py) never requires knowing the next menu in advance.

**False acceptance.** Condition on every private instruction and coin of a detached rival, independent of $s$. Along any passing history, each of its replies uniquely determines which setting could have passed. Even with feedback between blocks, the first answer fixes the only possible first digit, then the second answer fixes the second digit, and so on. The menu sizes on that path are fixed too. Reattach these digits in reverse order starting with the required zero quotient. This gives exactly one integer, possibly outside the allowed range. Thus at most one of the $L$ preparations passes. The probability is at most $1/L$, or 0.78125% for seven bits. The final quotient test matters. Without it, a rival repeatedly providing uniform words can always pass at menu size one.

**Sharp conditional success.** Fix the first words for the source experiment. The menu sizes are now fixed. Put $D=\prod_i K_i$. Exactly the integers $0\le s<\min(L,D)$ end in zero. Hence the success probability is
$$
\boxed{P(\text{accept source}\mid x_1,\ldots,x_n)=\min(1,D/L).}
$$
This is optimal within this menu game at the same false acceptance cap. Hold all non-setting inputs fixed, including any admissible slip and corruption rule. A detached rival can prewrite the responses for one complete setting sequence. Each such imitation must be accepted with probability at most $1/L$ over the verifier's private preparation. The $D$ sequences cover the honest possibilities. Summing gives the upper bound. This assumes one setting from the declared menu per block, fixed first words independent of the choices, and no additional trusted route revealing how the reply was produced. Costly alternatives such as another change of wiring within the block would require a new analysis.

For the source ensemble propagate a histogram of $d=\min(L,D)$, starting with $d=1$, multiplying by each new menu size and saturating at $L$. The expected value of $(L-d)/L$ is the exact miss probability. This calculation includes the first records that are unusable. There is no postselection.

| 19 positions, seven private bits | First design, two blocks | Use all choices, two blocks | Use all choices, three blocks when needed |
|---|---:|---:|---:|
| Arbitrary rotation | 1.04535% | **0.26911%** | Already below 1% |
| Rotation and possible reversal | 100% | 37.10996% | 0.02670% |
| Rotation and one possible bit flip per return | 30.15688% | 12.00054% | **0.06696%** |

These are separate error probabilities from the bound on accepting a detached instrument. At $L=100$ the bound becomes 1% and the clean two-block miss drops to 0.11181%. Preparing exactly 100 equally likely possibilities is an extra requirement.

| Slots | Clean, first design | Clean, all choices | Reversal, all choices | One flip, all choices |
|---:|---:|---:|---:|---:|
| 5 | 19 | 18 | 18 | Impossible |
| 7 | 11 | 9 | 13 | Impossible |
| 11 | 4 | 4 | 4 | 10 |
| 13 | 4 | 3 | 4 | 7 |
| 17 | 3 | 2 | 3 | 3 |
| 19 | 3 | 2 | 3 | 3 |

Each entry counts the first whole number of blocks giving at most 1% miss at $L=128$. The two impossible entries have size one for every first word. The [issued failed test](wheels-first.json) tried to index this absence of a deadline. Checking the absent value directly repaired the audit. All non-test results agreed in the replay.

## Where the physics stops

The network moves actual binary slots with local swap gates. The tests include return faults, reverse drift, a damaged answer outside the recoverable set, a choice delivered to the rival and an independent tape. The adaptive game verification includes a first-digit leak. An informed detector can precompute an allowed answer for every known setting. If it knows the whole setting supply it can pass with certainty. The upper bound requires **conditional independence of the whole supply from the rival's initial resources**. A frozen independent supply and newly generated independent choices can give precisely the same experiment. Reusing the same disclosed settings invalidates it.

The simulator does not yet construct the private supply, route controller and scorekeeper together from autonomous matter. One needs at least the two acquired words or sufficient physical summaries, a protected choice register, stored settings, a way to compile and communicate gates, timing and a final comparison. The quoted block counts omit these costs and assume a reliable first word. Both a real causal response and a mundane signal leaking around the intended network could produce success.
