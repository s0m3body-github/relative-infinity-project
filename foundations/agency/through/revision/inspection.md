# What can perfect measurements buy if the list is fixed in advance?

[Experiment](README.md) · [Inspection bounds](budget.py) · [Second calculation](independent.py) · [All 231 budgets and change counts](budget.json)

## The calibration required for this comparison

Use independent fair initial sign inversions on $n=32$ lanes. Switch a uniform subset of size $k$ once, independently of the old signs, receiver, source and previous history. Known pilot bits have independent error probability $p=1/8$ on top of the lane sign. The deployed bit has the lane inversion and **no additional probe noise**. Rechecks commit before the final uniform lane is revealed. The spin pair has the fixed ideal correlations in the [challenge](proof.md) independently of lane and history. The right reader forwards its marked wire. The left has no side source about the deployed sign or settings. The clock, lane selection, source law, gates, pilot reliability and charge per reading are supplied. Slot counts omit the energy and reset cost.

With the all-training reversal, every old majority, screening sign and new majority flips together. The list chosen on disagreements is unchanged. The final correction therefore flips. The memory complement and two wire flips also enter parity. With average error probability $r$ in the unflipped correction, the signed score after decoding is $2\sqrt2(1-2r)$. If only the last burst is marked, unselected lanes give zero after averaging that mark. The score is $2\sqrt2(b/n)(1-2e_5)$ for $b$ purchases and majority error $e_5$.

For a fixed list, even granting the old true signs, both early challenge bits and perfect knowledge of the selected current signs, the best possible response is a posterior majority for the remaining signs. To see why, condition on these data and the final address. The late wire flip is fair and private. Summing over it leaves the response slope in $[-1,1]$ times the posterior mean sign and the source correlation. Each of the four ideal oriented correlations is $1/\sqrt2$. Choosing the more probable sign saturates the bound. A constant response or random mixture cannot improve it. This argument requires a fixed source independent of the hidden faults. The [full-table bound](proof.md) uses different premises.

## The noisy learner

Let $e_j$ be the upper majority tail of $j$ independent errors. The probability $w$ that an old mark is now wrong is $e_9$ on unchanged lanes and $1-e_9$ on switched lanes. The disagreement rate is $q=w(1-p)+(1-w)p$. In each group the number of disagreements is binomial. The conditional probabilities of a wrong old mark among disagreements and agreements are $w(1-p)/q$ and $wp/(1-q)$ respectively, omitting empty groups. Average the surviving wrong marks under uniform tie breaking, then add $b e_5$ expected new errors. Divide by $n$. An independent calculation instead singles out the deployment lane and counts flags on the other 31.

The disagreement rule and the borrowed list both purchase exactly $b$ rechecks. An independent donor with the same exchangeable signs and random tie order picks a uniform subset, independently of the recipient. Retaining old marks ignores the new information. Expiry keeps the single screen at every lane. The informed comparison checks switched lanes first, with random ties, and uses the same noisy replacement rule. Fresh independent signs at deployment give zero signed score. No controller sees the evaluator's error labels.

## Why the advance limit is sharp

After $b$ perfect inspections there are $m=n-b$ unsurveyed lanes. Among these the number $u$ of switches is known by subtraction and has a hypergeometric law. Fix $s$ flagged screens among those $m$. If $i$ flags are correct, the joint weight for $s,i$ given $m,u$ is

$$
8^{-m}{u\choose i}{m-u\choose s-i}7^{m-u-s+2i}.
$$

Within either group the remaining lanes are exchangeable. Predict each group by comparing its conditional expected number changed with half its size. Sum the smaller expected count in each group. Average over $s,u$, then divide by $n$ since queried lanes have zero error. Every precommitted list, including any independently randomized rule, has this same best risk. Knowing old signs cannot predict which new lanes changed. At $k=4,b=8$ the score ceiling is **2.405144**, well below 2.697748 for the noisy adaptive list.

For the adaptive upper limit, allow a perfect inspection of either group. Update $u$ by the actual answer, remove the inspected lane and repeat. The remaining posterior depends only on the two group sizes and $u$. Take the better of the two expected risks at each step. [One implementation](budget.py) normalizes at each choice. [The other](independent.py) fixes the entire ordered screen word and adds unnormalized integer masses, dividing only at the end. Both give **2.731355** for the same cost. The simpler rule that always checks a flagged lane first when possible, but then uses the optimal remaining guesses, reaches 2.731348.

**Sometimes inspect the quiet connection.** Suppose four remain, two changed, only one is flagged and just one perfect inspection remains. The flag is very likely right. Checking it leaves an expected one wrong guess. Checking a quiet lane first reduces this to $721/1050$. These conditional risks use the same screen word. The [integer search](independent.py) derives both costs.

## What must coincide?

In a mixture whose class is drawn **before the uniform reversals and fresh noise**, any class committed in advance to a list obeys 2.405144 at the target, under the stated link and source calibration. In the remaining classes, local sources and incomplete response programs obey 2.5 even if they can choose their checks freely. Thus a mixture assigning every class to one of these explanations stays below or at 2.5. The same rising line in the [variance proof](proof.md) can count zero for the entire fixed-list class, applying the bound only on the remainder. This extension requires the fixed-list component itself to preserve the uniform reversal distribution, noise model and source independence. Selecting that class after seeing which lanes changed would invalidate it. It constrains a strategy class, without claiming that every realised choice needed adaptation.

## A finite design

This is a forecast at one fixed setting of the model. The score of a signed win with probability $p$ is $8p-4$. Allow a predictable exceptional fraction at most $l$ on average along every null history and grant such trials score four. With no qualifying overlap on the other trials the mean predictable win rate is at most $p_0=1/2+(2.5+1.5l)/8$. For planning use independent preparations, a target score $S$ and independent loss probability $d$ per recorded intervention. Replace lost records by fresh fair bits and keep every trial. This gives $p_1=1/2+S(1-d)^4/8$.

At $N$ trials require at least $\lfloor Np_0+\sqrt{N\log(20)/2}\rfloor+1$ wins. Take the first power of two where that count is at most $Np_1-\sqrt{N\log(10)/2}$. The one-sided Hoeffding bounds for bounded increments about their conditional expectations give size at most 5% and planned power at least 90%. The null allowance needs physical justification. These are sufficient sample sizes for separate designs, with no simultaneous guarantee across the grid.

| Four switches, eight rechecks | Preparations | Required wins |
|---|---:|---:|
| Ideal tags, no exceptions | 16,384 | 13,469 |
| 1% loss per tag, no exceptions | 65,536 | 53,562 |
| 1% loss per tag and 1% exceptions | 65,536 | 53,685 |
| 2% loss per tag, no exceptions | No separation by this test | — |

The [failed 10% boundary test](correction.md) is archived. No laboratory records were used to set these inputs.
