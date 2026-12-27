# Let the observer choose what to measure

[Plan](setting-plan.md) · [Local tables and Born probabilities](setting.py) · [All results](settings.json) · [Earlier separated stations](../learning.md)

At the ordinary [action port](controller.md) a matched raw tape can reproduce the demand for a new bit. What if the observer first selects *how to measure* something still distributed between two stations? We can give the classical competitor a stronger resource than a tape of outcomes. Allow every local response to its actual question, including dependence on advance knowledge about the observer.

## Where the questions come from

End a predictor trial after a selected comparison. Its **actual last error** supplies $x$ at the first station. A second station gets an independent fair question $y$. Both commit one bit without communicating. A later comparator scores $a\oplus b=xy$. Each comparison uses a new pair. Neither station reads the evaluator. There is no return from this game to the predictor in this run.

Each public schedule and handoff time defines a different input prior $p=P(x=1)$, read from all 4096 predictor tapes. The pair source may have a classical report $L$ about $x$. Charge all common predictive information to $g=\mathbb E\max_x P(x\mid L)$. In particular the trial's schedule, time, prior and any shared tape must be accounted for. A previous error can be biased or perfectly predictable. We do not assume that a latch supplies a free random setting. Require $y$ independent of $(x,L)$ and the devices' prior state. Only the two local questions and allowed source resources reach the outputs. A copy arriving after commitment is inaccessible.

## What any local replay can do

Given the shared information, fix both response tables. XORing the four requested parities gives one while XORing the four actual parities gives zero. At least one question pair fails. Any single losing pair can be chosen by solving the other three equations. Conditional on $L$, its smallest possible weight is $(1-\max_x P(x\mid L))/2$. Random mixtures cannot exceed this optimum. The exact best average local score is therefore

$$
W_{\rm local}=\frac{1+g}{2}.
$$

The [enumeration](settings.json) checks all sixteen tables separately for each report. With no report, $g=\max(p,1-p)$. For a symmetric copy of accuracy $r\ge1/2$, the best guess has $g=\max(p,1-p,r)$. Perfect disclosure on a random half of trials gives $g=(1+\max(p,1-p))/2$. A fixed replay pair that cannot respond to either question scores at best $1-p/2$. Allowing a timely message carrying $x$ gives perfect success, even with fair individual outputs using a shared mask. Isolation is an independent physical requirement.

## A phase-sensitive comparator

Use the usual [biased CHSH game](https://arxiv.org/abs/1011.6245) with an ideal pair prepared independently of the latch and report. On the span of $00,11$ its density matrix has diagonals $1/2$ and real off-diagonals $v/2$. The first station measures $Z$ for zero or $X$ for one. The second measures $Z\cos t+(-1)^y X\sin t$. The $ZZ$ correlation is one, $XX$ is $v$ and the two mixed correlations vanish. Both output marginals are fair. Thus

$$
 W(t)=\frac{1+(1-p)\cos t+vp\sin t}{2}.
$$

Align the second axis to the known vector $(1-p,vp)$ before the group. When the vector is zero any tilt gives the same score. For these measurements the best score is $(1+\sqrt{(1-p)^2+v^2p^2})/2$. It strictly exceeds the entire specified local class precisely when

$$
(1-p)^2+v^2p^2>g^2 .
$$

The code also tests the fixed angle $\pi/4$ and the reversed assignment of $X,Z$ with the sign on the $Z$ term instead. For the latter, replace the vector by $(p,v(1-p))$. The comparison uses exact squares. The density matrix computation checks all four joint output probabilities for each question pair, with largest discrepancy across the numerical checks $2.23\times10^{-16}$ or less. This is a result for the chosen axes and available report. It is not a bound on all possible quantum strategies with side information.

## Two different prices for privacy

The second comparison in the fastest alternating schedule starting with a flip gives $p=1/2$. For $v=1$ the pair scores 0.85355339. It beats the local ceiling exactly for $g<1/\sqrt2$. At $g=3/4$, a local source can score $7/8$. The [prompt pilot](information.md) still passes at that guessing accuracy with failure $27/512$. The pilot's threshold $8/9$ and this game's threshold describe different tasks. A loss of score separation alone does not establish that a local model can match the full conditional distributions.

| Across 144 handoffs, $Z$ then $X$ | Aligned angle strictly above local | Fixed angle strictly above local |
|---|---:|---:|
| Full coherence, no advance copy | 105 | 46 |
| Half coherence, no advance copy | 68 | 15 |
| Full coherence, 75% accurate symmetric copy | 61 | 0 |
| Full coherence, perfect copy on a random half | 0 | 0 |
| Full dephasing, no advance copy | 0 | 0 |

An apparently strong result for biased settings is easy to misread. Full coherence beats the private local score for every $0<p<1$ with aligned axes. The advantage approaches zero for nearly deterministic settings. A symmetric 75% copy can be useless on a highly biased trial because guessing the more frequent value already does better. An occasional perfect copy behaves differently. For $m=\max(p,1-p)$ the latter's squared guess exceeds or equals $m^2+(1-m)^2$ by $(1-m)(7m-3)/4$. This explains the zero across all 144 such trials. Neither the number of successes on this grid nor the magnitude of the advantage measures a subjective state.

The simulated separation concerns local strategies with limited information and no communication. A centralized classical simulator can compute all these probabilities. A physical implementation would have to establish the independence of the second question, bound leakage about the first and establish the isolation interval. No such hardware test has been made.
