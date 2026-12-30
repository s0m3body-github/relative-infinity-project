# What has to survive the first answer?

A receiver answers one question. Seal that answer. Only then draw the next question. **Can the receiver answer from a classical record alone, even if it kept everything it could write down?** In this model, sometimes we can rule that out. The decisive comparison also needs a check on when the device could learn the second question.

[Shared apparatus](sharing.md) · [Plan](delay-plan.md) · [Operator calculation](delay.py) · [All comparisons](delay.json) · [Reproduction](reproduce.md)

## A test with one distant result

Use the [same score](sharing.md#the-physical-permissions) for two answers at one site and a single sign at a distant site. The first request $x$ and distant setting $Y$ are independent fair bits. Draw a fresh match bit independently of the source and all earlier events. With probability $q$ the second request $z$ equals $x$. Otherwise it is the opposite. Announce $z$ to the instrument. The distant station gets only $Y$ and its local system. No exchange between sites is allowed before commitment. The answers can be actions already recorded in physical latches.

For independent questions, $q=1/2$. Here are the best population means of the two scores, with ideal signs.

| What is available to the readers? | Maximum mean |
|---|---:|
| Readers physically isolated from each other | 2.000000 |
| One initial quantum interaction, then any classical record | 2.236068 |
| An irrevocable first answer, then another quantum interaction | 2.288246 |
| Both questions known before the first answer | 2.414214 |

The isolated case is the [separate reader control](sharing.md#what-changes-with-isolation). In the second row, all information correlated with the distant result that can reach the second answer must pass through the classical record. In the third row we allow arbitrary remaining quantum systems, including one that comes back later. In the fourth we move the draw before the first deadline. These are restrictions on access. The first interaction can be quantum in every row.

## Can a noisy reader show the difference?

Apply the [same 32-link learner](README.md) to each delivered sign. Eight links get rechecked. The independent, unannounced sign errors act on the two recorded actions. They do not disturb the retained quantum state. Compare these imperfect devices against **perfect** rivals.

| Match probability | Reversed links | Device under test | Predicted mean | Rival ceiling | Clears it? |
|---|---:|---|---:|---:|---|
| 0.50 | 1 | Delayed quantum | 2.252578 | Classical record 2.236068 | Yes |
| 0.50 | 2 | Delayed quantum | 2.234263 | Classical record 2.236068 | No |
| 0.50 | 4 | Delayed quantum | 2.182524 | Classical record 2.236068 | No |
| 0.30 | 2 | Delayed quantum | 2.099797 | Classical record 2.088061 | Yes |
| 0.72 | 2 | Both requests early | 2.535213 | Delayed quantum 2.486839 | Yes |
| 0.72 | 4 | Both requests early | 2.476506 | Delayed quantum 2.486839 | No |

The 0.30 choice is exploratory, selected from the grid after seeing the results. At two reversals the delayed quantum approach beats the perfect classical record for every hundredth from 0.17 through 0.48. None of the 101 grid points does so at four reversals. In the 0.72 comparison, moving a single bit across a deadline can take the mean across 2.5. That number has no general significance for a person.

**A useful next experiment** would keep the two-reversal calibration fixed. Reserve the 0.30 comparison on fresh systems. Randomly replace the retained system with a fresh uncorrelated one after the first commitment, preserving all classical data and blocking other return paths. Include a device optimized for a classical record, an early-question control and an independent 0.50 comparison. Keep every accepted preparation, including default actions after lost detections. Check the physical timing of the match generator and audit all channels before interpreting any excess.

Even a small leak matters. If an independently selected fraction $f$ of the classical-record trials gets early access, maintaining the same input law and separation from the distant site, the rival ceiling becomes $(1-f)C(q)+fE(q)$ using the bounds below. If a fraction can exchange arbitrary signals across the separation, replace $E(q)$ by four for that fraction. Selection by settings or results invalidates that mixture argument. A physical comparison would need a defensible upper bound on the exceptions and a prespecified finite-sample error rule.

An excess under these conditions would challenge a particular account of what the receiver retains. It could also come from an overlooked returning system. The calculation does not locate a self, identify an experiencing subject or decide whether the full underlying dynamics are deterministic.

## Why the bounds hold

Use the [common right observables](sharing.md#a-sharp-bound-for-the-whole-word) $P,Q$ and state $\rho$. Define $A_0=P$, $A_1=Q$, $t_x=\mathrm{tr}(\rho A_x^2)$ and $d=1-q$. Thus $t_0+t_1=1$. At fixed first request $x$, let $r,s$ be the two decoded signs. After averaging the distant setting, the target mean is twice the expectation of $rA_x+sA_z$, where $z$ is the second request. Expectations of right operators here are in the states conditional on the corresponding local outputs.

We use a single inequality. If coefficients $u,v$ depend on a local outcome, with absolute values at most $c,h$, the mean expectation of $uA_x+vA_{1-x}$ is at most

$$
\sqrt{c^2t_x+h^2(1-t_x)}.
$$

Square the operator, use anticommutation, then Cauchy–Schwarz across all outcomes. Ignoring the local outcomes leaves the same right state. Averaging this square-root bound over the two first requests gives its maximum at $t_0=t_1=1/2$ by concavity.

**Only a classical record survives.** Include any independent future randomness in the record. Given it, the two possible later answers are $s_x,s_{1-x}$. Averaging over the unknown match draw gives coefficients $r+q s_x$ and $d s_{1-x}$. Their magnitudes are bounded by $1+q,d$. With the factor of two this gives

$$
C(q)=2\sqrt{1+q^2}.
$$

The first action may have been produced by a quantum measurement of arbitrary complexity. An unlimited classical transcript still obeys this bound. A system that can return later and interact with the reader lies outside this restriction.

**A quantum interaction remains possible.** The joint distribution of the first committed action and the distant outcome, given their settings, must be independent of the later match draw. This follows by summing over the later outcomes of a trace-preserving instrument. For $0<q<1$, evaluate the entire first contribution using the opposite-request ensemble. Add the second answer there with weight $d$. The coefficients $r,d s$ give a bound $\sqrt{t_x+d^2(1-t_x)}$. For the matching second answer alone the weighted bound is $q\sqrt{t_x}$. Averaging over $x$ and multiplying by two gives

$$
T(q)=\sqrt2\left(q+\sqrt{1+(1-q)^2}\right).
$$

This rearrangement is a proof about expectation values. The reported score retains every request and result. For $q=0$ only the opposite case remains. At $q=1$ the ordinary same-request ceiling applies.

**Both requests available early.** The [word bound](sharing.md) gives $E(q)=2(1-q+q\sqrt2)$. Leaking just the match bit to the first device suffices to attain it, since the first request then determines the second. A fair first sign by itself can hide this leak. Test also the joint distribution of the first sign and the distant result for each fixed setting pair. An observed change with the match draw rules out an honest delay under the stated independence assumptions. Equality alone does not enforce the timing assumption.

## Devices that reach the bounds

Use the same Bell pair and right measurements as in the [shared instrument](sharing.md). On the reader side write $D_0=Z,D_1=X$.

* For the classical record, measure along $(1+q)D_x+dD_{1-x}$ normalized to unit length, commit the sign and repeat it for either question. This attains $C(q)$.
* For retained access, set $\eta=1/\sqrt{1+d^2}$. Apply the operator $K_r=\sqrt{(I+r\eta D_x)/2}$ for result $r$. Commit $r$. On receiving $z$, measure $D_z$ on what remains. The first correlation is scaled by $\eta$. Ignoring the first sign leaves the parallel component unchanged and scales the perpendicular component by $\sqrt{1-\eta^2}$, as seen by writing both operators in the first measurement basis. The mean is $\sqrt2(\eta+q+d\sqrt{1-\eta^2})=T(q)$.
* For early access, measure $D_x$ when the questions match and $(Z+X)/\sqrt2$ when they differ. Commit the same sign twice.

The [operator calculation](delay.py) multiplies the two measurement matrices in order, sums probabilities over both signs and the distant result, and checks normalization. The strength grid is a numerical cross-check. The bounds and saturating devices supply the continuous result. The first and second scores can differ. The claimed optimum is their mean.

Sequential weak measurements and shared Bell violations have an established literature, including [Silva, Gisin, Guryanova and Popescu](https://arxiv.org/abs/1408.2272). The comparison here specifies the match probability, the classical information allowed after commitment and the earlier learner's signed error. We make no priority claim.
