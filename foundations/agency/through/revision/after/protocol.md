# A proposed test with two physical replacements

[Question](README.md) · [Limits](bounds.md) · [Latch](latch-plan.md) · [Decision rule](odds-plan.md) · [Delivery](delivery-plan.md)

This is a forecast for an ideal source, discrete events and specified errors. The experiment has no reserved physical data yet. A device can use the best weak instrument in the [unmodified game](../delay.md) without ever reading its stored first sign. That makes a score alone a poor test of the mark.

## One launch

1. Herald the preparation before the settings. Draw independent fair $x,y$. The reference measures once at $y$. On the other side apply the first instrument at $x$. Deliver the first bit, commit the actual action $r$ and store it in a physical latch. Protect a scoring copy. Include a physical default if readout fails.
2. Independently select one of three arms with probability 1/3 each. **Keep** leaves the mark and spin intact. **Overwrite** substitutes an independent fair mark before the flip, leaving the spin intact. **Write** measures the residual spin along the axis complementary to $x$ before the challenge, retains that classical result and the first measurement sign, and removes all remaining quantum connections to the reference. The writer may use its clean sign before transmission. The scoring copy stays inaccessible.
3. Draw two fresh independent fair bits $h,j$. The actuator flips the current physical mark by $h$. The receiver sees only the resulting mark and $j$ as challenge inputs. Use their parity to choose between $Z$ and $X$. In the write arm, return the saved first sign on a match with $x$ and the saved complementary sign otherwise. Deliver and commit the second action.
4. After commitment form $z=r\oplus h\oplus j$ from the original action and protected draws. Each sign is $(-1)^{\text{bit}}$. Score $U=RW(-1)^{xy}$ and $V=SW(-1)^{zy}$ using the [common reference](bounds.md#the-two-scores). Keep all launches, including defaults. Block all influence between sites until both actions and the distant sign are sealed.

Conditional on the entire earlier history, $z$ is fair and independent. In the keep arm the two inputs at fixed $z$ amount to $j$ and $j\oplus z$, with $j$ still fair. This implements the delayed game exactly. If either the flipped mark or $j$ cannot influence the later answer, with no side path for its private input, averaging the unused bit gives $D\le2$. Thus the stronger comparison also tests whether both inputs can influence the answer on the relevant ensembles. It does not show that the reader understands the sign or that its memory is located at a unique site.

For the specified device an overwrite makes the measurement axis correct half the time. The perpendicular correlation vanishes. The write arm gives $D=\sqrt2(\eta+\sqrt{1-\eta^2})$. The code also swaps the spin into a separate register, then either leaves it inaccessible or swaps it back. A leaked flip and backup copy can bypass the overwritten mark. The two randomized contrasts concern interventions on the specified device. A controller informed of the assignment could deliberately lower its score on the controls.

**Timing attack.** Let the two sites share a fair bit $b$ before the launch. If the first site receives $h\oplus j$ in advance it can choose $r=b\oplus h\oplus j$. Then $z=b$ looks perfectly balanced. Take $W=(-1)^{by}$ and a constant positive second sign. The scores are zero and four. The primary weighted mean is 2.667 with no quantum resource at all. Verify physical timing and isolation independently of observed input frequencies.

## Three links or five?

Use the [original receiver](../README.md) with 32 links, independent pilot error 1/8, nine initial probes per link, four hidden reversals, a new screen and five extra probes at each of eight disagreements or remaining choices. Break ties uniformly. Total calibration remains 360 probes per preparation. Draw an odd number of distinct addresses uniformly after the checks, send the same **classical** sign through them, apply the stored corrections and take a majority. Repeat for the other action with a fresh address draw. The first delivered sign sets the mark. The spin stays local. Neither the controller nor its calibration receives the hidden changed set.

| Links per action | Sign error | Expected weighted mean | Margin over the joint limit | Sufficient total launches |
|---|---:|---:|---:|---:|
| 1 | .02310096 | 2.159154 | −.081510 | No positive gap |
| 3 | .00129393 | 2.257885 | +.017221 | 5,536,382 |
| 5 | .00006658 | 2.263442 | +.022778 | 3,160,988 |
| 7 | .00000300 | 2.263730 | +.023066 | 3,082,401 |
| Ideal signs | 0 | 2.263743 | +.023079 | 3,078,763 |

These use $w=0.419$ and $\eta=0.821804$ to the shown precision. Five links are a useful compromise here. The extra transmissions, addresses, local majority and their latency have real costs beyond the probe count. No joule or timing estimate is supplied.

The [exact calculation](delivery.py) conditions on the number of wrong marks, counts disagreements among wrong and correct marks separately, and samples the tied group without replacement. Replace the selected marks with the burst majority. With $i$ errors left on the 32 links, the number drawn into the vote has a hypergeometric distribution. Average its upper tail over $i$. The [other count](review.py) fixes the selected set first. Either all eight selected links were flagged or some were unflagged and no outside link was flagged. Divide by the relevant number of ties in each case.

Repeating a single link repeats its error. Assuming independent errors on three different links would give .00157631. Choosing the eight rechecks in advance with this same update rule gives .02253127 error at width three and misses the limit. It passes at width five. The earlier perfect-list ceiling applied to a different delivery rule. With all 32 signs reversed the vote can amplify the wrong sign nearly to certainty.

**Sensitivity.** The clean model scales the two expected signs by $1-2p$ at sign error $p$. It assumes errors independent of measurements and requests. At width three an additional common inversion with probability 0.005 brings the score down to 2.235306. A visibility of 0.99 does the same. Width five gives 2.240808 under either impairment alone, only 0.000144 above the edge. That case needs about 80 billion launches by this sufficient rule. No postselection is allowed. Visibility here means a fraction of fully correlated responses with the rest giving zero mean, for example from independent fair defaults. The real apparatus needs its own loss account.

## A decision rule valid with earlier device memory

Fix the whole design before collecting data. For a joint claim require all three tests. In the keep arm use $u=(1+wU+(1-w)V)/2$. Its null conditional mean is at most $p_0=1/2+N/8$ with $N$ the chosen ceiling. For each of the two keep-versus-control comparisons use only its two arms and set $u=(1+V)/2$ on keep and $(1-V)/2$ on that control. Equal allocation gives $p_0=1/2$ under a nonpositive conditional contrast. The design means $p_1$ are $1/2+J/8$ and $1/2+(D_{\rm keep}-D_{\rm control})/16$. The three activation probabilities are 1/3, 2/3 and 2/3.

The [code](odds.py) can raise the null conditional mean by an allowance $\epsilon$. A conditional probability at most $\epsilon$ of replacing a valid unit score by an arbitrary one gives this conservative increment, provided the underlying valid trial exists and the randomized arm law is protected. A retrospective overall fraction or an unverified timing claim does not suffice. The power calculation assumes the stated alternative conditional means still hold. If $p_1\le p_0$ there is no budget for that comparison.

Start each product at one. Use factor one on an inactive launch. On an active launch use

$$
L=(p_1/p_0)^u ((1-p_1)/(1-p_0))^{1-u}.
$$

For $0\le u\le1$ the exponential lies below its endpoint chord. Under the null the conditional expected factor is at most one. A product reaching 300 at any time has probability at most 1/300 under its null, by stopping the nonnegative supermartingale at the crossing. Three such tests have joint false-alarm protection by a union bound of 1%. Dependence between products is allowed. Do not retry other weights or calibrations under the same guarantee.

Under the alternative use the chord for $L^{-1/2}$. With activation probability $s$, the chance of no crossing in $n$ total launches is at most

$$
\sqrt{300}\left[1-s+s\left(\sqrt{p_0p_1}+\sqrt{(1-p_0)(1-p_1)}\right)\right]^n.
$$

This follows by conditional iteration and Markov's inequality at the final launch. Choose $n$ to bring each bound to at most 1/30, giving at least 90% simultaneous power. The [budget check](review.json) uses 60-digit arithmetic. The argument requires the conditional mean assumptions after every earlier history. Fresh calibration draws per preparation matter. Reusing one unknown faulty register throughout could violate the power premise.

At the weaker weight 1/3 and strength 0.8 the four-reversal single-link design needs 686,909 launches with zero allowance and 971,968 at 0.001. Its unit-score gap is only 0.006252. The [first test expected a finite budget at 0.01 and failed](odds-plan.md#correction-after-the-power-calculation). The corrected test requires that failure of separation. No statistical rejection has been observed.
