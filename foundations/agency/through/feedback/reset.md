# Can we tell whether the instrument disturbed the memory?

[Overview](README.md) · [Prediction](disturbance.md) · [Exact experiment](loopdrift.json) · [Finite precision](loopbounds.json)

A stored bit, sampled fairly at initialization and then read deterministically, has zero conditional uncertainty. If a reader silently replaces that bit with an independent sample with probability one half after each read, successive actions can look genuinely variable. We can sometimes detect that problem using the timing of the returns.

## What changes during the read

Between observations keep the old state with probability $\rho$, otherwise draw a new state from the original distribution. Keep the switches and emissions independent given the relevant states. Each hidden state sets a Bernoulli parameter $p_s$ for the next observed route. No counter, switch indicator or $p_s$ is revealed. All runs start in the original distribution. We seek the uncertainty of a reading **with the old state held**, $U=E h(p_s)$ in bits. The resets are an extra source in this test.

For a fair stored bit the observed bit flips at rate $a=(1-\rho)/2$. The probability of at least $k$ mismatches after the reference symbol is $a(1-a)^{k-1}$. The unlimited [recurrence score](indication.md) therefore averages $-a\log_2(a)/(1-a)$ for $a>0$. At $\rho=1/2$ this gives **two thirds of a bit** despite zero uncertainty within each state. A second device with fixed, equally likely biases $1/8,7/8$ and no read disturbance has 0.543564 bits. A ranking based on the uncorrected readout reverses their order.

| Preparation | Held-state bits | Read score at full retention | Half retention | No retention |
|---|---:|---:|---:|---:|
| Fair stored bit | 0 | 0 | 0.666667 | 1 |
| Equal mixture of biases 1/8 and 7/8 | 0.543564 | 0.543561 | 0.818171 | 1 |
| [Four-pixel gate A](../photons/depth.md) | 0.700648 | 0.700648 | 0.805786 | 0.857148 |

Scores in the table cap the mismatch count at 64. One-read frequencies are invariant under these resets. At zero retention the first two devices and an iid fair source give **identical laws for every record length**. No examination of these records can establish which device was present.

## A diagnostic before trying to invert

Let $D_j$ be the chance of disagreement at separation $j$ and let $D_{\rm held}=2E[p_s(1-p_s)]$. Write $\mu=E p_s$ and $B=2\mu(1-\mu)$. With no renewal the two samples share the state. After any renewal they are independent. Thus

$$
D_j=B-(B-D_{\rm held})\rho^j,\qquad B-D_{\rm held}=2\operatorname{Var}(p_s).
$$

Even three observations can expose a problem with the [counter and lamp](indication.md). Through cutoff two, the counter weights a minority at the first position of a triple. The lamp weights its three possible positions equally. By stationarity the two end positions have equal probability. The difference between the first and middle minority probabilities is $D_2-D_1$. Consequently

$$
E(\text{counter}-\text{scaled lamp})=\frac{D_2-D_1}{6\ln 2}.
$$

This is positive for partial renewal when the hidden biases vary. A deterministically alternating bit with random initial orientation gives $-1/(6\ln2)$, impossible here. Equality of the two scores still permits full renewal. The [test on sleep data](sleep.md) uses a related inequality that needs no recovery of $p_s$.

## Blind recovery in exact arithmetic

When $D_2>D_1$ recover $\rho=(D_3-D_2)/(D_2-D_1)$. Write $A_n$ for the probability of $n$ ones and $m_n=E p_s^n$. Partition on the first reset. For $n\ge1$,

$$
A_n=\rho^{n-1}m_n+\sum_{j=1}^{n-1}(1-\rho)\rho^{j-1}m_j A_{n-j}.
$$

Everything in the sum uses earlier moments. Divide by the no-reset probability to recover $m_n$. On the specified grid $0,1/16,\ldots,1$, take the expectation of the degree-16 Lagrange polynomial that equals one at the requested grid point and zero elsewhere. This recovers each weight using $m_0=1$ through $m_{16}$. The distribution then predicts $A_{17}$ independently of the withheld value.

We propagated the hidden state forward separately in [drift.py](drift.py). All 35 identifiable cases recovered the entire distribution and the withheld probability exactly. In 19 controls the lag ratio was indeterminate and the blind rule abstained. This includes stable devices that could be evaluated if stability were known separately. The calculation does not establish that a real instrument follows this reset law or uses this grid.

**Precision failure.** At retention 0.1 only $10^{-15}$ of 16-reading histories avoid renewal. Adding $2^{-60}$ to the last input probability alone moved the reconstructed weights by more than 25 million in half the absolute sum. These signed weights cannot be probabilities. This is a conditioning test, not a realizable change between two distributions. Exact identification does not give a feasible experiment.

## Price a coarser observation

A separate instrument can force a complete independent reset for a reference pair, giving $B$. Two ordinary pairs at separations one and two then suffice to bound the held-state entropy, without the 17-point grid. For $B>D_2$,

$$
D_{\rm held}=B-\frac{(B-D_1)^2}{B-D_2}.
$$

With independently calibrated $\rho>0$ use just $(D_1-(1-\rho)B)/\rho$. With a vanishing denominator return the conservative interval $[0,B]$ unless other calibration permits more. Neither formula applies outside the model.

For any mixture, $2D_{\rm held}\le U\le\sqrt{2D_{\rm held}}$. To see this put $x=|1-2p|$. In the power series for $1-h(p)$ the coefficients of $x^{2j}$ are $1/[2j(2j-1)\ln2]$, positive and summing to one. Hence $h(p)\ge1-x^2$. For the other side the derivative of $\sqrt{1-x^2}-h((1-x)/2)$ has the sign of $y/\sinh y-\ln 2$, $y=\operatorname{artanh}x$. This decreases through zero once and the difference vanishes at both ends. Average the two inequalities and use concavity of the square root.

The [cost calculation](bounds.py) surrounds the three measured probabilities by intervals of radius $e=2^{-j}$. With $3\cdot4^j$ independent groups per arm, the bounded-mean tail bound for a single proportion is $2\exp(-6)$. A union bound over six arms for two devices keeps the error below 0.03. To guarantee disjoint output brackets throughout that event, expand by $2e$ from each population value, covering both the sampling deviation and the reported radius. The control pair is the stored bit versus the two-bias device above. The calculation uses the first sufficient $j$ on this grid with conservative interval arithmetic.

| Retention | Groups per arm without calibration | Groups per arm with known retention |
|---:|---:|---:|
| 1 | 196,608 | 12,288 |
| 1/2 | 3,145,728 | 49,152 |
| 1/4 | 12,582,912 | 196,608 |
| 1/16 | 3,221,225,472 | 3,145,728 |
| 0 | Indistinguishable | Indistinguishable |

These are sufficient designs. No sampling runs of that size were made. Calibration, matched reset preparations, independent groups and exact binary readings are substantial supplied capabilities. The cost of learning the retention rate independently is absent. A measured distribution of sleep signals cannot supply those interventions by itself.
