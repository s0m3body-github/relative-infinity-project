# Can memory rescue the reflected microwave correlation?

**[Experimental comparison](../reflector/microwave.md) · [Registered audit](microwave-protocol.md) · [Calculation](passive.py) · [Records and margins](observer-passive.json)**

A nonlinear or history-dependent reflector still faces a restriction if the two receiving chains measure the same classical intensity. The restriction attaches to the entire measurement model.

## What was measured

[Hoi et al., pp. 2–3](https://arxiv.org/pdf/1201.2269#page=2) report $0.51\pm0.05$ for the reflected zero-delay correlation at −132 dBm. The comparison uses 55 MHz bandwidth. The experiment estimates a covariance from separate output powers and uses source-off measurements to remove background in the means. In population notation the corresponding quantity is

$$
1+\frac{\operatorname{Cov}(P_1(t),P_2(t+d))}
{(\mathbb E P_1-\mathbb E P_{1,N})(\mathbb E P_2-\mathbb E P_{2,N})}.
$$

The authors assume uncorrelated amplifier noise and a cold unused input. They describe independent digitizers, filtering and relative trigger uncertainty of one sample. The [theoretical comparison on page 3](https://arxiv.org/pdf/1201.2269#page=3) averages three predictions at offsets −10, 0 and +10 ns. That modelling convention alone cannot establish equal actual probabilities or identify the signal transfer functions of the two channels.

## A sharp conditional inequality

Assume a stationary nonnegative common filtered intensity $I$ with finite second moment and positive mean. Normalize it to mean one. Require positive proportional responses, correct background subtraction, conditionally unbiased errors with zero cross-covariance at each lag, and timing weights independent of signal and noise. These conditions suffice to identify the population statistic with $g(d)=\mathbb E[I(t)I(t+d)]$. A common gain cancels. No conversion of incident power to photons is needed.

Write $a=g(0)$ and $b=g(d)=g(-d)$. Positivity gives $b\ge0$. Jensen gives $a\ge1$ and $\mathbb E[(I(t)+I(t+d))^2]\ge4$, hence $a+b\ge2$. For centre weight $p$ and the remaining weight at the two side delays,

$$
J_p=pa+(1-p)b\ \ge\ \min(1,2p).
$$

For $p\le1/2$ use $p(a+b)+(1-2p)b$. Otherwise use $(1-p)(a+b)+(2p-1)a$. A uniformly shifted periodic waveform alternating between 0 and 2 every $d$ attains the low branch. Constant intensity attains the high branch. The two side weights may differ for the common stationary signal.

Equal weights give $2/3$, above 0.61, the point plus two quoted errors. This condition rules out matching that interval with **any** mechanism producing the stipulated population statistic, including a classical oscillator with saturation, memory or random internal dynamics. It cannot alone identify the physical cause of the discrepancy, establish a confidence level or exclude arbitrary classical detector models.

## Where the argument can break

For stationary jointly observed nonnegative normalized signals $X,Y$, let $m=(X+Y)/2$ and $e=(X-Y)/2$. For symmetric delays the two cross terms cancel by stationarity. Cauchy–Schwarz bounds the averaged autocorrelation of $e$ by $\mathbb E[e^2]$. Applying the previous proof to $m$ gives

$$
J_p(X,Y)\ge\min(1,2p)-\mathbb E[(X-Y)^2]/4.
$$

At equal centre and side weights the separate changes below would be **necessary** to reach each reported target if that alone were the failing assumption. They are conditional thresholds. None was measured here.

| Quantity | At 0.51 | At 0.61 |
|---|---:|---:|
| Centre weight at most, if jitter alone changes | 0.255 | 0.305 |
| RMS mismatch at least, each signal divided by its own mean | 0.792 | 0.476 |
| Downward covariance bias at least, in units of true net mean product | 0.15667 | 0.05667 |
| Estimated denominator divided by correct product at most | 0.68027 | 0.85470 |

The last row follows from $1-1/(3b)$ with denominator factor $b$. It concerns the covariance estimator. Scaling the whole correlation by $1/b$ would give the wrong result.

Counterexamples help identify required controls.

* Complementary long bright and dark blocks in the two channels can make the product nearly zero. Equal average signal power does not establish a common intensity.
* A common constant signal with opposing additive errors of long correlation time gives a similar false reduction. Independent amplifiers alone cannot control upstream common noise.
* Alternating bright and dark intervals give zero if the centre is skipped. With equal weights but denominator factor 0.7 they give about 0.524.
* Without stationarity take a mean-one binary intensity at the central time equal to 0 or 2 with equal probabilities. This example at exactly equal probabilities saturates the bound with complementary neighbours. To violate it, take the central intensity $1/q$ on a set of probability $q>1/2$, zero otherwise. On both neighbours put $1/(1-q)$ on the complement, zero otherwise. All three means equal one. The centre product is $1/q$ and each side product vanishes. The average $1/(3q)$ falls below the bound. The marginals changed with time.
* With distinct channels, unequal side probabilities need a fresh cross-term estimate. Shifting one alternating channel relative to the other can change signed-lag products. If delay selection depends on the signal, even the common-intensity mixture formula can fail.

The periodic controls used 256 and 4096 samples with uniform time origin, nonlinear functions of earlier samples and explicit violations. The population tests reached the predicted bounds. At the sharp witness, finite noisy ratio estimates fell below $2/3$ in 505 and 504 of 1024 trials respectively. The simulation demonstrates finite-sample fluctuation. It supplies no estimate of the original experiment's noise distribution.

To convert this comparison into an apparatus exclusion would require the original two-channel data or equivalent calibration of the filters, clock offsets and jitter weights, noise cross-correlations and on/off estimation procedure with its sampling uncertainty. Preserve the [four scored microwave cases](../reflector/microwave.md) and their power-calibration alternatives separately.
