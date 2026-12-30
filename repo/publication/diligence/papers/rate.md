# How fast must a four-station source be?

[Trial score](readout.md) · [Two assignments](rectangle.md) · [Model](rate.py) · [Tests](test_rate.py) · [Computed rates and powers](rate.json)

**A one-year run needs 6.85 usable four-station preparations per hour at the target quality.** At 92% global cluster visibility and 99% independent efficiency the [two assignments](rectangle.md) take 30,000 trials each on the tested grid. Even granting perfect storage and preparation yield, a parallel star with the Delft pair rate on each link takes about **11.3 years** for both assignments on one network. None of the cited platforms demonstrates the joint rate, error and separation requirements. The [short technical note](network-note.md) spells out what to measure.

A usable herald announces a suitable preparation **before** the settings. Count every scheduled trial after that announcement, including missed detections and wrong signs. A source must deliver enough trials, enough correlation *on those same trials*, and the required separation. Optimizing each figure on a different run gives no feasibility certificate.

## What has been measured?

| Experiment | Published observation | What it supplies here |
|---|---|---|
| [Event-ready photons, pp. 5–6](https://arxiv.org/pdf/2511.08951#page=6) | $82.8\pm3.4\%$ estimated pair availability after a herald at effective 15 dB loss. The estimate divides out final detection efficiencies of 61.1% and 62.8%. | A pair-source benchmark. Substituting 82% for every detector would change the meaning of that number. |
| [Delft electron spins, pp. 4–6](https://arxiv.org/pdf/1508.05949#page=4) | 245 Bell trials in 220 hours at 1.3 km. Estimated pair fidelity $0.92\pm0.03$. Readout fidelities $97.1\pm0.2\%$ and $96.3\pm0.3\%$. | A two-node rate for a conditional calculation. Every trial can yield a sign while some signs are wrong. |
| [Three-node diamond network, p. 5](https://arxiv.org/pdf/2102.04471#page=5) | About one heralded GHZ state per 90 seconds under the stated herald selection. | Demonstrates storing and combining two links. A different state, layout and number of nodes. |
| [Metropolitan link, Fig. 4](https://arxiv.org/pdf/2404.03723#page=6) | At the chosen 15 ns window the heralded pair rate was $0.022\,\mathrm{s}^{-1}$ with reported fidelity $0.534(15)$. | A faster pair source can miss the correlation target. |

**Try the reviewer's 82% anyway.** With a pure standard cluster, even perfect early stations and two 82% late stations give zero [forced-signal floor](loss.md). The [tilted score](readout.md) reaches only 0.78273 against a cap of 0.8. With all four at 82% it reaches 0.73997. Yet with **only B at 82%** and the other three at 99% the ordinary floor is 2.6101 percentage points. The placement of losses matters. These calculations cover the specified designs. The general setting-guess obstruction for two equally efficient late stations extends to 75% each.

## What would three links buy?

In one possible star network, the hub prepares a local cluster and teleports three qubits along independent Bell links. Give it three parallel ports. Assume exponential link waits of common rate $\lambda$ per hour, immediate restart, perfect storage until a cutoff $L$ hours after the first success, and no delays before the next cycle. Discard an expired set before any setting choice. Let $y$ be the independent probability of completing preparation once all three are present.

Put $p=1-e^{-\lambda L}$. The first arrival takes $1/(3\lambda)$ hours on average. The two remaining arrivals both occur in time with probability $p^2$. The mean additional wait is the integral of $2e^{-\lambda t}-e^{-2\lambda t}$ from zero to $L$. Dividing expected successes by expected cycle time gives

$$
R_4=\frac{y\lambda p^2}{1/3+p+p^2/2}.
$$

With unlimited storage this is $6y\lambda/11$. With very short storage it approaches $3y\lambda^3 L^2$. The memory lifetime changes which rate law applies.

| Allowed wait | Four-node trials/hour if each link runs at 245/220 per hour | Required per-link rate/hour for 30,000 trials in one year |
|---|---:|---:|
| 1 second | 0.000000319 | 269.18 |
| 1 minute | 0.001070 | 23.34 |
| 1 hour | 0.40825 | 6.29 |
| Unlimited | 0.60744 | 6.28 |

These are optimistic examples with $y=1$. The last row still takes about 2,058 days for **one** 30,000-trial series at that link speed. The 6.28/hour per link in the table applies to one series. Running both in the same year with unlimited storage doubles that requirement to about 12.56/hour per link. Rates for unequal paths, dead time, decay during storage, swaps, feed-forward, alignment and duty cycle need measurements. The Delft data do not establish three independent links at the rectangle’s separations.

## Equal fidelity can give opposite answers

Assume independent Bell-diagonal link errors, ideal teleportation with its corrections completed before settings, and equal erasure probability $1-e$ independent of signs at each station. A Pauli fault on an arm shrinks its X and Z expectations by factors $x_i=2(F+p_X)-1$ and $z_i=2(F+p_Z)-1$, where $F$ is the probability of no fault. Use factors one at the hub. An independent symmetric sign error of probability $1-f$ multiplies both factors by $2f-1$. Direct substitution into the [six cluster terms](cluster.md) gives

$$
T=\sqrt2(z_A z_B+x_A x_B z_D)+2(z_C z_D+z_A x_C x_D),
\qquad
P(\mathrm{win})=\tfrac45+\frac{e^2(eT-6-8(1-e))}{20}.
$$

The formula uses **this** Pauli model. Link fidelity $F$, global white-noise visibility, sign reliability $f$ and efficiency $e$ are four different quantities. Under unequal arm errors we use the witness without claiming the minimum over completions.

Keep C at the hub. Give each other link $F=0.92$ and take perfect readout and detection. Uniformly splitting the remaining 8% among X, Y and Z gives $T=5.51958$. Putting the same error probability entirely on Z on every arm gives **$T=6.09208$**, above six. For fixed fidelities the score is affine in each link’s fault mixture separately, so a maximum and minimum occur at pure fault axes. Direct operations on state amplitudes verified the formula at all 108 corners over four hubs to within $1.8\times10^{-15}$. The example is a sensitivity test. It assigns no such error pattern to Delft.

For isotropic faults the most favorable of the four hubs is D, with critical equal link fidelity 94.503% for perfect detection or 95.466% at 99% efficiency and perfect sign fidelity. Independently, even a perfect cluster with symmetric 97.1% sign fidelity at all four stations gives $T=5.88358$. More hours cannot repair a score below threshold. A useful next measurement would record the X and Z correlations against the **age of each link at the herald** and retain uncorrected readout errors.

## Stay off the threshold

Hold all four efficiencies at 99%. The table uses global white-noise visibility of the prepared cluster. The signal is the minimum discrepancy forced on competing conditional-local models matching the two triples. Quantum mechanics itself predicts no signal.

| Visibility | Forced signal in percentage points | One assignment | [Two assignments](rectangle.json) | Eight rotated squares |
|---|---:|---:|---:|---:|
| 92% | 1.7070 | 30,000 | 60,000 | 400,000 |
| 95% | 4.1916 | 5,000 | 10,000 | 64,000 |
| 91% | 0.8788 | 80,000 | 400,000 | 1,600,000 |
| 90% | 0.0506 | 30,000,000 | 100,000,000 | 640,000,000 |

These are sufficient totals on the [existing grid](readout.md#convert-the-witness-into-a-win), at one-sided size 5% and target power 80%. For $m$ assignments test **all** and require every one to reject. If one covered assignment obeys the conditional null, the entire rejection event has probability at most 5%. For independent target trials within each assignment require miss probability at most $0.2/m$ in each. The union bound covers arbitrary dependence between assignments. Do not select the best assignment after observing trials.

At 90% visibility the [efficiency threshold](loss.md) is about 98.971%. Moving from 90% to 91% visibility cuts the single-series grid count by a factor of 375. The 30 million case is a warning about proximity to the boundary. All projections still require free settings, the skipped-marginal assumptions, stable timing and a common calibrated target. They concern influences in a restricted model of distant measurements. They cannot establish subjective experience.

~~~sh
python3 -m unittest repo.publication.diligence.papers.test_rate
python3 -m repo.publication.diligence.papers.rate
~~~
