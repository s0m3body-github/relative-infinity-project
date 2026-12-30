# How many complete trials would detect the effect?

**At 92% visibility and 99% independent efficiency the flag test needs 30,000 trials on our grid for one layout.** The [rate comparison](rate.md) works through the four-node preparation time and the [rectangle](rectangle.md) covers the possible boost directions using two assignments. The 30 million case below illustrates how the cost grows near the threshold.

[Loss theorem and definitions](loss.md) · [Trial design](readout.py) · [29 forecasts](readout.json) · [Tests](test_readout.py)

**Count heralded preparations and characterize their errors together.** See the [two timing assignments and link diagnostic](network-note.md). The relevant efficiency is per prepared trial. A high fidelity calculated only after detecting all four photons does not supply that efficiency. For example, [Zhang et al.](https://arxiv.org/pdf/1610.00232#page=3) select fourfold coincidences. Their fidelity cannot be substituted for white-noise visibility or for the probability of successful delivery.

## A target for a less efficient detector

Suppose only B has losses. The [setting guess](loss.md#a-completion-that-meets-the-bound) prevents any test of these two triples from succeeding at $b\le1/2$. For the ordinary cluster the threshold is $1/\sqrt2$. A different source can approach the half limit arbitrarily closely.

Use the two logical states on ACD

$$
|0_L\rangle=|0\rangle_A|\Phi^+\rangle_{CD},\quad
|1_L\rangle=|1\rangle_A|\Phi^-\rangle_{CD},\qquad
|\Phi^\pm\rangle=(|00\rangle\pm|11\rangle)/\sqrt2.
$$

Prepare $\cos\theta|0\rangle_B|0_L\rangle+\sin\theta|1\rangle_B|1_L\rangle$. At A, C and D measure $(Z,X)$. Both $C_0D_0$ and $A_0 C_1 D_1$ equal +1 on the code. The operators $A_0$ and $A_1D_0$ act as logical Z and X. At B use $\cos\phi Z\pm\sin\phi X$ with $\tan\phi=\sin 2\theta$, reporting +1 on a miss. With $u=\cos2\theta$, the six-term score is

$$
T=4+2[b\sqrt{2-u^2}+(1-b)u].
$$

For $b\ge1/2$ differentiation gives $u=\sqrt2(1-b)/\sqrt{b^2+(1-b)^2}$ and $T=4+2\sqrt{1+(2b-1)^2}$. Every $b>1/2$ works with a pure source and three perfect stations. At $b=1/2$ the state becomes a product across B and the rest. The gain just above that point is quadratic, making the limit costly to demonstrate. White noise reduces even the advantage from the default at B since the early sign is then uncorrelated.

This uses [tilted CHSH](https://arxiv.org/pdf/1504.06960#page=2) inside the four-site test. The asymmetric half threshold has [two-party precedents](https://arxiv.org/abs/quant-ph/0701191). No optimality claim for several imperfect stations follows. With two comparably inefficient late detectors the setting guess already rules out efficiencies at or below 75% each for independent erasure of any no-signalling target in this protocol.

## Convert the witness into a win

Use [the transfer table](loss.md#why-the-flags-matter). Select $y,z$ uniformly. Independently draw one of three branches with probabilities $2/5,2/5,1/5$. Take C as the penalty station throughout. Skip the unused late measurement. Record every outcome, including misses. A separate fair coin resolves half wins.

| Branch | Triple and early inputs | Conditional win probability |
|---|---|---|
| 1 | ABD at $(1-z,z)$ | $(1+GX)/2$ |
| 2 | ACD at $(1-z,z)$ | $1+[G(Y-1)-F]/2$ |
| 3 | ACD at 11 | $1-F-G/2$ |

Each expression takes values zero, one half or one. Averaging gives $4/5+W/20$. With operational no-signalling and conditional locality the cap is $4/5$. At the sharp standard target with $c\le b$ and positive bound the win probability is $4/5+2\delta_*/5$. For the tilted design replace B misses by +1 before scoring. The alternative fair replacement game chooses only the first two branches equally and scores $(1+X)/2$ or $(1+Y)/2$. Its mean is $1/2+T/16$ and its cap is $7/8$.

For a **single prespecified configuration and test**, assume the same bound holds conditional on the previous history with fresh independent choices. Then the [binomial upper tail](tolerance.md#a-fixed-sample-test) controls false rejection even with memory. Assuming independent target trials, the table gives the first tested grid size reaching 80% power at one-sided 5% size. The grid uses $1,2,3,5,8$ times each power of ten from $10^2$ to $10^9$. These are sufficient sizes for these randomized scores. They are neither minimum sample sizes nor a license to stop early.

| Visibility | Efficiencies | Fair replacement | Keep flags | Tilt and keep C penalty |
|---|---|---:|---:|---:|
| 90% | All 100% | 8,000 | 20,000 | 20,000 |
| 90% | All 99% | Below threshold | 30,000,000 | 30,000,000 |
| 95% | All 99% | 2,000 | 5,000 | 5,000 |
| 100% | All 95% | 3,000,000 | 80,000 | 80,000 |
| 100% | B 60%, others perfect | Below threshold | Below threshold | 300,000 |
| 100% | B 51%, others perfect | Below threshold | Below threshold | 3,000,000,000 |

At 90% visibility and 99% efficiency the flag test rejects at 24,003,605 wins out of 30 million, with size 4.9954% and power 86.98%. A common outage is different from independent misses. If only 1% of trials supply a perfect state and all others yield three misses, the flag game still has a positive excess. It reaches the power target at eight million attempted trials. Do not select trials after inspecting the clicks.

## Conditions before spending money

* Require an independently characterized source, measured conditional efficiencies, multipair and dark-count controls, and a definition of every trial before the setting choices. The [Excelitas family brochure](https://www.excelitas.com/assets/productcategory/document/single-photon-counting-modules-family-brochure.pdf) lists component efficiencies. Even a pair of 70% end-to-end late channels would fail the setting-guess check here. This screen does not exclude other architectures or give a complete price quotation.
* [Bancal et al., Appendix E](https://arxiv.org/pdf/1110.3795#page=10) explain the missing-setting protocol. Transferring measured marginals to the hypothetical isolated configuration requires independence from advance knowledge of which measurement will be skipped. Establish the possible orderings and collection points before interpreting a change in a triple as a usable signal. This table covers one orientation. The [joint design](rate.md#stay-off-the-threshold) compares the eight squares and the two role assignments. No hardware timing certification is claimed.
* A violation would challenge the joint premises of that class of finite-speed models. It would leave instantaneous order, the origin of uncertainty and experience undecided. The [ordinary light bench](../../../../foundations/agency/through/photons/bench.md) can test a different claim about feedback. It supplies no cluster state.

~~~sh
python3 -m unittest repo.publication.diligence.papers.test_readout
python3 -m repo.publication.diligence.papers.readout
~~~
