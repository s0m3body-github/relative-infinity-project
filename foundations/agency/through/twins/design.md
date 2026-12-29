# What could a finite experiment establish?

[Overview](README.md) · [Tagged intervention](records.md) · [Design contract](budget.md)

## Two measured spin experiments

Reprocess the raw event-ready records of [Hensen et al., first experiment](https://arxiv.org/abs/1508.05949) and [second experiment](https://arxiv.org/abs/1603.05705). The [established analysis](../../../local_dynamics/entanglement/README.md#delft-electron-spins) fixes the cuts, setting bias allowance, readout signs and herald convention. On a plus herald reverse the second setting for scoring. Keep the two campaigns separate. Use the nominal zero shift and 3,700 ns readout gate for inference. All 18 timing cases, trial identifiers, unequal cell sizes, raw marginals, and the original transfer residuals were replayed against the archive. [Tables and checks](twinwins.json)

| Campaign | Wins | Oriented score ± original SE | 5% ceiling rejected through | 2.5% through |
|---|---:|---:|---:|---:|
| First | 196/245 | 2.42250 ± 0.20383 | 2.02605 | 1.95462 |
| Second | 237/300 | 2.34643 ± 0.18416 | 1.98039 | 1.91558 |

Here a null hypothesis caps the uniform-input score by the same value $s$ at **every** trial given its preceding history. The win probability is then at most $1/2+s/8+3(\tau+\tau^2)$ with $\tau=1.08\times10^{-5}$ under the original setting model. Each conditional setting-pair probability differs from $1/4$ by at most $\tau+\tau^2$. The total positive difference is bounded by three such terms. Wins are stochastically dominated by the corresponding binomial count using successive uniform draws to couple each trial to its ceiling. This allows memory under the stated ceiling. The [inversion](wins.py) compares integer upper tails on a probability grid of width $10^{-9}$, rounds down, then deducts the bias allowance. The table rounds the score for display. The descriptive scores weight the setting cells differently from the trial count test.

For the first campaign considered alone the 5% test excludes a uniform local ceiling of two. At its limiting score the [no-signalling input bound](information.md) would be 0.0130272. This tests a common upper ceiling. Converting that value into a per-trial floor requires an additional homogeneous population assumption. With a 5% family budget split across both campaigns, neither clears two. The other timing gates are sensitivity checks. These experiments recorded spin readouts. They included no trial of the returning wires, no intervention tags and no measure of experience.

## A future experiment on the two paths

Count every launch. Fix separation and deadlines, independent uniform settings, fresh insulated tags, losses, default rules, scoring orientation, one target and one test size before recording. For the [coverage bound](records.md), $F(D)$ is either the concave conditional quantum envelope or the general $4D$. Allow a predictable untrusted fraction at most $\ell$ on average along every null history. Grant those trials score four and count zero guaranteed joint dependence. If the total mean predictable joint dependence is at most $D$, the score ceiling is
$$
U=4\ell+(1-\ell)F(\min(1,D/(1-\ell))).
$$
For $\ell=1$ use four. Concentrating the allowed dependence on clean trials and applying concavity gives this bound, which increases with the allowance for untrusted trials. A hidden copy of both tags is one reason to charge such a trial. The envelope grants even more power than that particular leak.

A win is equality of the parity of the two decoded first visits to $XY$. Its null mean ceiling is $p_0=1/2+U/8$. The planning alternative has independent trials, visibility $V$ and independent tag loss probability $l$ **per wire**. Replace each lost tag at the collector by a new fair bit. Hence $p_1=1/2+2\sqrt2\,V(1-l)^2/8$. Untrusted trials are a null allowance, not a model for ordinary loss under the alternative.

Choose the first $n=2^j$ with $1\le j\le40$ such that
$$
k=\lfloor n p_0+\sqrt{n\ln(20)/2}\rfloor+1
\ \le\ n p_1-\sqrt{n\ln(10)/2}.
$$
Reject at $k$ or more wins. Bounded Bernoulli increments around their predictable means have conditional exponential moment at most $\exp(t^2/8)$ by Hoeffding's lemma. Iterating and optimizing gives the two one-sided bounds 5% and 10% at this fixed size. The latter is the missed-detection bound under the alternative. The [planner](budget.py) also checks binomial power and the independent null boundary. The design is conservative. A larger run cannot resolve $p_1\le p_0$ with this statistic.

### Testing joint sensitivity above 90%

At unit visibility with the conditional quantum premises, the entries are sufficient launches with required wins in parentheses.

| Maximum untrusted fraction | Perfect tag records | 1% loss per tag |
|---|---:|---:|
| 0 | 16,384 (13,802) | 32,768 (27,513) |
| 0.1% | 16,384 (13,808) | 32,768 (27,524) |
| 1% | 32,768 (27,628) | 65,536 (55,127) |
| 5% | 1,048,576 (893,089) | No separation |

Under the general bound even the ideal score only forces $D\ge1/\sqrt2$. It cannot establish 90%. With zero loss and no untrusted trials the 70% designs take 524,288 launches under the general bound or 2,048 under the conditional quantum one. These are sample sizes for different claims about the apparatus.

[All 1,024 prospective designs](twinbudget.json) include 549 with no separation. Linear optimization over response programs and an untrusted component agreed with the envelope within $4.45\times10^{-16}$. No tagged trials have been collected. The design cannot certify the insulation of its own tags.
