# The setting stream can look perfect and still matter to the devices

[Study](README.md) · [Retrospective protocol](delft-plan.md) · [Source measurements](../../local_dynamics/entanglement/README.md#delft-electron-spins) · [Calculation](delft.py) · [All results](delft.json)

Whether a question was written long ago and whether a device has information about that question are separate physical issues. A sealed, independently prepared uniform tape of measurement settings gives the same local Bell bound as fresh independent settings, provided past trials leak nothing about future settings. The following comparison keeps the **entire observable setting distribution** unchanged while relaxing independence from the device preparation.

[Comparison with Hall and Branciard and with Pope and Kay](../../../repo/publication/diligence/papers/literature.md#measurement-dependence) identifies the known one-trial case and the separate threshold question.

## What was measured

We replayed both event-ready electron-spin campaigns of [Hensen et al. (2015)](https://arxiv.org/abs/1508.05949) and [the second experiment](https://arxiv.org/abs/1603.05705) using the existing CSV records. Keep the primary gate and trials fixed. The second sample includes both heralds. Inputs $a,b$ are local binary settings, $x,y$ are outcomes in $\{-1,+1\}$, and the win criterion is $xy=(-1)^{a(b\oplus h)}$ for herald $h$. The first two numeric columns below are observations. The third uses the existing calibrated local ceiling $0.75+3(\tau+\tau^2)$ with $\tau=1.08\times10^{-5}$. The final column starts a separate calculation with ideal independent fair settings.

| Campaign | Wins | Oriented CHSH | Calibrated local upper tail | Ideal independent tail $p$ |
|---|---:|---:|---:|---:|
| First | 196/245 | 2.42250 | 0.03917464 | 0.03907767 |
| Second | 237/300 | 2.34643 | 0.06072764 | 0.06057461 |

All 18 windows, separate marginals, and second-campaign predictions from the original calibration are retained. The shifted windows provide sensitivity controls. We do not pool, pick the smallest tail or treat a tail as the probability of a theory. The original [selection and scoring code](../../local_dynamics/entanglement/bell.py) runs unchanged.

## Price of a dependence that affects one binary event

Fix $n$, threshold $k$, the herald conventions and the event $E=\{W\ge k\}$ before evaluating a rival. Ignore stopping and timing as channels and use every admitted trial. Let $Z$ be the whole list of $n$ setting pairs, uniformly distributed on $4^n$ strings. Let $L$ be all pre-existing device instructions and private coins. We allow any joint distribution of $(L,Z)$ with this marginal on $Z$. Answers may use their own current setting, $L$, and the joint past. They get no other information about future settings and cannot exchange current questions. This is a deliberately different model from the calibrated experimental null.

Write

$$
p=4^{-n}\sum_{j=k}^n {n\choose j}3^j.
$$

For $1\le k\le n$, the minimum $I(L;Z)$ for $P(E)\ge q$ is zero when $q\le p$. Otherwise it is exactly

$$
d_2(q\Vert p)=q\log_2(q/p)+(1-q)\log_2[(1-q)/(1-p)]
$$

with the zero term understood by continuity. Units are **bits of mutual information per whole run**.

**Lower bound.** Compare an admissible joint law $P$ with $P_L P_Z$, using the same response functions. In that product experiment, even conditional on the past and the device instructions, the two questions are fresh to the devices. Any local answer table wins at most three of four questions (the product of the four required signs is negative). Conditional win probability at most $3/4$ gives a binomial upper tail by induction on remaining trials. Thus $(P_L P_Z)(E)\le p$. Grouping the relative entropy into $E$ and its complement and applying the log-sum inequality gives at least $d_2(q\Vert p)$ by monotonicity on the specified side.

**Attainment.** Initially take a uniform independent list of losing question pairs, one per trial, for $L$. For either herald there is a deterministic local table losing exactly the nominated pair. For each fixed instruction list the fraction of question strings meeting the threshold is $p$. For each fixed question string the fraction of instruction lists doing so is also $p$. Reweight every pair of strings in $E$ by $q/p$ and every pair outside by $(1-q)/(1-p)$. Both full marginals remain unchanged. The win event now has probability $q$ and the density ratio is constant within each group, giving equality. For $q\le p$ leave the lists independent. This is a joint preparation, without reading the settings or choosing trials after the fact. It requires a supplier of the dependence. Independent shared sign flips can balance local outcome marginals without changing wins.

| Required chance of reaching this score or higher | First threshold | Second threshold |
|---|---:|---:|
| 5% | 0.00211149 bits | 0 bits |
| 50% | 1.36751 bits | 1.06765 bits |
| 100% | 4.67751 bits | 4.04514 bits |

An exhaustive check evaluates 549,920 pairs of short strings via actual local answer tables, both alternating herald schedules, every threshold through four trials and exact rational weights. For the long runs we use the proof and integer counts. A zero or small information cost does not imply small storage. The instruction list in this example alone uses $2n$ bits. No device is claimed to realize the joint preparation.

**Scope.** The threshold is chosen retrospectively from each record. This prices one event under an idealized alternative. It neither fits the distribution of all outcomes nor diagnoses any actual dependence at Delft. A different causal restriction on the source of correlations, a fixed list length budget, or the requirement to match the full correlations changes the optimization. Compare [Hall and Branciard on causal assumptions and mutual information](https://arxiv.org/abs/2007.11903) and [Pope and Kay on dependence across multiple trials](https://arxiv.org/abs/1304.4904). The entropy bound uses standard relative entropy and symmetry arguments. No priority claim is made.
