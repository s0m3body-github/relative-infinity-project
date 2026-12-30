# What the supplied checker could reproduce

[Unmodified checker](independent_checks.py) · [Returned text and versions](independent_checks.json) · [Four proofs awaiting human review](agency-proofs.md)

30 December 2026. The supplied review credits Claude with an implementation based on the equations at [public revision 0fe7672e](https://github.com/s0m3body-github/relative-infinity-project/tree/0fe7672efd4cdf04c753dde9dfd335fd79517408). It had access to the expected answers. We ran each part and inspected the numerical output. The code imports no project modules. Rerunning the same implementation checks reproducibility. The four human derivations remain outstanding.

| Part | Reproduced | Limit of the check |
|---|---|---|
| [Clocks](../../../../cosmology/emergent/clock_review.md) | Second slopes 0.262432, 0.263975, 0.265077. Extrapolation and formula both 0.265960. | Three frequencies. Two fitted temporal coefficients differ in the last displayed decimal. No check of the bounded inverse or implicit function proof. |
| [Signs](../../../../cosmology/emergent/clock_signs.md) | Seven symbolic identities. Both inequalities held on 4,001 angles. | The grid starts above zero. The [analytic estimate](../../../../cosmology/emergent/clock_signs.md#2-the-spatial-numerator) now gives the missing reason for the lower bound. |
| [One bit](../../../../foundations/agency/through/keeper/memory.md) | Exactly half the first gain in 40 of 40 rational cases. | Selection required a gain by hint 12. All 40 first gains occurred at hints 3–5. The separate boundary check used four noise levels at hints 2, 6 and 12. |
| [Reversal](../../../../foundations/agency/echo.md) | 3,000 devices, maximum formula error $9\times10^{-16}$. Both endpoints attained. | One fixed forward action, each device using its own inverse. |
| [Photons](../../../../foundations/agency/through/photons/bound.md) | All 65,536 rules for each of five pairs of means, two costs, largest discrepancy $6\times10^{-15}$. | Counts 0–3 renormalized per channel, 200 contrasts ending at 99.9% of the maximum. No infinite tails. |
| [Particle Love](../../drafts/particle-love/methods.md#the-paired-replay) | Quadrature at 45° gave 28.539% changed records and 13.679% changed products. | Counterfactual model histories. No experimental counts or certified quadrature error. |
| [Three minima](bancal.md) | Cluster, printed Bancal and Pauli examples gave 10.3553, 1.2587 and 9.1749 percentage points. | Numerical linear programs. The [attaining distributions](cluster.md) address exactness. |

**The eighth comparison was a search.** The checker kept 30 of 4,000 graph arrangements, added three known examples, perturbed these 2,400 times and climbed from 766 starts with positive estimated signal. Of these, 746 reached within $10^{-6}$ of the proposed ceiling. None exceeded it by more than $10^{-9}$. The tolerances are in probability units. The supplied search also returns zero if neither solver returns an objective. It does not report how often that fallback ran. The counts cannot bound the probability of a counterexample. The [universal upper bound](ceiling.md) remains 12.1321 percentage points rounded upwards. The [finite-accuracy question](tolerance.md) can be settled for the cluster without settling that conjecture.

## Replay

In an environment with Python 3.12, NumPy 1.26.4, SciPy 1.16.3, SymPy 1.14.0 and mpmath 1.3.0, run from the root.

~~~sh
python3 repo/publication/diligence/papers/independent_checks.py
~~~

Append one or more part names listed in the script for a shorter check. Compare each printed value with the log, ignoring elapsed time. The script can exit normally with a failed identity. Numerical tie breaking can also change the search path.
