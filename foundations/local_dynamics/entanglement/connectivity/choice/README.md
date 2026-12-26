# Which direction does each end of a shared pair use?

20 December 2026 · [Studies](jobs.json) · [Regression runs](pilots.json) · [Joint assessment](joins.json) · [Worker snapshot](node-status.csv)

Hajduch asks for physical records at both detectors. Suppose a source supplies the same list of m isotropic directions in dimension d before either analyzer is set. Each end can measure the signed projection onto its analyzer. It can keep the entry with the largest absolute projection. Does the observed correlation require both ends to use the same entry?

**Extension.** [Send the choice along a path with a deadline](../../../../../simulator/candidates/README.md#how-many-connections-are-needed) or [give the same choice to two receivers](coalition/README.md). A third detector makes the distinction between fair individual signs and a setting-independent joint record experimentally meaningful in the model.

## Physical assumptions

Use [Degorre, Laplante and Roland's choice method, Theorems 6 and 10](https://arxiv.org/pdf/quant-ph/0507120#page=5) as a known benchmark. See also [Toner and Bacon](https://arxiv.org/pdf/quant-ph/0304076). With d = 3 and m = 2 a single end selects the larger absolute projection. For either independent direction, its absolute projection x is uniform on [0,1]. Selection changes this density to 2x. If both detectors use that index, their sign correlation is cos θ before the singlet sign. Integrating sgn(a·u) sgn(b·u) with weight 2|a·u| gives the dot product by rotational symmetry. This reproduces the calibrated quadratic law for these measurements.

A single shared bit can say which of the two entries won. An ordinary message after the settings are chosen cannot account for the [spacelike Delft protocol](https://arxiv.org/abs/1508.05949). This calculation specifies the required access to the index. It supplies no causal implementation of that access. The direction space is an assumed internal space. Equality with three spatial dimensions and a derivation of the general quantum rule remain open.

## Predictions and controls

* [Angular response](kernel.py) integrates over absolute projections. Write x = sin t. Before selection its density in t is proportional to cos(t)^(d−2). With cumulative probability F(x), the maximum has relative density m F(x)^(m−1). Within a finite bin [a,b] in cumulative probability use (b^m−a^m)/(b−a), evaluating the polynomial form even when a and b round to the same value. Ties use the first candidate. The sign still uses the continuous projection. Compare 48 and 96 quadrature nodes and test the planar, isotropic and one-bin limits.
* [Event comparison](events.py) uses the identical list for both selector orders. Retain the fraction of changes in each record, the signed correlation change, and single-detector means. Also test independent maxima, a fixed first index, and joint selection by product and by minimum. Both joint rules use both analyzer settings. Independent decisions must satisfy the CHSH bound on each four-setting table. Eight independent blocks per dimension and list length provide sampling errors. These are simulation errors. Matching order averages leaves open whether the same individual events occur.
* [Partial selection](fraction.py) assigns a fixed probability q to coordinated selection. Otherwise both ends use the first direction. This tests that specific failure mode. Its probability is different from the probability of choosing the same index independently. Fit one q across the three [NIST series](https://arxiv.org/pdf/1612.01618#page=4), allowing one visibility per series. Train at N = 2 through 5 and retain signed predictions for N ≥ 6. Keep the full-series diagnostic separate. For each candidate, refit under the ordinary quadratic null with correlations ρ^|ΔN| for ρ = 0, 0.5 and 0.9. The 401-point scan reports a descriptive cost interval. Simulation tails are conditional on the noise model and unadjusted for the search across candidates.
* The [joint report](review.py) verifies the archived jobs and matched angles. Compare all candidates before interpreting a preference. An experimentally required visibility above one stays visible even when the prediction uses the endpoint.

## First completed result

The [144 angular calculations and their reduction](kernel-evidence.json) used revision `8688f2d`. With visibility from N = 2, the spherical two-direction rule passes all thirteen longer Be–Be plus points individually. The planar two-direction and spherical three-direction rules miss all thirteen. All three predict 240 Delft wins after calibration, against 237 observed. The spherical two-direction rule inherits the [N = 11 versus 14 joint visibility conflict](../README.md#nist-chained-ion-pairs). No single visibility covers that whole series at twice each plotted error. The simulated event and partial-selection studies test separate questions.

## Combined assessment for Particle Love

The [combined result](review-evidence.json) is a diagnostic. The three studies finished all 145, 129 and 385 jobs, including their reductions. The public example follows two candidates in three dimensions. At 45° the two selector rules give mean products 0.707828 and 0.707730. The paired change is +0.000097 ± 0.000510 using one independent observation per pair. Of 2,097,152 simulated pairs, 43.39% change index and 28.56% change at least one sign (binomial SE 0.031 percentage points). The [estimator](sampling.py) uses the fraction with exactly one sign flip for the paired product difference. The frozen block errors of 0.000344 and 0.000115 remain in the archive. A [new 40-million-pair check](../../../../../repo/publication/drafts/particle-love/methods.md#the-paired-replay) finds 28.543% ± 0.007 percentage points. An observer cannot replay the identical hidden state twice. This comparison varies which detector selects, with no inference about the time order of spacelike events.

The first-candidate branch supplies a local weight of 1 − q. The [Elitzur–Popescu–Rohrlich local content](https://doi.org/10.1016/0375-9601(92)90952-I) maximizes that weight over all decompositions. [Chained Bell sums](https://arxiv.org/pdf/1612.01618#page=2) bound the maximum from above independently of this particular selection algorithm. Our fit constrains the specified mixture only.

The common q is one at each of the three full-data optima. The upper endpoint reproduces the standard quantum correlation by construction. The ranges within Δχ² of 3.841459 begin at 0.9875, 0.9825 and 0.9775. Minimum costs rise from 41.50 to 60.93 and 310.67 under the three covariance assumptions. The short-chain calibration at ρ = 0.9 selects 0.9875. The other short fits select one. The Be–Be plus N = 14 and N = 11 common-contrast incompatibility remains.

With all 33 readings and independent errors, changing the candidate space changes the inferred q. Two planar directions select 0.9000 at 26.22 extra cost units relative to the reference. Three directions in eight dimensions select 0.7775 at 24.71 extra units. No universal shared fraction follows. A successor needs a physical rule for the two records and a separate check of local setting independence at spacelike separation. The shared index is an input to this simulation.

## Collection

The order study also uses `8688f2d`, the transfer study uses `bfff52b`, and the comparison uses `f67f8a5`. The two independent pilot jobs passed 15 checks. The archived comparison SHA-256 is `9cc5bae0f875cc8bbdc0657ead6aa1cc5f4ef9d9e046b82330675f3c1b4e5641`. Run these status and retrieval commands at the project root.

```sh
python3 -S -m foundations.local_dynamics.entanglement.connectivity.choice.workers
python3 -S -m rip_queue.client status 0a603928945c4ed79186a692966a14a2
python3 -S -m rip_queue.client fetch 0a603928945c4ed79186a692966a14a2
```
