# Same clock, different fall

21 December 2026 · [Frozen tests](protocol.md) · [Derivation](derivation.md) · [All 15 results](results-20261221.json) · [Machine assignments](node-results.csv) · [Reproduction](runs.md)

**A clock law alone does not determine how a star falls in this model.** We held the 64-stage clock fixed. When internal support uses the pair count once, every one of the 53 eligible fluid preparations lies inside all three published pulsar bounds. When support uses it at each of the 64 stages, every matched preparation misses at least one bound. This split survives all three assumptions about the companion. The two versions have nearly the same predicted shadow size.

## What changed inside the body

For load $u$, define $x=u/(2n)$. The clock factor is $f=[(1-x)/(1+x)]^n$. The tension factor $T=(1-x^2)^k$ determines the spatial scale $T/f$ in this construction. The two solutions above use the same $n=64$, the same material law and central log enthalpy in each pair, and different $k$ values of 1 and 64. Each star readjusts to its own equilibrium. The matching does not impose identical final masses or radii.

With whole-energy inertia the departure from universal fall is controlled by

$$
W/q-1=(2kJ-M)/(4n^2).
$$

Here $J$ weights the supporting stress by local load and $M$ averages squared load over active mass. A single supported shell with $k=1$ has $2J=M$. Layers in a pressure-supported star sample different loads. That cancellation can disappear even when an isolated shell and all exterior clock readings look right. The sign of $q/W-1$ gives faster or slower fall relative to a dilute body.

## What the measurements constrain

| Clock and support | Signed fall range, ppm, dilute companion | Inside all timing bounds, tighter caps | Shadow shift from Schwarzschild | Nominal 68% intervals containing it |
| --- | ---: | ---: | ---: | --- |
| One stage, one support factor | −1777.11 to −6.403 | 0/53 | 0% | VLTI and Keck |
| 64 stages, one factor | −0.4143 to −0.00156 | 53/53 | +4.6257% | Keck |
| 64 stages, 64 factors | −713.17 to −2.049 | 0/53 | +4.5249% | Keck |
| 64 stages, fixed tension | +0.0309 to +10.886 | 29/53 | +4.6272% | Keck |
| Continuous limit, reciprocal ruler | 0 | 53/53 | +4.6267% | Keck |

The entries count simulated stellar preparations across three pressure laws, screened for numerical agreement and a necessary spin condition. They do not measure a frequency in a population. The reported signed range assumes a dilute companion. The timing decisions instead propagate the full companion interval and numerical disagreement. The [PSR J0337+1715 reductions](../limits.csv) give 95% magnitude limits of 2.60, 2.29 and 1.46 ppm. The last two use the same timing campaign with different nuisance models. The same stellar preparation must survive each reduction. For the one-stage case the largest solver difference on the eligible grid is 0.000263 ppm or less.

**None of the 15 choices satisfies the two nominal image intervals and all timing bounds** under either tighter companion cap ($10^{-4}$ or $10^{-3}$). Only the one-stage paired support reproduces the Schwarzschild exterior and lies in both intervals. For that rule the widest filled-core assumption leaves 13 ambiguous and 40 outside, with zero unambiguous matches. Preserve the ambiguity. The two image intervals use different calibrations of the same Sgr A* image. A miss at 68% is modest tension. The [24 related image reductions](../../../../repo/publication/clock_case/protocol.md) and their different calibrations must accompany the nominal result.

Every rule gives the same S2 primary joint tail to the displayed precision (0.5754). Restoring the flagged position gives 0.0259. The orbit test uses shared reference uncertainties. Mercury retains the earlier tracking failure and station checks. This batch compared the weak coefficient without making a new spacecraft forecast.

## A separate test of a local mechanism

Of 192 [transport settings](links.md), five required an impossible probability. All 41 feasible settings refreshed independently at every step reproduce the required mean signal speed at the tested critical load. In every feasible setting with retained state the forward speed disagrees with that requirement. No numerical flags arose in the two first-passage calculations and simulated checks. In the six-neighbour, single-stage example, retaining link state half the time takes 3.26152 mean steps forward and 2.78461 back. Both the fresh and half-retained examples predict the same leading solar bend. A contact just used is preferentially available on return. This is a conditional sampling effect in the simulated environment. The solar measurement cannot establish that persistence occurs.

## Next discriminating calculation

Derive the stress response from a closed material model and compute its inertia under slow translation, including the field and the pressure support. Test first on the one-shell cancellation and the opposite signs for two supports of the same mass profile. Constrain the stellar and companion structures independently of fall. Repeat the three timing cuts before inferring any preference from the image. A revised persistent transport law must reproduce the speed of the same equilibrated ruler before borrowing its ray predictions. These are retrospective restrictions on the tested implementations. No registered discrepancy has been removed.
