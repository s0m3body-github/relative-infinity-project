# Alternatives to a quadratic material clock

19 December 2026 · [Earlier action](../README.md) · [Laws](law.py) · [Survey and signed observations](survey.json) · [Range results](first-forecasts.json) · [Both studies](jobs.json) · [Automatic comparison](reduction.json)

**Corrected comparison.** [Seventeen of 21 actions](corrected.json) beat raw DE430 in all six Mercury settings. All pass both nominal lithium checks. Five of the 17 have a kinetic counterexample under the positive-inertia assumption. Twelve survive these screens. Survival is conditional on the supplied exterior, background trajectories and instrument model. It does not rank the remaining laws.

The original positive three-halves run used the same internal label `half` as a scan of half the leading additive acceleration. The 8,406.86 m result describes that scan. The [six replacements](repair.json) route the full action to the integrator and verify the actual force selection. The central fine RMS is **34.45 m**, compared with **35.72 m** for the negative sign. Preserve the three solar shapes, both integration steps, the signed station contrasts and the original erroneous assignment in the audit history. [Dispatch test](test_dispatch.py) · [Corrected force](../mercury.py)

The difference from the product prediction reaches 0.63 km/s in S2 spectra for either sign. The [paired follow-up](paired.json) uses the original bootstrap blocks, calibration alternatives and held-out sky and spectral measurements to estimate the tail scores for these two actions. The [joint reduction](fraction-review.json) compares them with the product and quadratic controls. This selection followed the nominal forecasts and is exploratory. [Collection commands](../../../../../../../foundations/local_dynamics/motion_phase/connected_pump/links/README.md#collection)

The 21 new alternatives share the same local slow-motion inertia and stationary rate. **These conditions alone do not ensure correct motion.** With the central solar shape and finer integration, the positive and negative $T^{5/4}$ alternatives give 279.88 and 289.86 m RMS over 220 reserved Mercury ranges. The [positive](third-fine.json) and [negative](negative-third-fine.json) $T^{4/3}$ runs give 74.48 and 83.53 m. All four miss the 40.79 m raw DE430 criterion. The matched DE421 product and quadratic results are 34.826 and 34.817 m. Differences between those two remain below the observed integration sensitivity.

These are separately calibrated forecasts, conditional on the [same external histories and optical assumptions](../README.md#mercury). The fractional powers have a finite quadratic kinetic term but admit nonanalytic higher speed dependence at rest. Each new trajectory uses its own action. The 21 alternatives all pass the two nominal [lithium comparisons](../../composition.md). The stellar study compares all 11 calibrations at two resolutions. A difference from the product forecast is descriptive. These 21 new S2 laws do not have individual bootstrap tail scores.

## Can S2 resolve the sign?

The [completed eleven-calibration comparison](full-results.json) finds the same decisions for both signs, the product and the quadratic law. All four pass the primary and correlated calibrations and eight alternative frames. Restoring the flagged position makes all four miss the joint 0.05 criterion with the same tail fraction of 0.02196, even though the sky and spectrum tests pass separately. Keep that adverse calibration visible. These overlapping recalibrations give no reason to choose one of the four laws.

The [paired separation calculation](separation.py) took all 128 primary blocks and all 32 correlated blocks from the [pinned S2 study](paired.json), plus the product and quadratic reference summaries. The [results and input hashes](separation.json) cover 4,096 and 1,024 resamples respectively for each law, with no missing refits. Both signs pass both joint checks. The primary joint tails are 0.6223 for the positive power and 0.6237 for the negative power, product and quadratic controls. All four correlated tails are 0.6472. These are compatibility checks on overlapping observations.

The two signs differ by at most 0.922 km/s in the primary reserved spectra and 1.076 km/s with correlations. In the primary calibration the reported individual spectroscopic errors range from 13 to 63 km/s. The distance between the entire forecast vectors in the product forecast covariance is 0.01279 for the primary and 0.01090 for the correlated comparison. Using each alternative's own covariance gives nearly the same distances. They are descriptive and carry no model probabilities. The full eleven-calibration comparison remains a separate check, including the disputed position.

## Hypotheses frozen for the survey

Write $T=1-\sqrt{1-v^2/c^2}$ with $v$ measured locally, $z=1-T$, $g=1-f$ and $R=fz/D(f,T)$. The product sets $D=1$. The original quadratic law uses $D=1-gT^2$. Except for the last row use both signs $\sigma=\pm1$ with $D=1-\sigma g P(T)$. Also reverse the sign of the original quadratic term.

| Internal name | Choice | Physical question |
|---|---|---|
| quarter, third, half | $T^{5/4},T^{4/3},T^{3/2}$ | How early can a correction become significant as speed rises? |
| cubic | $T^3$ | Can the leading quadratic effect also vanish? |
| speed | $[T(2-T)]^2$ | What if the relevant local quantity is squared speed? |
| echo | $T^2(1-T)^2$ | Can the correction fade at both ends? |
| ring, bounded, rotating | $T^2/(1-T), T^2/(1+T), T^2/(1+T^2)$ | What survives a return with unchanged, reversed or quarter-turn phase? |
| power | $D=f^{\sigma T^2}$ | What if the modification composes across nested lapse ratios at fixed local speed? |

The last requirement is optional. Ordinary conversion factors already compose. We also tested composition of an anomalous term at a fixed velocity. No law was selected by fitting a coefficient to the withheld data.

## Kinetic constraints

An invertible velocity-to-momentum relation with positive differential inertia is a physical assumption. With $q=T(2-T)$, test the signs of $D$, $N=D+zD_T$ and $C=N(D-2qzD_T)+qz^2DD_{TT}$. These determine the signs of the clock denominator and the transverse and longitudinal kinetic coefficients. The [survey](survey.py) checks 13 lapse settings and 990 speeds per setting. It finds counterexamples for both signs of ring, both signs of power and the positive speed law. For example, at $f=0.3$, $T=0.105$ the last gives $C=-0.00395$. These are conditional mathematical exclusions. The grid cannot certify the other laws for the whole domain. The fields at these examples differ from those in the laboratory.

## One continuous result for a quarter turn

A return can move between local components without growing in magnitude. For the candidate tagged rotating with positive sign, let $X,Y$ be the two quadratures and $A$ the multiplier relative to the product. One possible recurrence is

$$
A_{n+1}=1+gT X_n,\qquad X_{n+1}=T(A_n-Y_n),\qquad Y_{n+1}=T X_n .
$$

At constant $f,T$ the two-step update gives $X_{n+2}=T-fT^2 X_n$. For $0<f\le1$, $0\le T<1$ this is a contraction, with a sign reversal on each pair of steps. The settled multiplier is $(1+T^2)/(1+fT^2)$. Even with changing inputs, starting at $(A,X,Y)=(1,0,0)$ gives $A_n=1+g_{n-1}Y_n$ for $n\ge1$, so $X_{n+1}=T_n(1-f_{n-1}Y_n)$. By induction $X,Y$ stay between zero and one. The orbit calculation uses the settled response only.

The kinetic signs also hold throughout that domain. Put $B=1+T^2$ and $E=1+fT^2$. Then $D=E/B$, $B^2 N=EB-2gzT\ge1/2$ and

$$
B^4 C=(EB-2gzT)(EB+4gqzT)-2gqz^2 E(1-3T^2)\ \ge\ fE/2>0,
$$

since $qz^2\le1/4$. The same steady response can be written directly without a loop. A static fit cannot tell these mechanisms apart. The [moving cloud study](../../../../../../../foundations/local_dynamics/motion_phase/connected_pump/README.md) tests transport under a closed sequence of contacts. It is an independent physical example and does not establish a connection between the cloud and the gravitational law.

## Verification and collection

The first survey job fc72d5fb4ecf4a1399374bb7699e4c23 failed an independent differentiation check. The real exponential discarded a complex velocity perturbation. The corrected calculation preserves it and passes all nine checks. The [11 earlier S2 calibrations](baseline.json) were recovered by allowing 32 units in the last place only in computed laser quantities. The largest observed difference was six. The inputs and pass decisions remain exact. The joint comparison was resubmitted with that recovered result. The failed summary IDs remain in the parent manifests.

[Collect the stellar and solar comparisons](../../../../../../../foundations/local_dynamics/motion_phase/connected_pump/README.md#collection), including failed numerical checks. Preserve the earlier linear and additive failures, station drift bounds, all calibration choices and every signed residual. See the [transfer code](forecast.py) and [combined report](review.py).
