# Tests of the static radial exterior

[Findings](README.md) · [Proof and conventions](derivation.md) · [Forecast](protocol.md) · [Push receipt](forecast-push.json) · [Numerical record](evidence.json) · [Portable review](../../../simulator/lab/radial-review.json)

## Scope and sequence

The supplied review reproduced the existing static coefficients and extrema and proposed a rapidity interpretation, a minimum-area analysis, second-order bending and a dynamical challenge. We assessed these claims analytically before registering the new integrations. The [public registration](https://github.com/s0m3body-github/relative-infinity-project/commit/56b771c6282b5f0b65888a48917a6acabb99af20) precedes the numerical work. Earlier [exponential station](../../compact_binary/strong_fall/moving_shell/stress/derivation.md#a-finite-obstruction-to-joining-the-two-calculations), [support](../../compact_binary/strong_fall/support/derivation.md) and astronomical results were known. All new readings are synthetic. Alternative quadratures and different hosts provide numerical checks within one project. They provide no independent human review.

| Study ID | Runtime revision | Jobs including reduction | Result |
| --- | --- | ---: | --- |
| `283e8e0f870c411eb69f00bccabde616` | `504f2966` | 39 | [Receiver test error](first-attempt.json), reduction `c74a9d9bba294459bf917d927adc5544` retained as a gap |
| `1010328bd90846b5b775fd723f12b626` | `08848fef` | 39 | [Completed numerical tests](evidence.json), reduction `29a1191ded4742bfa40d1bc1ba326684`, no flags |
| `3b2312cb34fa4a97bfa57f5c8a0caf93` | `63cb06fc` | 11 | [Architecture review](../../../simulator/lab/radial-review.json), reduction `ec8cccb36340426da70bba281f1cbd0b`, historical report gap |

The first run put a receiver at $u_o=0.1$ for weak rays with $x=0.01,0.001$. Those rays cannot reach that radius. The exception was correct. The [amended test](test_exterior.py) requires its rejection and checks an outgoing receiver at $r_o=2b$. The numerical thresholds, original solar receivers and physical model stayed fixed. The second run saved all angular samples, so a separate verifier can reconstruct the fits. All eight new tests and six original exterior tests passed.

## Measurement protocol

* [Clocks and rulers](model.py) use constant weights in the published domain. [Station placement](stations.py) integrates $fh$ with 32 and 64 Gauss–Legendre nodes and inverts this distance by a bracketed root search. Only the three circumferences enter the contrast. The coordinates and lapse are diagnostics. The [standard-library verifier](../../../simulator/lab/radial.py) repeats the distance integral at the returned coordinates with Simpson quadrature, or uses exact coordinate differences when $fh=1$. The maximum discrepancy across 144 triples was $6.08\times10^{-14}$ or less. This is a numerical comparison. The strict signs are analytic. For example, the weak 1023 to one harmonic case at step 1/64 gives about $1.79\times10^{-13}$, below the registered $2\times10^{-11}$ refinement tolerance.
* The two entries in `errors` are the extrema for the tighter and looser station errors at the central test. Monotonicity on this interval permits independent end choices. The [family certificate](derivation.md#measurement-uncertainty-across-the-whole-reciprocal-family) instead uses rational arithmetic and a derivative bound. All sampled harmonic intervals include zero even at the tighter setting.
* [Supported bodies](material.py) rebuild complete stationary work from layer energies and field terms. `single` and `double` are signed $W-q$. The three `reconstructed_mass` values are $m/q$ at $u=0.2,0.6,1$ after **replacing** the ruler by the unique zero-focusing candidate. They test an additional vacuum condition. For the exponential clock these are 0.997090, 0.980263 and 0.958907. The one-transfer control stays at unity.
* [Light paths](rays.py) invert $y=u f/h$ on the outer branch, integrate in $\phi$ with $y=x\sin\phi$, and keep the conserved impact parameter fixed. The two rows of `angles` are 64 and 128 nodes at $x=2^{-7},\ldots,2^{-14}$. Fit $(\alpha-4x)/x^2$ on the first and last seven samples of each row. The constant and slope determine the quadratic and cubic coefficients. Independent Lagrange interpolation checks the matrix solutions. The largest absolute deviations from the analytic transfer coefficients were below $7.57\times10^{-10}$ and $9.72\times10^{-6}$ respectively. The two-check control lies outside these formulas.
* `ricci` is $q^2 R_{\mu\nu}k^\mu k^\nu$ at unit conserved energy. `travel` uses $q=E=1$ and starts at $u=1$. It integrates both time and affine distance in the logarithm of coordinate distance from $r=1/2$. This is a separate mathematical approach to the boundary, with no material cutoff. For a single reciprocal transfer at $u=1.999$, distant time is 4011.70, affine distance 0.499750 and the radial projection about $-6.39\times10^7$. The genuine 1023 to one split still has limiting lapse 0.00048757 at $u=2$. Large finite delays alone cannot diagnose the endpoint.
* The purely absorbing cuts at $u_s=0.3,1.3$ change the one-stage reciprocal capture threshold from $6.10150q$ to $5.54508q$. The harmonic counterpart changes from $5.96422q$ to $5.19615q$. No surface brightness was calculated.

## What a 0.73 microarcsecond difference means

The table gives one reciprocal transfer minus one harmonic transfer. For each independent fractional impact error the signed interval gap is the lower reciprocal angle minus the upper harmonic angle in microarcseconds. Other uncertainties are zero by construction. A negative gap means overlap.

| Receiver | Central difference | Gap at $10^{-8}$ | Gap at $10^{-6}$ |
| --- | ---: | ---: | ---: |
| Infinity | +0.729825 | +0.694800 | −2.772601 |
| 1 au | +0.729825 | +0.694800 | −2.772620 |

Here $GM_\odot=1.3271244\times10^{20}$ SI, $c=299792458$ m/s, $b=695700000$ m and the finite receiver radius is 149597870700 m. [Nominal constants](https://arxiv.org/abs/1510.07674). These two impact settings are sensitivity controls. Real errors can be correlated. The data do not establish that either setting is achievable. A limb observation needs an exterior path, source and receiver geometry, material opacity and an instrument model.

## Historical and adverse evidence

[Direct replay](evidence.json) checked all twelve old extrema against a 60-digit minimizer, both image priors, the 22 alternate reductions and the two-check Mercury failure. It rescored 593 early and 220 later ranges with the original 13 station groups. The old linear clock still misses the reserved ranges with RMS 8515.97 m against 1.98538 m for the smooth and conventional controls. The minimum linear-clock bound over the 13 affine drifts is 206.49 m. Here affine drift refers to a linear station error in time, unrelated to affine null distance. There was no new ephemeris or S2 fit.

Three additional [support replays](support-replays.json) ran at `08848fef`. They covered eight support tests, 69 related tests, four link tests, four prior solar tests and the original measurement panels. They retain the scalar lunar inertia, reciprocal pulsar fall, original Sgr A* interval and old Mercury failures. The five solar eclipse deflections use their own uncertainties and carry no new precision claim.

The lab ran 1,052 simulator and 61 domain tests, including the 14 exterior tests. The 261-case replays kept every original verdict in both preparations. Three floating-point case hashes per preparation differ from the binding baseline. Both entire reports exactly match the [earlier assumption review](../../../simulator/lab/assumption-review.json). The [arithmetic audit](../../../simulator/lab/arithmetic.md) reproduces these variants by changing the evaluation of inverse hyperbolic sine. The final review retains its gap.

## Reproduction

For an external reviewer from the project root, Python 3.12 alone suffices for the first two commands. The last two also require NumPy and SciPy. They run the domain tests and recalculate every trial in memory, respectively. The last command prints the cross-model checks. Project infrastructure uses the [scheduled study](../../../rip_queue/studies/radial-exterior.json) and [architecture review](../../../rip_queue/studies/architecture-review.json).

~~~sh
python3 -S -m simulator.lab verify radial-exterior.v1
python3 -S -m simulator.lab intervene radial-inverse.v3 --replace-with radial-harmonic.v3
python3 -m unittest gravity.orbits.radial.test_exterior repo.publication.clock_case.test_case
python3 - <<'PY'
from gravity.orbits.radial.study import PARTS, evaluate, review
rows = {k: evaluate(k) for k in PARTS}
result = review(rows)
print(result)
if result["flags"] or any(row["flags"] for row in rows.values()):
    raise SystemExit(1)
PY
~~~

The portable check validates digests and performs independent calculations on the saved readings. It does not regenerate the trajectories. The signed decisions and raw numerical comparisons have different acceptance criteria.
