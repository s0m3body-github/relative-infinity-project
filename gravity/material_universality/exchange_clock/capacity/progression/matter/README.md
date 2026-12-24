# Can the rule for counting ticks also move a planet?

[Twenty-one further actions](families/README.md) test which speed dependences are consistent with the range, clock and inertia constraints.

19 December 2026 · [Earlier clock comparison](../composition.md) · [Equations](action.py) · [Signed readings, pilots and checksums](first-results.json) · [Study revisions](studies.json) · [Automatic comparisons](comparison-runs.json)

**The leading effect is in the orbit.** In the [earlier S2 comparison](../composition.md) addition of inverse slowdowns and multiplication of clock rates both worked when the orbit followed the same supplied law. Here each clock supplies the material action as well. On 220 reserved Mercury ranges the additive action gives about **16.8 km RMS** against **34.8 m** for the product with the same DE421 background. A second alternative that preserves ordinary slow-motion inertia also gives about 34.8 m in the coarse run. The two good values are indistinguishable at this resolution.

## One additional physical assumption

A small stationary laboratory at radius $r$ advances by $f\,dt$. The speed it measures for a passing body is $c\sqrt q$, with $s=|\dot{\mathbf x}|^2/c^2$, $q=(h/f)^2s$, $u=GM/(rc^2)$, $f=(1-u/2)/(1+u/2)$ and $h=(1+u/2)^2$. These are the project's supplied alternating spherical exterior in isotropic coordinates. The distant time label has unit stationary rate at infinity. Work on the external static branch with $0\le q<1$.

Let $T=1-\sqrt{1-q}$. Assume that **the same accumulated progress** describes both emission and the action of free matter,

$$
S=-mc^2\int R\,dt,\qquad
R=\frac{f(1-T)}{1+(f-1)P(T)}.
$$

| Choice | $P(T)$ | Local inertial mass from the quadratic kinetic term |
|---|---|---|
| Product, also the geometric reference | $0$ | $m$ |
| Add inverse slowdowns | $T$ | $mf$ |
| Quadratic alternative | $T^2$ | $m$ |

The additive rate is exactly $1/(1/f+\gamma-1)$. In local seconds $L_{\rm local}=-mc^2R/f$. For $P(0)=0$ the inertial coefficient divided by $m$ is $1+(f-1)P'(0)$. Thus **requiring the ordinary local inertia at every potential selects $P'(0)=0$** within this family. It permits many higher terms. The quadratic response is the simplest such example with a unit coefficient. Its choice was motivated by the earlier inertia calculation. It has no new fitted constant. It violates exact independence of the moving-to-rest ratio from a shared gravitational factor at finite speed. Requiring that stronger principle for all local speeds selects the product.

This assumes that the same material action applies to a whole body and to its internal clock. A transition-specific law with separate matter dynamics is outside this test. The derivation supplies neither a microscopic energy exchange rule nor a quantum measurement theory.

### Deriving the trajectory

In [the action module](action.py) define $M=-2R_s$, the canonical momentum per unit mass and velocity. Energy divided by rest energy is $R+Ms$. With derivatives taken at fixed other variable in $(u,s)$, set

$$
F=-R_u/M,\quad H=M_u/M,\quad J=2M_s/M,\quad G=(H+JF)/(1+sJ).
$$

Differentiating $M\dot{\mathbf x}$ gives

$$
\ddot{\mathbf x}=\frac{GM_{\rm source}}{r^3}
\left[-F\mathbf x+G(\mathbf x\cdot\dot{\mathbf x})\dot{\mathbf x}/c^2\right].
$$

Here $GM_{\rm source}$ denotes the gravitational parameter, independent of the dimensionless drift coefficient $G$. [Independent differentiation tests](test_action.py) check the momentum and force including radial and tangential motion. The product reproduces the previous isotropic equation. A shared relabeling of events is still a consistency test.

For the Sun-relative velocity $\mathbf v$, the leading additive acceleration minus product is

$$
\Delta\mathbf a=\frac{\mu}{r^3 c^2}\left[
\left(\tfrac12 v^2-\frac{\mu}{r}\right)\mathbf x
-(\mathbf x\cdot\mathbf v)\mathbf v\right].
$$

This follows from the difference $-\mu v^2/(2rc^2)$ in Lagrangian per unit mass. The quadratic alternative starts one order later. These signs are tested against the exact acceleration.

## Mercury

[Park et al. (2017)](https://dspace.mit.edu/entities/publication/376acd74-0228-439d-ba96-2fef07d91acf) · [JPL reduced round-trip times](https://ssd.jpl.nasa.gov/dat/planets/messenger.txt) · [Station and orbit protocol](../../../../../../gravity/orbits/mercury/README.md) · [New transfer](mercury.py)

Fit only the first 593 passes to 1 January 2014, separately solving for six initial state components and one range offset per law. Predict the 220 later passes, retaining the 77 μs correction on the affected reception dates, station motion, both radio paths and signed predicted minus measured times scaled by $c/2$. JPL already supplied the spacecraft-to-centre correction. The typical 7 ns station calibration and 2 ns receiver noise are not the total orbit uncertainty.

Use DE421, which predates the orbital campaign and is installed on the shared workers. Retain the conventional many-body acceleration, solar spin and shape, station clocks and photon propagation. Replace only the isolated Sun contribution to Mercury's acceleration by adding the exact difference between the two spherical actions in the Sun frame. All external bodies, including Earth, follow their supplied histories. This is a conditional test of a material force term. A complete theory would have to move the other bodies and derive the observer clocks as well. The material difference beyond first post-Newtonian order is a sensitivity calculation on that conventional background.

The archived DE430 reference uses a different background including 343 asteroids. Its 1.99 m error and the earlier 8.52 km linear-clock failure remain separate. Keep the original improvement criterion against raw DE430 (40.794 m). Raw DE421 gives 242.34 m. The existing fitted DE421 reference gives 34.82 m. No claim of metre precision on DE421 follows.

| Central solar shape, coarse pilot | Signed mean, m | RMS, m |
|---|---:|---:|
| Product | −3.424 | 34.814 |
| Addition | −977.015 | 16,818.664 |
| Quadratic | −3.422 | 34.815 |

[Refined range predictions and test results](refinement.json) confirm the large discrepancy. With the nominal steps the RMS errors are 34.800, 16,818.686 and 34.794 m respectively. The few millimetres separating the product and quadratic RMS values are smaller than the changes under refinement. At the finer steps the central product and additive runs give 34.826 and 16,818.666 m.

| Solar quadrupole | Product, fine RMS (m) | Addition, fine RMS (m) |
|---|---:|---:|
| 2.12 × 10⁻⁷ | 34.689 | 16,819.564 |
| 2.18 × 10⁻⁷ | 34.826 | 16,818.666 |
| 2.24 × 10⁻⁷ | 34.945 | 16,817.789 |

The fine central calculation also gives a minimum additive station floor of 728.07 m and a maximum product floor of 25.29 m rounded upward. This excludes a repair using station offsets and steady drifts alone for the reported triplets. It still leaves the origin of the product residuals open.

The additive pilot fitted its own −2,134 m constant offset. The full two-leg result differs from the position linearization by at most 0.015 m. For each of the 13 original station pairs take its middle pass minus time interpolation between first and last. A constant or linear station error cancels. Half the absolute contrast bounds at least one remaining absolute error from below. Even the smallest such additive floor is 728 m. The largest product floor is 25.24 m. More complicated receiver errors are possible.

The 114 production trials use three solar quadrupole values, two resolutions, three material laws, the old linear control and fifteen signed strengths of the leading additive correction. The nominal and fine pairs of forcing spacing and integration limit are (0.25, 0.75) and (0.125, 0.375) days. The pilot used (0.5, 1.5). The amplitude grid is diagnostic. Selecting a strength by the reserved data would be a fit.

## A second calculation of the same mechanism

[Integrate between matched turning circumferences](turn.py) using conserved energy and angular momentum to initialize each law. Compare two tolerances and the [independent Schwarzschild series](../../../../../../gravity/orbits/finite_schwarzschild_orbit.py). This uses representative orbital elements, independently of the range residuals.

| Isolated central contribution | Mercury, arcseconds per century | S2, arcminutes per orbit |
|---|---:|---:|
| Product | 42.98058 | 12.16664 |
| Addition | 28.65372 | 8.11247 |
| Quadratic | 42.98059 | 12.16452 |

The product differs from the independent series by less than 0.000001 arcsecond per century at Mercury. The two tolerances differ by up to 0.0000022 there. The product and quadratic difference at Mercury is unresolved. The additive prediction is close to two thirds of the product. [Park et al., Table 3](https://fileserver-az.core.ac.uk/download/pdf/83235115.pdf#page=6) infer a solar gravitoelectric term of 42.9799 ± 0.0009 arcseconds per century from related ranging. The other contributions to the total advance are much larger. This inference reuses tracking data. The [GRAVITY orbital elements, Table E.1](https://www.aanda.org/articles/aa/pdf/2020/04/aa37813-20.pdf#page=13) supply the illustrative S2 turning radii. Neither illustration adds independent observations to the register.

## S2 and lithium

[Coupled orbit fits](stellar.py) · [Signed comparison](compare.py) · [Do et al. observations](https://authors.library.caltech.edu/records/sgk8r-c8d85) · [Lithium data](../../beam.md)

The [complete comparison](second-joint.json) gives the product and quadratic laws the same estimated joint tail in each of 11 calibrations. Their primary value is 0.624 and their [correlated value](second-correlated.json) is 0.647. With the flagged observation restored both give 0.022 and fail the 0.05 criterion. The additive action gives 0.565, 0.608 and 0.021 respectively. These are separate calibrations of overlapping data. Equality of sampled tails leaves the small difference in forecasts unresolved.

The original join stopped on unequal floating-point evaluations of the exponential correlation kernel. All measured coordinates, errors, diagonal variances and zero entries match exactly. The largest difference in nonzero off-diagonal entries was two last-bit steps. The new comparison rejects changes above eight steps there and changes of any size in the measured inputs. It reuses the original scored fits and intervals. [Regression tests](families/test_dispatch.py)

Use the same 40 early position pairs and 96 spectra to fit each material orbit and the six calibration coefficients. Keep the five later positions and 19 spectra for the primary test. Use the same light path with separate emission and reception conversions. Preserve the correlated model, the excluded September position restored in its own panel, and all eight alternative frames. Match the earlier seeds and covariance split, require complete refits and keep the original joint tail criterion of 0.05. Reuse the product and the clock-only addition from the original studies. The new orbit pilots tested two integration tolerances and conservation. They cannot score the held-out residuals without the simulated errors.

For the two lithium frequency comparisons the normalized laser product in the Earth-only test is $1/[1+(f-1)P(T)]$. The quadratic alternative gives +0.00000278 ppb at Heidelberg and +0.00242 ppb at Darmstadt. Both lie within one quoted error under the original nominal assumptions. They do not measure a change in gravitational potential.

## Collection

[All study IDs and revisions](studies.json) · [Early and final comparison IDs](comparison-runs.json) · [Dashboard](https://scheduler.invalid/#studies)

The first regression launch used a wrong checksum import. Its queued jobs were cancelled and the corrected study replaces it. All 968 simulator tests passed on the pinned private revision. The physical studies are independent of this diagnostic. Keep the original measured-case register separate. Its two replays each report 260 cases, 33 case-level candidate failures with a passing reference and 55 open priority targets including components and successor checks.

Run from the root to collect only completed results. The primary and correlated comparisons depend on their complete block sets. The joint comparison waits for the full S2 and Mercury fits, their precision tests and the two earlier stellar reductions.

```sh
path=gravity/material_universality/exchange_clock/capacity/progression/matter
python3 -S -m rip_queue.client studies
jq -r '.studies[].id' "$path/studies.json" | while read -r study; do
  python3 -S -m rip_queue.client studies "$study"
done
for id in $(jq -r '.studies[].score' "$path/studies.json") $(jq -r '.primary,.correlated,.joint' "$path/comparison-runs.json"); do
  python3 -S -m rip_queue.client status "$id" > "build/brain-compute/$id-status.json"
  if jq -e '.run.status=="completed"' "build/brain-compute/$id-status.json" >/dev/null; then
    python3 -S -m rip_queue.client fetch "$id"
  fi
done
```

Open the returned comparison, motion, precision, Mercury and regression evidence in `build/brain-compute/results`. Report unresolved fits, all frame sensitivities and the disputed point before changing any registered score. The ensemble shares historical measurements with the earlier studies.
