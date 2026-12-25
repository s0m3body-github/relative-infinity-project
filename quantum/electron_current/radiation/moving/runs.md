# Evidence for the moving clocks and photon tests

**Relative Infinity™ · 25 December 2026** · [Conclusions](README.md) · [Derivation](derivation.md) · [All directions](directions.md)

The tests use published data known in advance. The public forecasts precede each new calculation. The team knew the result of each earlier study when defining the next one. Martin Hajduch directs the scientific programme. OpenAI Codex contributed these model choices, derivations, numerical implementations, research runs and text. Different quadrature methods and separate algebraic bounds are internal checks. Independent scientific review remains open.

## Public order

| Protocol | Public GitHub revision | Push receipt, UTC | Question |
|---|---|---|---|
| [Flight](flight-protocol.md) | [b6b77e5](https://github.com/s0m3body-github/relative-infinity-project/commit/b6b77e53cae7918be90aeb3e8fb77e1eb21c2a2b) | [22:25:01](flight-push.json) | Do two rest-equivalent couplings give the same moving lifetime? |
| [Current](current-protocol.md) | [b4e8e83](https://github.com/s0m3body-github/relative-infinity-project/commit/b4e8e83f55e4cbeb691ddb630bba1cbd894dcafa) | [22:29:18](current-push.json) | Does improving real photon dispersion also remove the virtual logarithm? |
| [Ring](ring-protocol.md) | [9a76835](https://github.com/s0m3body-github/relative-infinity-project/commit/9a7683590c26dd90c9844935938091c8e1a4fa82) | [22:32:39](ring-push.json) | Can bismuth separate the couplings and open a high-energy branch? |
| [Speed limit](limit-protocol.md) | [3fd66da](https://github.com/s0m3body-github/relative-infinity-project/commit/3fd66da0bd5de3ed52046e1fb6bf70646fc5d4f9) | [22:38:13](limit-push.json) | Can a change to light alone meet both speed conditions? |
| [Shared law](shared-protocol.md) | [0552872](https://github.com/s0m3body-github/relative-infinity-project/commit/05528724183942acd489f93a5b6e8aaa0cd3fa29) | [22:40:56](shared-push.json) | Can matter follow the same dispersion while retaining the clock readings? |
| [Beam directions](directions-protocol.md) | [97f6654](https://github.com/s0m3body-github/relative-infinity-project/commit/97f6654e3baa3090a3cb1abca2db0e57301d91b0) | [22:45:39](directions-push.json) | Do the selected pitches cover all directions? |

## Decisions, failures and numerical limits

**Flight.** Two forms of the radial integral and two angular grids checked 88 settings. At polar order 12, 16 settings failed one or more accuracy tests. All passed at 24, 48 and 80. At 80 the maximum relative continuum error was $3.29\times10^{-14}$, the cross-method difference $4.08\times10^{-14}$ and the largest energy residual $1.34\times10^{-15}$ in gap units. Reversal changed the rate by at most $6.44\times10^{-15}$. The normalized first-order residual at Bohr spacing was at most 0.000268. For axial He⁺ at 0.6 there, using the translation label or the derivative symbol for recoil gives 0.80004216 or 0.80001352 in units of the unrecoiled width.

At unit pitch the H and He⁺ lifetimes were 1.59619394 ns and 99.694155 ps. Signed residuals against the [historical observations](../README.md) were −0.952, −0.381 and +1.962 quoted errors for hydrogen and −0.305 for helium. [T22/6B](../beam_test/README.md) remains outside the independently calibrated interval [0.192519, 0.227807]. The observed endpoint ratio was 0.209748, the moving calculation 0.229255, laboratory control 0.229162 and reference 0.229255. The nominal setting gives 0.215915 for the moving calculation. Fourteen earlier regression tests covered the radiation, helium and clock controls. Three supplied exterior potentials and three speeds checked the clock and opposite-frequency identities.

**Same difference, two observables.** The angular spread is the largest minus smallest rate at four beam directions in unrecoiled rest units. For He⁺ at speed 0.6 and Bohr spacing the change from $c=0$ to $1/6$ reduced it from $1.17129\times10^{-5}$ to $1.09336\times10^{-9}$. The last two ratios on halving spacing were 15.981 and 15.998 for the improved rule. The hydrogen spread at unit pitch was below the reporting threshold. Its printed floating-point value is not a detection.

| $c$ | Magnetic coefficient at $h=1$ | At $h=1/512$ | Finest logarithmic slope | Expected |
|---|---:|---:|---:|---:|
| 0 | 0.45417738 | 0.499999320 | −0.02083351 | $-1/48$ |
| 1/6 | 0.47109549 | 0.499999867 | −0.00000050 | 0 |
| 1/3 | 0.48655279 | 0.500000400 | +0.02083214 | $1/48$ |

The magnetic coefficient multiplies $\alpha/\pi$. The slope is the change in $(f-1/2)/h^2$ per unit of $\ln(1/h)$. At order 24 the two transverse integrals disagreed beyond tolerance in 27 of 30 comparisons. None failed at orders 48, 96 or 144. The maximum final quadrature or refinement difference was $1.08\times10^{-14}$. At transfer $10^{-4}$ the largest error against the separate forward limits was $8.51\times10^{-9}$. The electron alone would leave $+1/3$ in the continuum stress comparison. The photon contributes $-1/3$.

**Storage ring.** The [input record](bismuth.json) preserves the source and uncertainty choices. The two measured speeds in units of light speed were 0.709261 and 0.709254 under the cooler convention. The low-shell rate refinement was below $3.56\times10^{-14}$ and the maximum departure from the continuum frequency formula was $1.94\times10^{-10}$. The conventional and comoving residuals round to −0.267 and −0.646 combined errors. The laboratory-only control gives −127.37 and −32.83. Using the alternative lithium-like rest lifetime changes the comoving prediction to 117.526 ms. Reconstructing the rest scale from Eq. 10 with theoretical bound g factors gives 565.666 µs and 117.311 ms in the laboratory. These reuse the same measurements.

The nearest-difference critical pitch ranged from $2.1585\times10^{-5}$ to $2.5905\times10^{-5}$. Among 108 settings per excitation, 24 had an extra axial solution for each gap choice. A 256-direction search missed six ground-state examples, a 4,096-direction search missed none. The largest energy defect at the roots was $6.67\times10^{-16}$ in lattice units. The improved derivative fails the faster 0.8 test. Withhold an unconditional width claim wherever a hard channel has an unknown matrix element.

**Propagation.** The four maximum group speeds were 1, 1, 1.088662 and 1.288957. At unit pitch the counts of axial ground-state crossings across six speeds were 5, 4, 3 and 0. At $1/65536$ they were 4, 3, 3 and 0. The largest differenced velocity discrepancy was $1.35\times10^{-10}$. On halving $h|k|$ from 0.1 to 0.05, oblique orbital misalignment fell by factors 3.9994, 15.9933, 3.9912 and 15.9728. Axis and diagonal controls were zero within tolerance.

**Common dispersion.** For each law 65,536 momentum pairs included 37,851 that wrapped across the zone. On the convex control at mass 0.001 the collinear final-minus-initial energy was −0.0225073 in lattice units. The strict positive bound fails there. For motion, each mass and direction has its own feasibility, signed residual and control result. Keep infeasible velocities separate from measured misses. For the shared magnetic widths, the largest shell residual, angular refinement and soft-rate discrepancy were respectively $1.34\times10^{-15}$ gap units, $1.45\times10^{-15}$ relative and $3.27\times10^{-11}$ relative. At tiny pitches the lithium correction can round to zero. Use the inequalities for its sign.

**Directions.** Six rational bounds passed. For both velocity and energy vertices, the lifetime enclosures are [566.01478, 568.85064] µs and [116.31977, 116.90257] ms, rounded outward. The lithium soft shift is between −2 and 0 ppb. The 49,152 additional velocity inversions corroborate the [proof](directions.md).

## Scheduler records

The pins are for the research repository. The public result files include the input identifiers, source digests, raw numerical rows and audits. The job columns count Brain, D1 and D2 including the dependent reductions. Empty flags mean the registered checks ran as expected. Predicted failures are retained.

| Study and results | Study ID | Research pin | Jobs | Reduction |
|---|---|---|---|---|
| [flight](flight.py) · [data](emitter-flight.json) | `f5a8c1fb04414cf6aecf2c8f84b9de7c` | `a02afa261c185df196fc45967ab092890fb16278` | 16 / 49 / 29 | `4942ec93b9294a6984cd2b79a6a83a1a` |
| [current](current.py) · [data](emitter-current.json) | `919dc9503b37454abeb466c050f12e7a` | `e4637e3e7c73d941db19b5202b1844274ea1fc7f` | 8 / 40 / 37 | `6619bd4199234f1693cff5626a7a7a35` |
| [ring](ring.py) · [data](emitter-ring.json) | `bad7776c55d84b2ea1ffffd68965bbed` | `8f012219c4e5eb19d4e8a71a46a654ca7c6bd92e` | 24 / 69 / 42 | `8eb0d2afd3be4f1e9cee15e3ef794fc5` |
| [limit](limit.py) · [data](emitter-limit.json) | `a65d45d3007c4fa884e47817c6f9e3b0` | `387a8e89e3a7b7336b38b0932570f37485c3ad6c` | 9 / 25 / 24 | `ffa3675d5c3e4028ad37ec9b1ab55eff` |
| [shared](shared.py) · [data](emitter-shared.json) | `e62a1f491ae845bf9ece80528d23ef68` | `b3a365005ad332b2dd7811fa0b5bc20ab4ef6a02` | 20 / 64 / 65 | `c368e0984eb54d6f9a0f78262f2071f4` |
| [directions](directions.py) · [data](emitter-directions.json) | `d01f3276e6db4537b240473781d6e1d9` | `bf6bb624993b91ce92f2833cc61d62313f0e6676` | 8 / 20 / 28 | `2c820da1cfce4319b9a5477ac8c3c5e0` |

[Three additional checks](register.json) record the starting 261-case parity reviews on Brain and D2 and the simulator suite at the ring revision on D1. Both reviews found 165 reference successes and 49 open plus three unscored targets across cases and components. The simulator ran 1,015 tests without failures or skips. Each new study also ran its own tests.

The limit run replayed the 265-case supplement register including the microwave comparisons. Both preparations retained 134 joint passes, 34 project misses against passing references, 13 converse cases and 84 joint gaps. At the printed power the transmitted microwave correlation was still high by 5.02 quoted errors in the equal-jitter calculation. These are different registers. The new moving-ion transfers have no additional votes in either one.

## Reproduction

The project queue uses the study names in the table prefixed by `emitter-`. Retrieve the retained results before resubmitting. For example,

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies d01f3276e6db4537b240473781d6e1d9 --fetch
python3 -S -m rip_queue.client fetch 2c820da1cfce4319b9a5477ac8c3c5e0
~~~

For an external review, use the public repository root and Python with NumPy and SciPy. The checks below need no scheduler credentials. The last example reproduces the six exact bounds from the input data.

~~~sh
python3 -m unittest quantum.electron_current.radiation.moving.test_flight \
    quantum.electron_current.radiation.moving.test_current \
    quantum.electron_current.radiation.moving.test_ring \
    quantum.electron_current.radiation.moving.test_limit \
    quantum.electron_current.radiation.moving.test_shared \
    quantum.electron_current.radiation.moving.test_directions
python3 - <<'PY'
from quantum.electron_current.radiation.moving import directions
for species in range(3):
    for law in range(2):
        result = directions.bound(species, law)
        assert not result["flags"]
        print(species, law, result["screen"], result["margin"])
PY
~~~

Each study also exposes `evaluate(part)` for a key of its archived `results` and `review(rows)` for the reduction. The original measurements, input mass brackets and reference choices are part of the test. The internal job identifiers are included for traceability.
