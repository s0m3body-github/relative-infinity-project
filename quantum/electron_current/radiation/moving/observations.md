# Which observation separates the laws?

Relative Infinity™ · Two prospective mathematical tests · 26 December 2026

The [public forecast](https://github.com/s0m3body-github/relative-infinity-project/commit/3c3f16a48cfb1c32d087aae3e51cc2fa730aef32) fixed both protocols before the computations. The [push record](observation-push.json) identifies the event. The measured lifetimes, the earlier conformal ring results and the proposed angular predictions were already known.

## Same lifetime, different photon directions

In the [soft emission model](angle-protocol.md), the integral of the comoving angular law with measure $d\mu/2$ is

$$
\int_{-1}^1\frac{d\mu}{2\gamma^3(1-\beta\mu)^2}
=\frac{1}{\gamma^3(1-\beta^2)}=\frac1\gamma.
$$

A synthetic law uniform in laboratory angle can impose the same rate. Integrating just the positive hemisphere and dividing by total rate gives $(1+\beta)/2$ for the comoving law and $1/2$ for the uniform law. The speed dependence of the latter is an additional physical stipulation.

| Preparation | Comoving positive fraction | Uniform positive fraction |
| --- | ---: | ---: |
| Hydrogen-like bismuth | 0.85463040 | 0.50000000 |
| Lithium-like bismuth | 0.85462694 | 0.50000000 |
| At rest | 0.50000000 | 0.50000000 |
| Equally pooled opposite beam signs | 0.50000000 | 0.50000000 |

Both laws give 566.01483748 µs for the hydrogen-like ion with the 399.01 µs rest prediction. The [signed results](emitter-angle.json) include three tabulated rest calibrations and two spectroscopy controls on **two measured lifetimes**. All five preserve the comoving lifetime verdict and both uncertainty screens. The laboratory-only field coupling still misses both primary times. Independent Gauss and Simpson integrations differ by at most $3.24\times10^{-13}$ on the rate and hemisphere checks.

At either positive beam speed, symmetric absolute fraction errors of 0.17 leave disjoint predictions. Errors of 0.18 admit overlap. A reversed beam exchanges the hemispheres. A real test needs calibrated acceptance, background and direction tags. No directional counts enter this calculation. No microscopic assumption has been eliminated.

## Which part of the metric sees the finite pitch?

The [second protocol](transport/stress/metric-protocol.md) replaced a common conformal perturbation with independent changes in clock rate and spatial length. For $ds^2=e^{2A}dt^2-e^{2B}dx^2$, the scalar modes solve

$$
[D^\dagger e^{A-B}D + m^2e^{A+B}]u=\omega^2 e^{B-A}u .
$$

The [operator](transport/stress/metric.py) uses the staggered link derivative and the original neutral filter in coordinate units. Each contact endpoint receives half the log volume change. The response is the derivative of the signed even-minus-odd splitting divided by the common flat energy. Branch labels stay attached under reversal. There are 21 grid and source choices, each with a flat doublet and three pairs of opposite amplitudes.

| Transfer | Lapse slope | Strain slope |
| ---: | ---: | ---: |
| 2.5 | +0.00199210056 | +1.1119 × 10⁻⁷ |
| 2.59951690178 | +3.36 × 10⁻¹² | +9.7913 × 10⁻⁸ |
| 2.65 | −0.00086913413 | +9.1920 × 10⁻⁸ |

These [signed spectra](transport/stress/records/metric.json) use 48 sites per period and 128 periods in the table. The central lapse result is consistent with zero at the declared resolution. The sum of lapse and strain agrees with the prior conformal slope to within $6\times10^{-13}$ across the nine common grids. At 24 sites the central changes on doubling the volume are below $7\times10^{-14}$. The [earlier missed volume criterion](transport/stress/records/splitting.json) for the alternative curvature term at high transfer remains open.

The earlier leading pitch term predicted a strain of $9.79093\times10^{-8}$ at the central transfer. Almost all the residual conformal signal there is accounted for by the spatial perturbation. Holding the interaction endpoints fixed instead gives **+0.01324077**. The binding term matters even at a transfer where the total continuum stress vanishes.

One reason to expect the separation comes from the leading high-momentum term. In locally constant fields set $W=e^{B-A}$. Ignoring masses in the high-momentum propagators, the frequency integral over $(W\omega^2 + k^2/W)^{-2}$ scales as $W$ after changing to $W\omega$. The inverse interaction scales as $e^{-A-B}$. Their common flat cutoff term thus has equal lapse derivatives and opposite strain derivatives. This argument motivates the leading-order test. It does not bound all derivatives of a spatially varying field.

These are responses to an imposed static metric in one spatial dimension. The [planar and Coulomb controls](transport/stress/transverse/README.md) introduce independent transverse stress in higher dimensions. The [bound interval](transport/stress/transverse/maxwell/clock.md) tests the same signed perturbation on both levels in one dimension. Dynamical gravity and a laboratory choice between curvature couplings remain open.

## Reproduction and provenance

The [angle study](../../../../rip_queue/studies/emitter-angle.json) ran eight jobs at research revision `a926ab90`, including two domain tests and a dependent reduction. The [metric study](../../../../rip_queue/studies/emitter-metric.json) ran 23 jobs at `4ca34ea5`, including three domain tests and a dependent reduction. All trials and both reductions completed without a missed prospective criterion. The 31 jobs include checks and bookkeeping. The two beam measurements remain the only laboratory observations in this comparison.

| Study | Scheduler study ID | Reduction ID |
| --- | --- | --- |
| Emission | `8e475b09af004f94a4d28c8839382271` | `b129416d4ad54a05a6e4c27969d7611f` |
| Metric | `0206891a0451445c82c02e2c94b0c7ae` | `fb56da9a5c11490683abe5e32af077a2` |

The [portable command](../../../../simulator/lab/README.md) runs fresh angular integrations and reconstructs the metric slopes from archived spectra. To recompute the doublets as well, use the public checkout root with the [ring environment](transport/stress/records/README.md#reproduce-from-the-public-checkout). The project cluster runs both studies through the scheduler.

```sh
python3 -S -m simulator.lab verify emitter-angle.v1 emitter-metric.v1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m unittest simulator.lab.test_direction quantum.electron_current.radiation.moving.transport.stress.test_metric
python3 - <<'PY'
from quantum.electron_current.radiation.moving.transport.stress import metric_study
rows = {k: metric_study.evaluate(k) for k in metric_study.PARTS}
print({k: r['flags'] for k, r in rows.items() if r['flags']})
print(metric_study.review(rows))
PY
```
