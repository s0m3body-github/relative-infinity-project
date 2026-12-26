# Numerical checks and the missed interval tolerance

[Summary](README.md) · [Tensor calculation](tensor.md) · [Clock review](clock.md) · [Full replay](../../../../../../../../simulator/lab/maxwell-review.json)

## What was predicted and what was already known?

The [earlier trace test](../runs.md) found the disagreement with Eq. 33 before these calculations. The supplied independent review agreed with the original trace-based candidate and asked for the photon tensor itself. The [first protocol](protocol.md) was [pushed before calculation](https://github.com/s0m3body-github/relative-infinity-project/commit/21475956827b41281dbbe829ad4384983de72890). It fixed the mass fractions, both sides of the removable point, a sign prediction for a new interval zero and the spectral tolerances. The old $Q_0$ readings were known. The [first result and refinement plan](https://github.com/s0m3body-github/relative-infinity-project/commit/2816d121cbf90812b1da076b201fee421e85c716) preceded the smaller-field study. [First receipt](forecast-push.json) · [Refinement receipt](refinement-push.json)

Martin Hajduch supplied the research questions and independent checks. OpenAI Codex prepared the derivations, implementations and review. All new integrations, tests and dependent reductions ran on Brain, D1 and D2. These are numerical and analytical results within stated models.

| Study | Runtime revision | Study ID | Reduction | Jobs including reduction |
|---|---|---|---|---:|
| [Direct stress and interval](results.json) | `0c9f51e0a4c94f85669a72958aa9d513d6cb3e3e` | `4ce2b961999a4c7bbbc2c38735ff07f8` | `35a3ad08940f4ad9bdf4e0d7b8306ea8` | 50 |
| [Finite derivative and weaker fields](refined.json) | `dbda71705f239cc70ab5d8e1e64290ac97927c5e` | `92db2ef3142c42a8b9ffe8389b2d6a0d` | `7718d75b72d54a92b039c9ce256e7f5e` | 17 |
| [Architecture and measurement replay](../../../../../../../../simulator/lab/maxwell-review.json) | `c4b4c864eb5be5e8ba7fd5dc5605e83d356a59dc` | `489682e989604c639f4537fd9c023b01` | `80428e09172b462ebb4c80511db9c70c` | 11 |

Each numerical record includes source digests, parent receipts, every trial and the reduction. Five new tests and 23 existing stress and clock controls passed in the first study. The reduction retained **pitch-left**. Both refinement tests and the second reduction passed. The two reductions have separate [first](../../../../../../../../simulator/lab/specs/maxwell-clock.v1.json) and [second](../../../../../../../../simulator/lab/specs/maxwell-pitch.v1.json) contracts.

## The electric tensor

The [projection code](electric.py) evaluates 13 transfers at each of seven mass fractions. All 91 comparisons at each order include both longitudinal pieces and one transverse component. The earlier [potential-square trace](../coulomb.py) is compared only on its original domain $0<z<4$.

| Gauss order | Max absolute photon $D$ error | Max absolute total $D$ error | Max absolute longitudinal residual |
|---:|---:|---:|---:|
| 96 | $3.50\times10^{-10}$ | $3.47\times10^{-10}$ | $1.41\times10^{-12}$ |
| 192 | $1.34\times10^{-10}$ | $1.83\times10^{-10}$ | $6.23\times10^{-14}$ |
| 384 | $1.60\times10^{-10}$ | $2.16\times10^{-10}$ | $6.97\times10^{-14}$ |

The largest last change was below $4.0\times10^{-10}$. Mass exchange changed the finest result by less than $5.6\times10^{-13}$. These are observed floating-point discrepancies. The smallest ones do not decrease monotonically. The branch and power follow from the [tensor derivation](tensor.md).

At equal mass the controls distinguish three mechanisms for apparent agreement or failure.

| Transfer | Direct $D_\gamma$ | Printed $D_\gamma$ | Direct total | Interpretation |
|---|---:|---:|---:|---|
| $z=0.25$ | +2.421514 | −89.563636 | +2.620403 | Omitting both finite self terms gives −22.317133 for the total, while longitudinal balance survives. |
| $\nu=1$ | +0.871092 | +0.871092 | +1.030330 | This point alone cannot choose the power. |
| $\nu=0$, $z=4$ | +0.070796 | +0.154130 | +0.142699 | The candidate middle term is zero and the printed one is finite and nonzero. |

The separate small-transfer series uses the analytic projections at 192 bits. At $z=10^{-7}$ and equal mass the computed slope of $\beta D$ from the forward limit is −0.3926990765. The scaled printed and missing-self poles are −1.999999743 and −1.570796252. These small-transfer checks do not extend the direct quadrature below $z=0.05$.

## The interval and the first failed comparison

The [continuum enclosure](interval.py) precedes any lattice root search. For each tested transfer $Q$ the pitch is $2\pi/(nQ)$ and the box contains four periods unless specified. The two branches share the same rest calibration before multiplication by 1.01 and 0.99. Each row uses the flat and six signed spectra per level. Write $a(e)$ for the signed even-minus-odd splitting at field $e$. Form $s(e)=[a(e)-a(-e)]/(2e)$ and $(4s(e/2)-s(e))/3$. Difference the two levels and divide by their flat moving gap. Store both successive estimates. The first calculation uses $e=0.002,0.001,0.0005$. The follow-up divides all three by eight.

| Transfer relative to bracket midpoint | Continuum | First 96 sites | Weaker fields, 96 | Weaker fields, 144 | 1536-site derivative only |
|---:|---:|---:|---:|---:|---:|
| 0.90 | +0.169622 | +0.157206 | +0.158198 | +0.164502 | +0.169577 |
| 1.00 | near 0 | −0.009624 | −0.009283 | −0.004150 | −0.000037 |
| 1.10 | −0.178026 | −0.185833 | −0.185714 | −0.181458 | −0.178056 |

On the left, the first signed error was **−0.012415924** against an absolute limit of 0.01. The change between the first two field extrapolations was 0.014547. The 64-to-96 pitch change was 0.013595. Doubling the box at 64 sites changed the left reading by about $5.2\times10^{-11}$. Neither the field change nor the pitch change is itself an error bound.

The [finite derivative](refine.py) uses the [flat divided difference](../../response.py) on exactly the discrete cyclic momenta of the original ring with weight $1/L$. It includes the hopping contact and the neutral filter. The moving gaps agree with the nonlinear spectral calculation within $10^{-10}$. At fixed $Q$ split the error exactly into

$$
 (\mathcal B_{\rm spectrum}-\mathcal B_{\rm cyclic})
 +(\mathcal B_{\rm cyclic}-\mathcal B_{\rm continuum}).
$$

For the first left reading these pieces are **−0.000992756** and **−0.011423168**. The second includes any residual finite-volume bias. At 96 sites the weaker fields reduce the first to about $-2.35\times10^{-7}$ and still miss the tolerance. At 144 sites the worst total absolute discrepancy is 0.005120. The distinct 1536-site derivative test has maximum absolute discrepancy 0.00004513. The original signed miss remains in the first contract. No transfer or strength was retuned.

## Reproduction and limits

The [portable verifier](../../../../../../../../simulator/lab/maxwell.py) checks the saved components, repeats the signs with decimal Newton poles and a half-angle integral, and reconstructs 168 original and 84 refined energy doublets. It uses standard-library arithmetic. Only the original Arb calculation provides the outward interval test. The complete [review](../../../../../../../../simulator/lab/maxwell-review.json) includes 1,065 simulator tests, 82 domain tests, 21 experiment contracts and 168 named assumptions. All 261 case digests and both report digests matched the frozen register, with 9,284 observations per preparation. Both preparations retain 83 joint failures and 33 reference-only passes. The [previous arithmetic differences](../../../../../../../../simulator/lab/arithmetic.md) remain recorded.

From the root, use the [portable command](README.md#check-the-records) for the archived numbers. In a configured research checkout, a fresh run uses the following studies at their issued revisions. The second one deliberately reads the issued first record.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client start maxwell-clock --revision 0c9f51e0a4c94f85669a72958aa9d513d6cb3e3e
python3 -S -m rip_queue.client start maxwell-pitch --revision dbda71705f239cc70ab5d8e1e64290ac97927c5e
python3 -S -m rip_queue.client start architecture-review --revision c4b4c864eb5be5e8ba7fd5dc5605e83d356a59dc
~~~

The public repository includes the numerical sources, input hashes, experiment definitions and portable verifier. The research revision identifiers belong to the separate working checkout.
