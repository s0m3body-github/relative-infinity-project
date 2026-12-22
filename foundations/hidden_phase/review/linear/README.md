# Four readings of the full phase circle

[Back to the review](../README.md) · [Rational witnesses](circle-margin.json) · [Higher resolution readings](readings.json)

This is the earlier full-circle experiment. The main paper’s four-bit linear upper bound applies to the **shorter** interval from $13\pi/16$ to $15\pi/16$. In both cases the predictor sends one fixed label before evolution. The tolerated error is one percentage point (pp) in each reading.

Run from this directory using Python 3.10 or later and the standard library.

~~~sh
python3 verify_bits.py
python3 budget.py
~~~

| Time | Instantaneous bits | Labels for the history so far | Bits for the history |
|---:|---:|---:|---:|
| 200 | 4 | 14–16 | 4 |
| 400 | 3 | 23–28 | 5 |
| 600 | 3 | 23–28 | 5 |
| 800 | 2 | 23–28 | 5 |

The 400 result already forces five bits. We preserve the gap between the lower and upper label counts. The [first script](verify_bits.py) uses the four rational responses $c+a\cos\theta+b\sin\theta$ in the file. The prediction vector may be chosen freely for each label. The script compares a separated set and a covering partition on 1,024 rational points. Each intervening angle lies within $1/256$ radians of a sample. A coordinatewise midpoint plus the angular and response allowances bounds the worst error. The pair printed at the end is a floating-point illustration.

## What survives the continuum allowance?

The [second script](budget.py) checks the scalar inequalities in a separate Fourier error analysis contributed during review. It starts from five recorded coefficient triples. The first four describe the central radius-12 window. The fifth uses $X=116.25$ at time 200. It checks all four central rows against the rational table, including an allowance of 0.002 pp per response. The combined difference is below 0.0044 pp, within the original 0.05 pp allowance.

For two antipodal phase directions perpendicular to the first response vector, the instantaneous bit requirements are **0, 1, 1, 0**. At 800 the worst error of one common prediction is below 0.997 pp even allowing for uncertainty in that direction. At 200 the displaced window instead needs one bit. This concerns what each window can distinguish when sampled. Transmitting its report to another site takes additional time.

## Assumptions to audit

The [initial field in Section 4](../../paper.md#4-a-phase-invisible-to-every-initial-aperture) has disjoint supports inside $[-16,16]$. The overall normalization cancels in the ratio. The characteristic speed bound one excludes wraparound before time 800 on the periodic interval $[-1024,1024)$. Evolve each Fourier mode with the matrix exponential of the Hermitian symbol in Section 4. Use spacing $h=1/256$, hence $2^{19}$ nodes. All five windows have mesh-aligned endpoints.

* The first three derivative norms divided by the field norm are bounded by $\sqrt7,7,160$. Differentiate the compact bump, bound $s^j e^{-s}$ by $(j/e)^j$, and use the central four units for a lower bound on its norm. Unitarity preserves these norms. The resulting bound on the integral of the absolute third derivative of the density, divided by total charge, is 432.
* On a Simpson panel the absolute third-order integral remainder kernel is bounded by $2h^3/81$. Summing gives the quadrature allowance. Folding frequencies at Nyquist wavenumber $\pi/h>804$ costs at most twice the omitted amplitude in each alias group. Cauchy–Schwarz with the third derivative and the odd reciprocal sixth-power sum gives the bound named **alias**.
* Assume nearest-rounded IEEE binary64 real operations and square root, ordinary complex arithmetic, and the specified polynomial implementation. The bump calculation discards exponents above 40, uses degree 18 on the exponent divided by 64 and squares six times. The complex phase uses degree 25 after reduction to absolute angle below 3.142. The check budgets 19 radix-two stages each way, angle formation at magnitude up to 645,000, nonnegative Simpson sums, division, and five-place coefficient rounding.

These are explicit hypotheses about the upstream numerical calculation. The checks test the archived readings and propagate the estimates using rational arithmetic. They do not execute the contributor’s floating-point implementation or prove its error model. The continuum statements depend on these assumptions. The nonlinear grids have a different error status.
