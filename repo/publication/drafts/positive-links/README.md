# No positive link rule cancels the leading wave lag

Working note, 31 December 2026. Status: proposed theorem. The conjecture and the numerical search are the project's. The proof was proposed by an outside reviewer (OpenAI ChatGPT) on 31 December 2026 and is restated here in our words. Every finite step has been rebuilt in a [second implementation](../../../../synthesis/consolidation/world/reaction/source/isotropy/bound.py). No mathematician has read it and prior art is unassessed.

## Setting

A scalar field on the cubic lattice ℤ³ is updated by

u(t+h) − 2u(t) + u(t−h) = −h² Σ_d w_d (u(x) − u(x+d)),

with finitely many links d ∈ ℤ³, weights w_d ≥ 0, and unit long-wave speed in every direction: Σ_d w_d d dᵀ = 2I. Write

- S(k) = Σ_d w_d (1 − cos k·d) and Z = max_k S(k),
- m = Σ_d w_d |d|⁴.

The frequency obeys 2 cos(hω) = 2 − h² S(k), so real frequencies for every mode need h² Z ≤ 4. Averaged over directions, the phase speed is 1 − L q² + O(q⁴) with L = m/240 − h²/24.

## Statements

**A.** m Z ≥ 36 (1 − sin α/α) = 43.8204…, where α = 4.4934… is the first positive root of tan α = α. The constant is the infimum and no finite rule attains it.

**B.** L ≥ 1/120. Equality holds for the 26-link rule with weight 1/4 on each axis link, 1/8 on each face diagonal and 1/16 on each body diagonal, at h = 1.

Since cancelling L needs m Z ≤ 40, statement A alone excludes cancellation at every finite range.

## Proof of the lower bound in A

Taking the trace of the normalisation gives Σ w_d |d|² = 6. Put R² = m/6 and x_d = |d|²/R². Then

Σ w_d x_d = 6/R² = 36/m and Σ w_d x_d² = m/R⁴ = 36/m.

The mean of cos(k·d) over directions of k at fixed |k| is sin(|k||d|)/(|k||d|). S is periodic, so its maximum over the zone is its supremum over all k, and a maximum is at least a mean. With |k| = α/R,

Z ≥ Σ w_d g(x_d), g(x) = 1 − sinc(α√x).

**Lemma.** g(x) ≥ A x (2 − x) for x ≥ 0, with A = 1 − sin α/α.

Summing the lemma gives Z ≥ A (2·36/m − 36/m) = 36A/m.

*Proof of the lemma.* For x ≥ 2 the right side is not positive and g ≥ 0. On [0, 2] the quadratic p(x) = A x(2 − x) agrees with g at 0, and with g and g′ at 1, because α minimises sinc. The Hermite remainder is g(x) − p(x) = g‴(ξ) x (x − 1)²/6, so it suffices that g‴ > 0 on [0, 2]. With z = α² x < 45,

(840/α⁶) g‴ = Σ_{j≥0} c_j (z/45)ʲ, c₀ = 1, c_j = −45 c_{j−1} / (2j(2j+7)).

The terms alternate and decrease from j = 8, where the ratio is at most 45/368, so the sum is at least its truncation after j = 7. In the Bernstein basis of degree 7 on [0, 1] that polynomial has smallest coefficient 59981433/4635158528 > 0. ∎

## Sharpness in A

Take X uniform on a sphere of integer radius R and round each coordinate independently to a neighbouring integer with the mean preserved. The law of the rounded vector D defines weights w_d = 6 P(D = d)/E|D|². In one coordinate, E[e^{ikD} | X = x] = Σ_j sinc²((k + 2πj)/2) e^{i(k+2πj)x}, a convex combination. Averaging over the sphere, the mean of cos k·D is a convex combination of sinc(R|k + 2πj|), each at least sinc α. Hence Z ≤ 6A/E|D|², and m Z ≤ 36A · E|D|⁴/(E|D|²)² ≤ 36A (1 + 12/R²).

## Proof of B

It suffices that (m − 2) Z ≥ 40, since then L ≥ (m − 40/Z)/240 ≥ 1/120. Integer links give m ≥ 6. For m ≥ 23, statement A gives (m − 2) Z ≥ 36A · 21/23 > 40. The margin is 0.02%. For 6 ≤ m ≤ 23, four test wave vectors, averaged over signs and permutations, give linear bounds Z ≥ a − b m whose products with (m − 2) are concave and at least 40 at the ends of each range:

| Range of m | Cosines of the test vector | a − b m |
|---|---|---|
| 6 to 8 | (−1, −1, −1) | 24 − 2m |
| 8 to 12 | (−1, −1, 1) | 12 − 2m/3 |
| 12 to 17 | (−1, 1/5, 1) | 36/5 − 4m/15 |
| 17 to 23 | equal mixture of (−1, 4/5, 4/5) and (0, 0, 0) | 51/10 − 11m/80 |

Each row needs one inequality per link type with |d|² ≤ 6, and is automatic beyond.

## What has been checked

| Step | Check | Result |
|---|---|---|
| Bernstein certificate | exact rational arithmetic | positive |
| Lemma | 600,001 points on [0, 6] | holds, equality at x = 1 |
| Four rows of B | every link type to coordinate 7, floating point | hold, 24 printed values reproduced |
| Both width-one rules | zone scan | m = 12, Z = 4, L = 1/120; isotropic rule m = 10, Z = 16/3 |
| Sharpness | rounded spheres of radius 2 to 10 | 46.75 falling to 43.98 |
| Project search | linear programme, half-width 1 to 5 | 48.10 falling to 43.90 |

[Results](../../../../synthesis/consolidation/world/reaction/source/isotropy/bound_results.json). An [attack by random and adversarial rules](../../../../synthesis/consolidation/world/reaction/source/isotropy/attack.py) is recorded in the [research handoff](../../../continuity/frontier.md).

## Attempts to break it

Run `6c4ae847f6544bcda984a2323fc70062`. [Results](../../../../synthesis/consolidation/world/reaction/source/isotropy/attack_results.json)

| Attack | Result |
|---|---|
| 5,956 random cubic rules to reach 5 | smallest product 46.18, smallest lag 1/120 |
| 3,564 rules without cubic symmetry | spherical mean times m never below 36A, smallest margin zero to rounding |
| Descent on the product over 19 orbits to reach 3 | 44.63 |
| Rounding identity on a grid of k and x | agrees to 5 × 10⁻⁵ with 8,001 terms |

## Prior art found

An automated search on 31 December 2026 found neither statement in what it could open. Several primary sources were closed to it, so this is no clean negative.

- The rule that attains B is the known three-dimensional interpolated wideband scheme of room acoustics at Courant number 1, with the same weights (Hamilton, PhD thesis, Edinburgh 2016, Table 4.10, citing Kowalczyk and van Walstijn 2011). Its optimality in the sense of B was not found.
- Within particular compact families, fourth order is known to need an unstable step or negative weights (Hamilton 2016, footnotes 26 and 53, citing Tuomela; Bilbao, PhD thesis, Stanford 2001).
- The constant is classical in another setting: a positive isotropic spectrum bounds a correlation function below by the minimum of sin x/x, −0.2172 at x = 4.493 (for example Schneider and Hartlap, arXiv:0905.0577). That is the dual of the spherical-mean step.
- Order barriers for monotone schemes (Godunov; Jeltsch and Smit) concern one-dimensional advection.
- Positive weights do give an improved static Laplacian in two dimensions (Niedermayer, arXiv:hep-lat/9608097). The statements here concern the explicit time step and the direction average in three dimensions.

Not opened: Kowalczyk and van Walstijn 2011, Tuomela 1994, Iserles and Strang 1983, Patra and Karttunen 2006. Tuomela is the most likely place for an earlier statement.

## Not yet checked

- The spherical-mean step and the aliasing identity are verified numerically only.
- The concavity argument in B and the claim that no finite rule attains the infimum are read and not machine-checked.
- The fourth row of B is in floating point in our implementation.
- Prior art. Compact explicit schemes for room acoustics include the tensor-product rule of B. A literature search is recorded in the handoff when complete.

## Scope

The statements restrict one family of wave rules: one scalar field, explicit two-step update, fixed non-negative links. They say nothing about rules with negative weights, implicit or multi-field updates, or state-dependent links, and nothing about a physical lattice.
