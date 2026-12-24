# Can a sequence of local exchanges predict drift?

[A real displacement and its return](circulation/README.md) tests whether local oscillation supplies the phase and whether an intensity detector records the same displacement. [Finer sampling](circulation/README.md#what-survives-finer-sampling) resolves the apparent opposite directions reported below. Keep the original coarse values for regression.

19 December 2026 · [Measured paths and original two solvers](../README.md) · [Local dynamics](exchange.py) · [Independent reference](spectral.py) · [First eight runs](first.json)

A region can receive a pattern from a neighbour, pass part of it on and return to its original internal condition. To measure motion across a periodic array one must count signed passages through the boundaries as well as changes inside each cell. The first simulations show why these two readings matter.

| Displacement per 50 ms cycle in long cells | Double wells | Sliding lattice |
|---|---:|---:|
| [Nakajima et al., Fig. 2](https://arxiv.org/pdf/1507.02223#page=3) | +0.94 ± 0.07 | +0.94 ± 0.04 |
| Free mass calibration | +1.000001 | +1.000008 |
| Halve the boundary rotation | +0.999999 | +1.000019 |
| Sever the boundary | +0.078127 | +0.083289 |
| Erase phase after every pair rotation | −0.000001 | −0.000000007 |

The last three simulations are interventions on the rule. Only the intact preparation represents the laboratory controls. Use the original through-origin slope over six cycles and preserve the signed residuals and quoted errors separately. On the severed chain **every intercell crossing is zero**. A change of position inside one cell can still contribute to the fitted slope. Under complete phase erasure the rotation probabilities depend only on the fixed mixing angles, so the laser phase sweep drops out. A model with drive-dependent transition probabilities could behave differently.

## What the finished comparison resolves

The [returned measurements, controls and cycle traces](finished.json) are excerpts from the complete 96-setting independent calculation, 432 contact trials and their joint comparison. The hashes identify the full source files. In all three core runs the 50 ms double-well and sliding preparations pass the two-error checks. The five-cycle reverse drive changes the sign, halving the boundary rotation preserves it, and phase erasure removes the difference between the two directions. Erasure also removes the only way the laser phase affects the subsequent probabilities in this model. This control tests the information carried by the proposed rule. It cannot exclude a different rule that sends the drive directly into the transfer probabilities.

The double-well core runs have free-particle dispersion curvatures of 1.000, 1.073 and 1.053 times the prescribed value for the mass-calibrated, linear-angle and rational-angle rules. All three still yield very nearly one cell per cycle. The drift plateau alone has little power to select a microscopic step. The free dispersion provides an independent constraint.

At 20 recoil energies the independent calculation gives +1.000016 cells per cycle on continuing and −0.000001 on retracing. At 30 recoil energies the discrepancy develops over repeated cycles. For the retracing path, the core mass-calibrated rule and the widest reference give −0.011 and +0.005 cells after **one** cycle and −1.362 and +2.071 cells after **five**. These are accumulated positions. They are simulated, and the final values depend on numerical resolution.

| Independent reference at depth 30 | Continue, cells/cycle | Retrace, cells/cycle |
|---|---:|---:|
| 12 momenta, 16,384 steps | 0.937397 | 0.244914 |
| 12 momenta, 32,768 steps | 0.937397 | 0.244914 |
| 24 momenta, 16,384 steps | 0.799197 | 0.279041 |

These three grids use the same 15 plane waves. Refine the momentum integration first, following the signed current and excited fraction after each cycle. Check spatial and temporal refinement separately in the contact calculation. Preserve both depth assumptions. The comparison does not yet isolate a physical failure at depth 30.

## What was assumed

The local state is a pair of real quadratures written as one complex amplitude. Assume linearity, exchange symmetry and conservation of total squared magnitude. As in the [caesium walk](../../README.md), a choice of phase convention gives a two-site operation

$$
(a,b)\mapsto(\cos\theta\,a+i\sin\theta\,b,\ i\sin\theta\,a+\cos\theta\,b).
$$

Each step applies a half on-site optical phase, half an even-bond rotation, one odd rotation, the remaining even half and the remaining optical half. The mirror test swaps the pairing order. Each contact uses only its two inputs. The finite number of contacts bounds how far influence can travel per step. The drive supplies work. Norm conservation concerns occupation probability.

For a uniform chain put $p$ in radians per microscopic site. Multiplying the free pair matrices gives $\cos\omega=\cos^2\theta-\sin^2\theta\cos(2p)$. On the branch near $2\theta$, $2\theta-\omega=\tan\theta\,p^2+O(p^4)$. A common phase is irrelevant. For $n$ sites per long cell, the measured mass and spacing set $J=(n/\pi)^2$ in recoil units. Matching the free curvature at a finite step $\Delta$ in inverse recoil angular frequency units fixes **$\theta=\arctan(J\Delta)$**. This calibration uses no measured drift. The linear and rational alternatives $J\Delta$ and $2\arctan(J\Delta/2)$ share its small-step limit and change the finite-step curvature. Keep the actual curvature and step count for each row.

Initial conditions use a uniformly occupied lowest band. For each Bloch phase select the stationary eigenvector of the frozen first step with greatest overlap with the ground state of the spatial difference operator. Record the worst overlap. The alternative preparation uses the latter ground state directly. Bloch phases encode periodic copies of the chain. The observer sums received minus lost occupation on the boundary and adds the within-cell change of centroid. This is equivalent to using the first moment of an ideal image under the uniform-band assumptions. It omits the trap, temperature, imperfect filling and image noise.

This is a candidate realization of local transport. Complex amplitudes, the occupation rule, the externally supplied optical phase and a quadratic free dispersion are assumptions. The finite step is a numerical and physical sensitivity parameter. A universal step, its relation to gravity and the microscopic origin of these assumptions remain open. No individual trajectory is inferred.

## Independent comparison

The [earlier paired grids](../comparison.json) leave the 30-recoil turn unresolved. The direct and midpoint solvers give +0.165 and +0.230 at the finer time setting. Changing momentum sampling on the original time grid can even change the sign. Preserve both the text and caption settings of [Fig. S6](https://arxiv.org/pdf/1507.02223#page=11) and the qualitative controls of Fig. 3.

The [reference](spectral.py) uses plane waves with momenta $k+2\pi m$ in long-cell units. It integrates the derivative of the Hamiltonian with respect to $k$ over each constant slice. The two time schemes use the midpoint and a symmetric pair of exponentials with fourth-order Gauss coefficients. The reference receives the same optical drive and starting band as the contact calculation in the continuum limit. It does not count boundary passages. Compare the fine-grid spread before interpreting deviations. That spread measures numerical sensitivity and gives no rigorous bound on the physical error. Four extra periods probe the separate 30/30 speed scan. Their predictions remain sensitivities pending a numerical experimental reduction.

## Collection

[Study IDs and revisions](jobs.json) · [Joint comparison](reduction.json) · [Matched paths and diagnostics](review.py)

The original contact assessment subtracted slopes over different windows in its erasure check. It and its dependent comparison were cancelled before execution. Their replacements use the first five cycles for both directions and retain the six-cycle measurement score. All 432 contact inputs are unchanged. The five tests including unequal observation windows passed on D2 in job `a60f58c8cb454aba8b54a17d89ec5b93`. The [simulator replay](controls.json) passed 968 tests. Each preparation retains 260 measured cases and 55 open priority targets.

The reference has 96 settings. Four 100 ms fine momentum jobs reached their memory ceilings. They were cancelled and replaced by `drift-wide` with bounded temporary arrays. The original stage score is blocked by its cancelled parents. The replacement score takes 92 original jobs and four replacements and verifies the whole grid. The contact study has 432 settings. Its assessment repeats the [local tests](test_exchange.py). The independent assessment repeats [spectral tests](test_spectral.py) and the original walk tests. The simulator replay covers both measurement preparations.

Run from the root to read the optical studies, S2 fits, full registry checks and automatic comparisons.

```sh
python3 -S -m rip_queue.client studies
v=foundations/local_dynamics/motion_phase/connected_pump/links
x=gravity/material_universality/exchange_clock/capacity/progression/matter/families
mkdir -p build/brain-compute
for job in $(jq -r '.studies[].score // empty' "$v/jobs.json") $(jq -r '.comparison.id' "$v/reduction.json") $(jq -r .score "$x/paired.json") $(jq -r .id "$x/fraction-review.json"); do
  status="build/brain-compute/$job-status.json"
  python3 -S -m rip_queue.client status "$job" > "$status" || continue
  jq -r '.run | [.recipe,.status,.detail] | @tsv' "$status"
  if jq -e '.run.status=="completed"' "$status" >/dev/null; then
    python3 -S -m rip_queue.client fetch "$job"
  fi
done
```
