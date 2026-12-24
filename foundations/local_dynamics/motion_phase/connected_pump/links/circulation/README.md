# Can phase arise from a local return?

[Compare state maps, matched interruptions and two simultaneous operations](probes/README.md)

19 December 2026 · [Earlier local rotations](../README.md) · [Real recurrence](returns.py) · [Independent quantum calculation](band.py) · [Comparisons](review.py)

The [first complete double-well image](first.json) moves by **0.99999977 cells per cycle**. [Nakajima et al., Fig. 2](https://arxiv.org/pdf/1507.02223#page=3) measured **0.94 ± 0.07**. The prediction is +0.060 cells above the reading, or +0.86 quoted errors. This is a replay of a known target with 192 occupied momenta. It uses six cycles of the 50 ms drive and a slope through the origin after initial position subtraction. The authors' precise weights are unknown. This single preparation cannot choose between the proposed local rules.

## One local return

Suppose a site retains a displacement and the displacement returning from its previous update. Let $q_j$ be real. Let $H$ have diagonal $2J+V_j$ and entries $-J$ at the two neighbouring sites. The optical drive provides $V_j$. The cell size, mass and subdivision into $n$ sites give $J=(n/\pi)^2$ in recoil units. A site updates by

$$
q^{m+1}=2c q^m-q^{m-1}-2s\Delta H_m q^m,
\qquad c=\cos(2\pi/P),\quad s=\sin(2\pi/P).
$$

Here $m$ orders simultaneous local exchanges. $\Delta$ is the laboratory step expressed in inverse recoil angular frequency units. At most one site can be crossed per step. The idle choices $P=3,4,6$ give return coefficients $2c=-1,0,1$. In particular, a four-step isolated return simply negates the previous displacement. The incomplete two-step branch has $s=0$ and cannot transmit this way.

In a frozen mode of energy $E$ the recurrence gives $\cos\omega=c-s\Delta E$. This yields an oscillation and a relative phase advance $\omega-2\pi/P=\Delta E+O((\Delta E)^2)$. The quadratic correction vanishes for the four-step return. The factor $2s$ was chosen to match that first derivative without using observed drift. We test $|c|+s\Delta\max(4J+10,60)<1$ for each frozen drive. A varying drive can still excite other modes. The laser can supply work.

This derives the phase of a normal mode conditional on an assumed restoring rule. It still uses the optical potential, the free-particle dispersion and the previously prepared lowest band. The coefficient, launch state, detector response and physical size of a site need independent justification. There is no derivation of universal time dilation here.

## Two readings of the same exchange

The complex calculation packages two real launch quadratures and uses a Bloch transform for translations. The extra derivative column in the solver reads position and never feeds back. The two initial quadratures are prepared on the positive-frequency branch, one unit of signed action per momentum. The gauge fixes the first site real and positive. The experiment images an ensemble. We neglect confinement, thermal filling and the camera response as in the [original protocol](../../README.md).

1. The signed density $\mathrm{Im}(q_m^* q_{m-1})/s$ has a discrete continuity equation. Summing flux through one boundary and the change of the within-cell moment must reproduce the position derivative. The first run's worst discrepancy was below $5\times10^{-13}$ cells. A signed density can be negative locally, so it cannot by itself specify detection probability.
2. The proposed detector records the **positive intensity** $(|q_{m-1}|^2+|q_m|^2-2c\,\mathrm{Re}(q_m^* q_{m-1}))/(2s^2)$. Integrate the moment and total intensity separately over momenta before dividing. Preserve intensity changes and the difference from the signed reading. This prescription is an assumption and the intensity need not be conserved.

The uniform-offset run adds ten recoil energies everywhere, leaving spatial gradients fixed. An overall energy offset only changes the common quantum phase. An image shift in the return model would expose sensitivity to the carrier calibration or finite step.

## The fast-drive discrepancy

The [2 ms calculation](fast2.json) uses the separate 30/30 speed protocol from [Fig. 4](https://arxiv.org/pdf/1507.02223#page=4). The values below are simulations. The 2 ms point has no assigned experimental error in this study.

| Calculation, 24 momenta | Cells after one cycle | Change from previous row |
|---|---:|---:|
| Plane waves and integrated velocity | 0.769017 | |
| Same time evolution on 20 sites, 1,024 slices | 0.727274 | −0.041742 |
| Four-step return, signed flux | 0.699483 | −0.027791 |
| Same return, positive image | 0.700005 | +0.000522 |

This decomposition is conditional on the order of substitutions. The first difference includes residual time integration error. The two direct time resolutions give 0.727336 and 0.727274. The main 336 trials repeat the comparison on six site grids, four drive times and 48 momenta. [Chain and step tests](speed.py)

[Early step checks](step-check.json) show why a single close match can mislead. At 16 sites, halving the allowed step twice moves the positive image from 0.70136 to 0.74097 and 0.74685. The direct 4,096-slice value is 0.74844. At 12 sites the coarsest 0.74914 is already close to 0.74878, yet the next two images give 0.71297 and 0.73925. Keep the nonmonotone result and check refinement jointly in time and space.

## Why drift can change across identical cycles

For a fixed momentum let $U$ advance one cycle and $D$ measure its integrated displacement in the initial basis. The combined operator for intervals A then B is $D_A+U_A^\dagger D_B U_A$. [The reference solver](band.py) constructs these operators in small blocks and tests them against direct propagation. For the unmodified state it reports the contributions of the initial band, the excited subspace and their interference at the beginning of each cycle.

Compare two hypothetical interventions. One removes only the cross terms between the initial band and its complement at cycle boundaries. The other restores the initial band each cycle while retaining accumulated position. Neither is experimental data. Earlier complete erasure after every contact also erased the optical phase's access to motion. The new interventions retain coherence within the cycle.

For the two ambiguous 100 ms paths keep the text and caption of [Supplement S3 and Fig. S6](https://arxiv.org/pdf/1507.02223#page=11) separate. The depth-30 comparison uses 1,536 momenta for the independent velocity and the earlier contacts. The new return has 768. Interlacing the samples measures sensitivity to shifts of coarser uniform grids. The spread is no rigorous error bound. Check the separate 384-momentum basis and time refinements before drawing conclusions.

## What survives finer sampling

The [completed comparison](results.json) joins all seven optical studies. The [apparently opposite directions](../README.md) at depth 30 came from sampling too few momenta. For the retracing path, the following are cumulative displacements in cells after five cycles. The two coarse grids sampled different momenta.

| Model | Coarse result | 1,536 momenta |
|---|---:|---:|
| Calibrated local exchange | −1.362 at 12 | +0.121913 |
| Plane-wave reference | +2.071 at 24 | +0.098014 |

With the same five-cycle slope convention the reference gives +0.016212 cells per cycle. The four-step intensity image gives +0.023191 at 768 momenta. Halving the momentum grid with either shift changes these slopes by at most 0.000002 and 0.000019 respectively. This checks sampling alone. The discrepancy remains sensitive to the local update, spacing and energy zero.

**What travels into the next cycle?** In the reference calculation only 4.27% of the population lies outside the initial band after five cycles. Yet the initial band, excited subspace and interference contribute +0.005652, +0.011763 and −0.001203 to the fitted slope. Removing only their mutual coherence at cycle boundaries leaves +0.017676. Resetting the population to its initial band each cycle leaves +0.005580. The continuing drive gives +0.977289, +0.977518 and +0.993404 for the same three preparations. These are simulated interventions. They motivate keeping a local physical state between cycles. They cannot establish where nature stores it. The alternative depth 20 still gives almost no drift on retracing.

All three return periods pass both 50 ms measurements within twice the quoted uncertainties. Agreement at one speed can hide compensating errors. At 5 ms after one cycle, 20 sites contribute −0.030927 cells, the four-step update +0.029581 and the image +0.000060 relative to the reference in that order. Shifting every site energy equally by ten recoil units changes the image by −0.014456 cells at the coarse step. At 2 ms, 56 sites and the smallest step reduce this offset effect to −0.000015 cells, while the spatial difference alone remains −0.018324. Retain the uniform shift as a control with no force change.

## Measured speed curve

[Fig. 4a](https://arxiv.org/pdf/1507.02223#page=4) reports the cloud displacement after **two** cycles divided by two. The earlier one-cycle runs are sensitivity checks. The five-cycle temperature series in panel b uses another preparation. The [new replay](two.py) assumes uniform occupancy of the lowest band, a linear phase sweep and lattice depths of 30 and 30 recoil energies. It retains the full state between cycles. It also reports the reset and dephasing controls separately. No period-specific parameter is fitted.

The nine times and vertical bar endpoints come from the vector plot. To inspect it reproduce page 4 with `pdftocairo -f 4 -l 4 -svg` on the linked preprint. Use the red vertical segments in the plot's own coordinates, calibrated with the 0 and 60 ms ticks and the 0 and 1 vertical ticks. Use their midpoints and half lengths. The paper describes one-sigma bounds from thirty centre-of-mass measurements. Treat the values as approximate digitizations. The inferred horizontal centres are retained alongside nominal periods. Rounding and the unknown acquisition covariance preclude a precise joint significance. The signed residual is prediction minus centre. Compare each reading with twice its plotted half length as a diagnostic only. Keep numerical differences separate.

The [first two studies](fig4-jobs.json) share one revision. The first uses 48 momenta for 2.5 and 5 ms. The second interlaces four sectors for 192 momenta at each longer period. Reassemble the moments and intensities before taking their ratio. Compare the three idle periods on 20 sites, half steps, 28 sites, and the 40-site four-step model at half step. Check both uniform energy offsets and the two plane-wave resolutions. The two shifted half-grids give a sensitivity diagnostic. Investigate any unstable residual before attributing it to the physical law. [Readout tests](test_two.py)

### First measurements and follow-up

[All 20 fast trials and their comparison](fig4-fast.json) completed. The four readout tests passed. Entries are in cells per cycle with signed residuals in units of the plotted uncertainty in parentheses.

| Period | Digitized observation | Coherent wave | Four-step image, 20 sites | Four-step image, 40 sites and half step |
|---|---:|---:|---:|---:|
| 2.5 ms | 0.513 ± 0.119 | 0.748 (+1.98) | 0.866 (+2.98) | 0.771 (+2.18) |
| 5 ms | 0.560 ± 0.110 | 1.004 (+4.02) | 0.934 (+3.39) | 0.969 (+3.71) |

At 2.5 ms the wave's first cycle gives 0.815, followed by 0.680. The readout changes the two-error decision. Resetting the state after the first cycle repeats 0.815. Removing only the coherence between the initial band and its complement gives a two-cycle average of 0.700. At 5 ms the same interventions give 0.979 and 0.982. The shared excess persists. This compares simplified dynamics with measured cloud positions. It does not test all conventional descriptions of this cloud.

Two exploratory checks follow from these residuals. Keep every original result.

* [Site spacing](spacing.py) uses 24 momenta, 56 to 224 sites, the same time and offset controls and a conditional second-order extrapolation. Read the actual points before extrapolating. The 2.5 ms reference is just 0.0023 cells inside the diagnostic window. The [first resolved images](spacing-early.json) move from 0.75450 at 56 sites to 0.74957 at 80 and 0.74829 at 112 with a halved step. Both latter points are inside. Crossing a threshold this close to a digitized boundary cannot establish physical agreement by itself.
* [Initial occupation and phase](loading.py) takes the [roughly 90% loading estimate](https://arxiv.org/pdf/1507.02223#page=13) and [short-term phase stability](https://arxiv.org/pdf/1507.02223#page=5) as sensitivity scales. Assigning the entire remainder to the next band, with uniform momentum and no interband coherence, is a hypothesis. The occupation of that band at each speed is unknown. The ±0.007π settings shift both the preparation and drive by a fixed phase, without modeling temporal noise. Compare each solver at two resolutions with one common preparation. Combine the two bands' intensity and position moments before normalization. The pure excited input is an adverse control. The original lowest-band scores at zero offset must be recovered. [Tests](test_loading.py)

The [first six wave calculations](loading-early.json) illustrate the risk of a binary verdict. At 2.5 ms the 90/10 mixture gives 0.740 cells per cycle at the nominal phase and 0.775 at +0.007π, on opposite sides of the diagnostic boundary. At 5 ms all three initial phases still overshoot by at least 3.85 plotted errors. The [160-site image](spacing-early.json) for the original preparation at 2.5 ms is 0.74790, close to the wave value 0.74771. Check both complete reductions before assigning an uncertainty. If the remaining curve also shows a shared mismatch, investigate cloud confinement, spatial variation of the drive and the loading history against independent apparatus information before modifying the return rule.

### Completed speed and loading comparisons

The [completed fine-spacing ladder](fig4-spacing.json) puts the unconfined return within 0.000074 cells per cycle of the wave reference at 2.5 ms and 0.000555 at 5 ms on 224 sites with the half step. [The completed finite-cloud comparison](tube/README.md#completed-comparison) finds eight shared passes and three shared misses in every matched setting.

The [remaining seven periods](fig4-curve.json) complete the nine-period curve. At 10 ms the wave and 40-site four-step profiles are +1.62 and +1.67 plotted errors above the point. At 15 ms both miss (1.001 and 0.997 against 0.774 ± 0.095, or +2.40 and +2.35). Both are within one plotted error at each of 20, 30, 40, 50 and 60 ms. The shared excess at 5 and 15 ms deserves a check of the preparation and observation shared by both calculations.

The [completed occupation study](fig4-loading.json) reproduces the original predictions at zero phase offset. With a 90/10 mixture the refined reference at 5 ms gives 1.00084, compared with 1.00361 for pure lowest-band loading. The 56-site image gives 0.98865 versus 0.99032. The mixture cannot explain the large deficit under these assumptions. Fifteen checks passed. The [finite thermal cloud and image analysis](tube/README.md) tests the omitted confinement and camera fit, with the original 50 ms measurements as transfer controls.

## Collection

[Study IDs and revisions](jobs.json) · [Pilot jobs](pilots.json) · [Automatic synthesis](reduction.json) · [Dashboard](https://scheduler.invalid/#studies)

The seven original studies comprise 2,184 optical jobs plus seven reductions. The synthesis verifies all seven. The [prior simulator replay](controls.json) passed 968 tests. Each preparation retains 260 measured cases and 55 open priority targets. The earlier S2 review is independent. The four [Fig. 4a studies](fig4-jobs.json) add 354 trials and four reductions. From the project root, fetch only completed summaries with the following commands.

```sh
python3 -S -m rip_queue.client studies
u=foundations/local_dynamics/motion_phase/connected_pump/links/circulation
x=gravity/material_universality/exchange_clock/capacity/progression/matter/families
mkdir -p build/brain-compute
for id in $(jq -r '.studies[].score' "$u/jobs.json" "$u/fig4-jobs.json") $(jq -r .id "$u/reduction.json" "$x/fraction-review.json") $(jq -r .score "$x/paired.json"); do
  status="build/brain-compute/$id-status.json"
  python3 -S -m rip_queue.client status "$id" > "$status" || continue
  jq -r '.run | [.recipe,.status,.detail] | @tsv' "$status"
  if jq -e '.run.status=="completed"' "$status" >/dev/null; then
    python3 -S -m rip_queue.client fetch "$id"
  fi
done
```
