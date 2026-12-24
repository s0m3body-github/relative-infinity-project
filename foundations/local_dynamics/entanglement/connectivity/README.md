# What does local readout require of a shared pair?

20 December 2026 · [Source checks](source-evidence.json) · [Six studies](jobs.json) · [Regressions](pilots.json) · [Joint assessment](joins.json) · [Machines](node-status.csv)

Hajduch's proposal distinguishes an objective process from the apparatus that records it. Can two ends of a connection change independently, give nonclassical correlations, and still keep the statistics at each end independent of what is done at the other?

**Conditional result.** A particular equal mixing rule, together with invariance of local readings for a family of unequal preparations, fixes the quadratic readout on the whole finite amplitude ladder. It is possible to implement that rule with integer arithmetic. The postulated shared state already goes beyond a pair of local classical records. The construction leaves open how separated parts of nature implement a joint draw, why the mixing takes this form and which resource limits are physical.

The [shared-direction follow-up](choice/README.md) compares local and coordinated selection on the same pair of detector records. It retains the NIST visibility conflict and the Delft calibration.

## Objective rule and observation

[Endpoint operations](link.py) · [No-signalling tests](independence.py) · [Earlier Bell controls](../README.md#delft-electron-spins)

* Give a pair two directions per endpoint. Four signed integers K record the strength of the four joint alternatives, up to common scale. A local action with controls u,v mixes two rows by R = [[u, −v], [v, u]]. The other endpoint mixes columns. The state after both interactions is R(A) K R(B)ᵀ. The operations commute even for exact finite controls. At either end a sequence can be reversed up to common scale by changing the sign of v.
* Calibrate the analyzer by a half angle. Use u,v nearest to g cos(θ/2), g sin(θ/2) for integer precision g. The continuous-angle reference uses g = 0 as a code. The half angle, orientation conventions, real two-component state, and linear composition are inputs. Here g describes resolution, not an inferred universal rate of physical change.
* The detector assigns nonnegative, even work f(x) to a signed entry x, adds work over unresolved distinct alternatives and samples in proportion to work. A local observer sees a row or column total, divided by total work. The observer comparing both records sees the four normalized entries. The reference distribution is a joint law. A single uniform draw from it would need information about both settings. No mechanism for making that draw using only shared history and two strictly independent local decisions is supplied.
* With quadratic work the second endpoint multiplies every row's work by u² + v². Its action cancels from the first marginal. The transpose argument covers the other wing. For balanced inputs the correlations reduce to signed cosines in the continuum. An independent classical control uses a uniform shared direction and two sign decisions. Its correlation varies linearly with angular distance and saturates the chained local bound.

### Why test the square?

Normalize f(0) = 0 and f(1) = 1. Put (x,y) on one row and (1,0) on the other. Compare direct readout with a remote equal mixer (u,v) = (1,1). The reference row changes from one unit to two. Keeping the same local ratio requires

    f(x+y) + f(x−y) = 2 f(x) + 2 f(y).

Choose y = 1. The second difference is 2. Hence f(2) = 4, f(3) = 9 and induction gives f(k) = k² for all accessible integers. This implication uses unequal input rows, freedom to prepare them, a common response and an exact equal mixer. With only equal splits, f(2x) = 4 f(x) leaves alternatives such as the largest power of four at or below x². Balanced Bell pairs alone can hide a nonquadratic rule.

[Finite bounds](balance.py) relax the equality by a fraction ε of the right side. They optimize over nonnegative monotone work tables with levels through 224. Test equal inputs, y = 1, and all allowed splits separately. The two detector ratios use levels (5d,2d) and (7d,3d) for d = level/7. They give a CHSH score 82/29 with quadratic work. The nominal B directions are opposite with half-angle controls (5,±2). The A controls are identity and the equal mixer. The bounds treat each applied control as a specified integer operation. Scaling the same direction need not preserve a general nonquadratic readout. The sum of the independent extrema is an outer bound. The witness scores use one table for both ratios. Numerical linear programs with residual checks supplement the exact recurrence.

### When one detector setting is silent

The original seven-level equal-split jobs failed while writing their results at all six tolerances. The solver could put all the work at level 7. That maximizes the contrast for (7,3), but both work values for (5,2) then vanish. Dividing by their sum gave `0/0`. That table lies on the boundary of the relaxed constraints and cannot be rescaled to f(1) = 1. Keep its one-setting limit, weights and silent pair. Its joint score is explicitly `null`. Only tables with defined readings at both settings contribute to the witness scores. Strict JSON checks remain enabled.

There is an independent analytic check. Put A = 4(1 − ε) and B = 4(1 + ε). Every constrained doubling obeys A f(x) ≤ f(2x) ≤ B f(x). With positive f(1), the score S satisfies

    4(A−1)/(A+1) ≤ S < 4B²/(B²+1).

Both weight ratios f(5)/f(2) and f(7)/f(3) are at least A by monotonicity and doubling. The table (0, 1, A, A, A², A², A², A²) gives equality. For the upper end, f(5) ≤ f(6) ≤ B f(3) ≤ B f(4) ≤ B² f(2), while the second contrast is strictly below one. The table (0, 1, B, B², B², B³, B³, kB³) with k ≥ 1 approaches the upper end with gap 4/(kB+1). Every finite k gives two readings. The [regression](test_balance.py) checks the finite tables, the open endpoint and strict serialization. These bounds describe the chosen detector rule. They are independent of measured Bell scores.

### A detector can introduce a spurious signal

On an unequal source K = diag(3,1), compare all 64 × 64 angle pairs at control scale g = 32. The maximum change in a single detector's probability as the other detector changes setting, before count rounding, is

| Work | Largest change |
| --- | ---: |
| [Absolute amplitude](linear-evidence.json) | 0.16279 |
| [Square](square-evidence.json) | exactly 0 |
| [Absolute cube](cubic-evidence.json) | 0.16418 |
| [Fourth power](fourth-evidence.json) | 0.31843 |

These are predictions for constructed states. No experiment here has observed a remote signal. In the [g = 4, 32-angle diagnostic](tickets-evidence.json), allocating 16 integer counts by largest remainder over the four cells moves one marginal from 7/8 to 15/16. Rounding local totals first, then placing the joint count inside their allowed overlap, gives exactly zero change. This is a finite representation of a probability table. Repeated random experimental counts fluctuate separately. Neither rounding approach describes a material detector without further evidence.

## Empirical tests

[Input hashes](data/inputs.sha256) · [Data reader and alternative counts](source.py) · [Cross-apparatus predictions](transfer.py) · [Continuous quadratic run](quadratic-evidence.json) · [Integer g = 256 run](finite-evidence.json)

### NIST chained ion pairs

[Tan et al., journal article](https://tf.nist.gov/general/pdf/2796.pdf) · [Fig. 3](https://arxiv.org/pdf/1612.01618#page=4) · [Tables I–II](https://arxiv.org/pdf/1612.01618#page=8) · [Table III](https://arxiv.org/pdf/1612.01618#page=9)

The ions were moved and measured sequentially. This tests angle dependence with efficient detection. Delft supplies the separate spacelike protocol. For N settings per detector the chain sums the 2N probabilities of the undesired outcome, reversing the last pair. With ideal rotations the quadratic prediction is N[1 − V cos(π/(2N))]. A local response table cannot give a sum below one under the Bell assumptions. V between zero and one multiplies each correlation and represents apparatus visibility.

Use the black Be–Be plus series, blue Be–Be minus series, and orange Be–Mg series separately. Fit V at N = 2 independently per series. Preserve a required value above unity as a calibration failure even when subsequent predictions use the physical endpoint. The [angular profile](shape.py) also trains on N = 2 to 5 and holds out longer chains. It compares a fixed exponent 2 with a common fitted exponent from 1 to 4, allowing a separate V per series. The full-series fit is diagnostic. Gaussian refits use the plotted standard errors with independent noise or correlation 0.5 raised to the separation in N. These covariance models are assumptions. No released pointwise covariance is supplied by the plot.

The [quadratic run](quadratic-evidence.json) illustrates a shared-calibration issue. For the black curve N = 14 requires V ≥ 0.980548 and N = 11 requires V ≤ 0.979833 at twice the plotted error. Despite this, all 13 longer chains separately fall inside two errors after propagating the same N = 2 calibration uncertainty. The minimum joint width for the series is 2.335 standard errors. In [65,536 simulated series with independent errors](series-evidence.json), 8.40% show a gap at least this large. With assumed correlations [0.5](rho05-evidence.json) or [0.9](rho09-evidence.json) between neighbours the fractions are 5.40% and 1.29%. The [test](envelope.py) searches the whole series each time. It uses a visibility estimated from the full curve under the null. The check was motivated by the observed discrepancy. It cannot by itself establish a change of physical law.

**Inputs and conflicting totals.** Page 4 of the preprint was converted with `pdftocairo -f 4 -l 4 -svg`. [The extracted SVG strokes](data/tan-paths.txt) are the paths with RGB strokes and transform starting at 0.44574. Read both limits of each error bar from the vectors, calibrate against the seven labelled vertical ticks and check dot positions. Exclude the red confidence limit and grey reference points from the fitted observations. The N = 9 black result reproduces 0.296(12). Table II gives 0.2970 at N = 8. Use the caption formula for that table's uncertainties and retain the printed parenthetical digits. Table I's rounded BD + DB frequencies give 0.47478 at N = 3, compared with about 0.47320 in the blue graph. Preserve the two readings separately. Tables and graph points are checks on the same research programme, with no independent weighting for repeats.

In [Table III](data/six.csv) the four outcome cells for trial 50 disagree with the printed trial totals in four rows. The [archived audit](source-evidence.json) finds 1,361 trials, 1,334 wins and a 95% upper limit 0.32706 on the minimum local fraction using the cells. Both the total sample size and the bound match the journal independently of our model. Use those cells for the primary record. Enforcing the row totals instead gives 1,363 trials. Applying minimal corrections in either direction gives limits 0.31645–0.35684. Keep the 136,007 all-trial counts separate. They include the 50th trials and repeat the same setting within blocks. The published memory argument uses the preselected trials and assumptions about earlier operations in their blocks.

### Which data separate the rules?

The [completed transfer comparison](transfer-evidence.json) finds a degeneracy at Delft. After calibration, both the quadratic and fourth-power continuous models predict 240 wins in the second run. Those four angles probe only one absolute contrast. In the NIST black series, with a separate visibility determined at N = 2 for each alternative, the fourth power misses all 13 longer chains by the pointwise two-error criterion including calibration uncertainty. The quadratic response passes each separately, with the shared-calibration caveat above. The linear and local sign models already miss the N = 2 calibration.

The common exponent from the [full three-series profile](full-fit.json) is 2.005 with independent plotted errors. The scanned range within Δχ² = 3.841459 is 1.990 to 2.025. Each series has its own visibility. The [short-chain fit](short-fit.json) on N = 2 through 5 gives 2.040. On N ≥ 6, holding the exponent fixed at two gives smaller RMS errors than fitting it in all three series.

| Held longer chains | Quadratic RMS | Fitted power RMS |
|---|---:|---:|
| Be–Be plus | 0.0258 | 0.0593 |
| Be–Be minus | 0.0169 | 0.0263 |
| Be–Mg | 0.0188 | 0.0427 |

These are deterministic parts of the first simulated blocks. Use the complete reduction for the simulated tails and covariance sensitivity. The quadratic prediction reproduces ordinary quantum correlations for these measurements, so these results do not identify a unique physical origin.

### Delft and molecule pairs

Reuse the [archived Delft table](../delft-evidence.json) and the [molecular phase split](../README.md#molecule-pairs). Preserve herald signs, fit one visibility on the first Delft run and predict the two herald classes in the second. With integer scale 256 the prediction is 239.983 wins against 237, essentially matching the continuous 240. This transfer does not distinguish the proposed pair rule from conventional quantum mechanics.

The [molecular checks](molecular.py) keep the original three opposite-preparation controls and the same 20 and 17 held values. Test five controls and precision weights separately. Extract the readout phase and offset from the deposited SIM values only as a model-assisted diagnostic. Compare either correction alone, both, and neither. Limit the contrast to leave room for the offset. Keep reverse transfer, own-source fits and a shared visibility trained on both sources distinct. Intervals use twice the asymmetric errors on the controls and held values without claiming simultaneous coverage.

## Collection

[Plans and scores](jobs.json) · [Pilot jobs](pilots.json) · [Automatic comparison](joins.json) · [Snapshot of worker assignments](node-status.csv)

**Completed on 20 December.** D2 ran the four regression checks, all six replacements, the [108-point reduction](balance-evidence.json) and the [joint assessment](review-evidence.json). With exact doubling on seven levels the lower endpoint 2.4 is attained. The upper endpoint 3.764705882… is only a limit. With 112 levels both the exact adjacent and all-split constraints recover 82/29 within numerical precision. The failed historical jobs remain visible in the snapshot. Their replacements completed, and no grid points are missing.

The [six replacement jobs](interim.json) at `3fb06d8` retain the original grid and tolerances. The [new reduction](jobs.json) at `f31d061` requires those six IDs and the 102 successful controls from `ed70273`. The original failed runs, blocked reduction and blocked assessment remain in the history. Use the replacement assessment at `8fd2cbc` below. The [joint assessment](review.py) checks six reductions, six control packets and their revisions, then compares independently derived calibration bounds. It also runs two interval tests. Numerical experiments and replays belong on Brain, D1 and D2 through the scheduler.

```sh
python3 -S -m foundations.local_dynamics.entanglement.connectivity.workers
python3 -S -m rip_queue.client status d351c30480d042208858d4287b7cc9a1
python3 -S -m rip_queue.client status 5a846e60e78c4a46a2d041ace7c83546
python3 -S -m rip_queue.client status 2c26be0cee18497dba9a187fe2803df1
python3 -S -m rip_queue.client fetch 2c26be0cee18497dba9a187fe2803df1
```

Look for `build/brain-compute/results/2c26be0cee18497dba9a187fe2803df1.json` after completion. Read the underlying signed residuals before attributing a difference to physics. Keep the [earlier three-qubit detector test](../README.md#completed-comparison) as a separate control.
