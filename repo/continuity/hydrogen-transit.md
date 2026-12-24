# Does an outgoing electron keep a single phase?

**Later handoff.** The 398-condition fit and job list below describe the earlier search. Continue with the [1,038-condition fits and their reserved orbital test](hydrogen-coherence.md#first-reserved-two-orbital-result) and [collection commands](hydrogen-coherence.md#resume-from-the-compute-hosts).

**14 December 2026.** A mixture of two kinds of return reproduces 398 nominal hydrogen comparisons. It loses 26 of the 128 priority angular comparisons in a narrow beam test. A different set of weights can give stable angles but fails at lower energies. We have no common explanation of both results yet.

[Physical proposal](../../foundations/five_dimensional_model/hajduch_in_plain_words.md) · [Earlier geometry study](hydrogen-geometry.md) · [Measured data, uncertainties and standard predictions](hydrogen-approach-grid.json) · [Original calibration and angular detectors](hydrogen-resolved.md)

## What the experiment can tell us

Imagine striking a small region of hydrogen and watching the light it sends back. If a returning ripple always covers exactly the same distance at exactly the same speed, repeated returns can reinforce one another sharply. If the detector cannot distinguish several nearby exit energies, their phases can partly cancel. The question is whether the amount of cancellation follows from the material or merely from our numerical representation of those exits.

The most sensitive prediction had come from a triplet wave of angular momentum J = 13. Changing the numerical description of that wave alone removes the sharp feature. On the 36-orbital target, adding one p orbital reduces the change in the complex 2s exit amplitude by a factor of about 10,170. It also brings the predicted 140° 2s/2p ratio below the lower edge of the original band. Adding p orbitals to the other target puts that ratio above the upper edge. Changing the overall gain cannot resolve opposite errors.

**All off-centre comparisons below reuse the nominal 54.4 eV bands.** No additional measurements or beam probability distribution were supplied. The two targets approximate the same atom. A repeated condition, a numerical approximation and a fitted coefficient do not contribute independent observations. A pass here means that a count ratio falls between the original printed or reconstructed limits. Errors are signed, in units of the allowed width on the relevant side of the observation. The [standard reference and the original failures](../../quantum/electron_current/collision_light/response/README.md) remain unchanged. No change was made to the simulator's default physical law.

## What moved the original prediction?

The [frozen 45-component solution](hydrogen-geometry-holdout.json) assigned 0.4572% of encounters to the sensitive path of rule 59516. For this branch compare 54.3943 and 54.3944 eV. The drift is the absolute change of its complex triplet 2s amplitude correction. For the detector replace the entire J = 13 bare and returning visible column in **both** spins and all 85 paths. Retain the parent Born completion, detector, other partial waves through J = 112 and the integrated normalization with the corresponding J = 13 correction. The detector columns give the mixed 140° ratio. Its observation is 2.17 with band 1.92–2.42 and reference 2.10.

| Parent and change at J = 13 | Drift | 54.3943 eV | 54.3944 eV |
|---|---:|---:|---:|
| 34 unchanged | 8.95 × 10⁻⁷ | 2.39270 | 2.41316 |
| 34 plus one p | 8.10 × 10⁻⁷ | 2.44029 | 2.46383 |
| 34 plus two p | 8.27 × 10⁻⁷ | 2.46924 | 2.48786 |
| 34 without f | 8.70 × 10⁻⁷ | 2.41672 | 2.43712 |
| 36 unchanged | 0.106812 | 2.05258 | 2.34529 |
| 36 plus one p | 1.05 × 10⁻⁵ | 1.67197 | 1.67112 |
| 36 plus two p | 2.64 × 10⁻⁶ | 1.66556 | 1.66344 |
| 36 plus one s | 0.002695 | 1.63455 | 1.63236 |
| 36 plus one d | 0.000471 | 1.71800 | 1.71710 |
| 36 plus seven f | 0.001805 | 1.66274 | 1.66172 |
| 36 plus one each s, p, d | 9.85 × 10⁻⁶ | 1.62593 | 1.62370 |
| 36 plus two each s, p, d | 1.45 × 10⁻⁶ | 1.72386 | 1.72351 |

The [matched energy windows](hydrogen-transit-window.json) group positive orbital energies by physical energy and angular momentum. At 54.3943 eV, the smallest singular value of the triplet return equation changes from 0.0002864 to 0.03176 and 0.07385 in the two p refinements of 36. The squared share of its right singular vector on p levels between 0.1 and 0.2 Hartree falls from 52.81% to 27.13% and 1.40%. Changing only that interval's propagation phases gives an amplitude change of 0.05116, changing the rest gives 0.03925, changing all gives 0.10516. These interventions interact nonlinearly. Neither a sole responsible orbital nor convergence of the whole atom follows. The [first detector substitutions](hydrogen-transit-hybrid.json), [additional windows](hydrogen-transit-more-window.json) and [additional substitutions](hydrogen-transit-more-hybrid.json) preserve the adverse results.

## The proposed finite process

A region stores the [previous coherent model's](hydrogen-resolved.md) two spin columns, open exits, launch shape and reflection law. An encounter selects one path geometry shared by all its sectors. A one-way passage of length L now multiplies an exit by q exp(iφ), on top of its resolved propagation phase. Each leg can leave an orthogonal record labelled by leg, spin, J and exit. The detector adds the coherent intensity and released power (1 − |q|²) times the inside intensity on each leg. Magnetic projections of the same exit retain their angular relations. Separate encounters contribute counts, then their summed numerators and denominators form the observed ratios. This bookkeeping assumes that the unresolved part leaves permanently into distinguishable records. Conservation alone cannot establish that assumption.

The [14 alternatives](../../rip_queue/transit_rule.py) use atomic units. Let σ be the rms radial displacement from the signed launch envelope squared. Let v be the relativistic group speed for that exit, K its kinetic energy, ε the residual orbital energy, ε₊ its nonnegative part and v₊ the speed corresponding to ε₊. The choices below are hypotheses about a finite region. A speed limit alone leaves them undetermined.

* Use the coherent control or an exponential waiting response (1 − iKσ/v)⁻¹. Four stages give (1 − iKσ/(4v))⁻⁴. Test its one-stage phase or modulus alone and a σ/c time in place of σ/v.
* Restrict the delay to positive residual energies using ε₊σ/v, retain its modulus alone, or allow escape with amplitude exp(−Lv₊/(2vσ)).
* Within each orbital angular momentum, place boundaries midway between positive levels, starting at zero and extending the last half-spacing. For a single positive level use twice its energy for the upper boundary. A uniform spread of width Δ centred on the representative energy gives the real amplitude sin(x)/x with x = ΔL/(2v). Test the full, half and quarter widths. The equal-variance Gaussian gives exp(−x²/6). The exponential loss control gives exp(−x/√12). Bound levels keep unit amplitude in these variants.

The width prescription uses the spacing as a scale. It does not integrate a physical continuum, move the representative energy to the bin centre or truncate the distribution at threshold. It approximates the phase locally by its first derivative and treats the two legs as separate transfers. The widths can shrink as orbitals are added. A physical replacement needs an independently determined energy resolution or material correlation time.

## Equal comparisons and reserved checks

Keep the previous launch strengths from the 25 excitation readings at 100 eV on the 34-orbital target. Keep the 12-, 34- and 36-orbital controls, the 54 eV panel, both 54.4 eV detector reductions, all 21 signed phase readings at 16.5 eV, the Fletcher reversed and combined reductions and the separate 3.2 eV bracket. The [original weights](hydrogen-transit-panel.json) lose at least one nominal check under every changed response. Even reweighting those same 45 components fails on the 826 conditions in each of the 14 cases.

The [larger search](hydrogen-transit-score.json) takes 102 distinct previously selected launch and law combinations times five geometries. These are fixed, two, three or five full-extent moment samples and the centres model. There are 510 candidates for each response. One nonnegative distribution normalized to one applies across all angles, energies, targets and spins. A negative exclusion is checked directly by summing nonnegative multiples of lower margins N − lo D and upper margins hi D − N for every candidate. A strictly negative maximum excludes every mixture of that finite list. These numerical checks require positive denominators and cover only the tested library.

* The 314 nominal conditions contain 128 angular comparisons, 154 other excitation and elastic checks and 32 spin checks. The simulated 1:2:1 count averages at ±10 and ±25 meV add 128 each. Adding both targets at 54.3944 and 54.3943 eV gives 826. Both energies have now been used in fitting.
* Six rules fit all 826. Freeze their weights. The [orbital checks](hydrogen-transit-robust.json) add 512 comparisons from the two p refinements, both energies and both targets. The [third energy](hydrogen-transit-compare.json) was omitted from those fits. The [dense replay](hydrogen-transit-audit.json) solves the internal linear system directly, reconstructs the projection and counts from raw waves and checks all previously fitted controls. The 570-condition replay differs by at most 2.04 × 10⁻¹⁰ in signed widths. The fresh-energy replay differs by at most 1.48 × 10⁻¹⁰. Maximum exit flux defect in the dense control replay was 1.67 × 10⁻¹¹. These are numerical consistency checks. They do not bound orbital truncation.

| Frozen response | Components | J = 13 checks / 512 | 54.3945 eV / 64 | 140° at 54.3945 eV | ±50 meV / 64 | 16.5 eV / 30 | Third shell / 20 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Coherent | 39 | 482 | 63 / 57 | 2.1052 / 2.8763 | 44 / 58 | 12 / 21 | 7 / 8 |
| Positive-energy modulus | 36 | 491 | 63 / 64 | 2.2974 / 1.9297 | 50 / 59 | 17 / 19 | 8 / 8 |
| Uniform | 26 | 512 | 64 / 64 | 2.2480 / 1.9266 | 51 / 58 | 19 / 21 | 6 / 8 |
| Half-width uniform | 37 | 512 | 64 / 64 | 1.9777 / 2.0187 | 53 / 58 | 17 / 19 | 7 / 8 |
| Gaussian | 28 | 512 | 64 / 64 | 2.2554 / 1.9373 | 54 / 57 | 18 / 24 | 8 / 8 |
| Exponential loss | 30 | 508 | 64 / 64 | 2.2131 / 1.9314 | 57 / 58 | 17 / 17 | 6 / 8 |

Paired entries are 34 / 36. At the [next 36-orbital point, 54.394 eV](hydrogen-transit-next.json), the full-width variant misses at 60° and 140° with the latter at 1.91832. Half-width and Gaussian keep all 64 with 2.00834 and 1.93345 respectively. Keep the other target pending.

**The size of the library changes the interpretation.** In 510 choices the coherent response fails even after refitting the orbital checks. In [58,860 choices](hydrogen-transit-pool.json), 45 coherent components fit 1,338/1,338. That distribution gives 64 / 63 at the third energy with a 60° miss of 0.78781 against 0.790–0.984 on 36. A distribution fitted after only the first p refinement gives 64 / 64 there and 510/512 on the two refinements together. A sharp feature can be avoided by changing which paths are populated. The data have yet to select a unique loss mechanism.

## Can one process also explain the lower energies?

Add the 30 priority comparisons at 16.5 eV and 12 at 30 eV on each target to the original 314 nominal conditions. The [low-energy reconstruction](hydrogen-transit-low.json) retains all 37 and 13 observations per target including the reference failures. Each of the six rules by itself can fit the 16.5 eV priority data alone. In the 510-candidate library every one fails when the original 314 are added. This conflict already occurs before imposing the hypothetical beam offsets. Three variants can add 30 eV alone to the 826 earlier conditions.

Allow a different return type per encounter. The [joint fit](hydrogen-transit-joint.json) and [independent replay](hydrogen-transit-union.json) give **398/398 nominal conditions using 44 encounter weights**. Adding the ±10 meV folds to these 398 excludes every combination of all six in this library. Omitting the 30 eV constraints allows the ±10 meV folds but the ±25 meV folds still fail.

[Exactly one of the 15 pairs](hydrogen-transit-pairs.json) fits the 398. It gives [a second dense replay](hydrogen-transit-duo.json) with 38 components, of which 41.0055% of the probability retains a coherent phase and the rest uses uniform energy averaging. The mixture weights were fitted to these observations. The calibration strengths were held fixed. The largest signed magnitude is 0.999971 accepted widths, and the change on replay is at most 2.02 × 10⁻¹⁰. The numerical margin is real but small. The 398 include training data and multiple reductions of overlapping measurements. There is no independent statistical significance attached to the number 398.

| Nominal reading at 54.4 eV | Band | Standard, signed error | 34, signed error | 36, signed error |
|---|---:|---:|---:|---:|
| 140° 2s/2p | 1.92–2.42 | 2.10, −0.280 | 2.19357, +0.094 | 1.99028, −0.719 |
| 20° normalized 2p | 0.413–0.429 | 0.414, −0.875 | 0.419924, −0.135 | 0.413005, −0.999 |
| 70° normalized 2p | 0.00199–0.00259 | 0.00241, +0.400 | 0.00258994, +1.000 rounded | 0.00255281, +0.876 |

On the entire 54.4 eV panel this pair keeps 87 / 84 of 106. It keeps only 8 / 8 of 20 third-shell results. At ±10 meV it keeps 50 / 52 of 64, at ±25 meV 50 / 34. At 54.3945 eV its 140° ratios are 1.61463 / 1.46838. The original six-type fit at that point gives 1.50507 / 1.40797. Neither is a stable explanation of the angular data.

**What determines which encounters retain their phase?** Giving each launch the same probability of using uniform averaging fails for all probabilities between zero and one in the selected library. On each half of that interval every candidate varies affinely between endpoint counts. Even the larger set permitting arbitrary nonnegative mixtures of endpoint counts fails. The two maximum signed combinations are −0.002708 and −0.000265 in the chosen normalization. [All 52 other choices](hydrogen-transit-switch.json) fail when the return is fixed by one of 21 launch or reflection properties, one of five geometry indicators, or their complements. These are exclusions of specified choices. Their magnitudes are not likelihoods.

The [58,860-entry coherent calculation](hydrogen-transit-expand.json) also excludes the 398 nominal conditions. Its weighted sum uses 50 bounds from 16.5, 30, 54, 54.4 and 100 eV, with maximum −0.0008551. This test includes the zero-strength solution. The two-type comparison at this larger scale is running. Distinguish the question of which counts are possible from the physical derivation of the weights.

## Next comparison and running calculations

On all three machines the calculation root is `/var/lib/rip/pattern-4d14c8c`. These jobs run as transient systemd services in `rip.slice`. The dashboard's ordinary queue count can omit them. No host cap or thermal guard was changed.

* Brain's `rip-transit-basis-1214` and `rip-transit-read-1214` compute and score 12 J = 13 substitutions at both energies. The second archive above covers 20 of 24 waves. Both all-orbital refinements of 34 are pending in that snapshot.
* Brain's `rip-transit-full-1214` computes all 113 partial waves for 34 and 36 with one and two additional p orbitals at 54.4, 54.3943 and 54.3944 eV. The detector reconstructs the Born terms, angular amplitudes and integrated 2p counts for each whole atom. The p changes leave the bound target prescription in place. Demand stability across both atoms before interpreting a narrow feature.
* D1 and D2 continue `rip-geometry-beam-1214` on 34 and 36 respectively. On each host `rip-transit-predict-1214` evaluates the six frozen 826-condition fits once all 113 waves are present. Its wait limit is 48 hours. The calculation checkpoints survive a stopped watcher. The older geometry forecasts remain separate.
* Brain's `rip-transit-library-1214` covers 320 launch groups. [The large calculation](../../rip_queue/transit_library.py) checks the selected pair against all eligible coherent and uniform alternatives, reproduces the small pair before fitting, then tries 398, 526, 654 and 910 conditions and tests a shared probability. The two-type combinations have 117,720 entries including the bare control in both sets. Preserve each exclusion and replay any feasible weights with the dense solver. A common probability is a separate hypothesis from a fraction measured after fitting.

The next physical test should make the unresolved energy width independent of orbital spacing. Keep the low-energy and spin comparisons fixed. One possibility is to integrate a single positive residual energy over a complete outward and return path, preserving its phase correlation between legs. Compare that with independently released records on the two legs and with exact propagation at fixed energy. Use a separately calibrated packet preparation to set the width. A return that depends on a chosen basis spacing cannot by itself identify a physical clock or a universal law.

### Reproduction

Use the [previous wave and library prerequisites](hydrogen-geometry.md#reproduction-and-continuing-calculations). The detector checks require the archived source wave files and their recorded hashes. The broad search needs all 320 geometry joint and control files. Use the complete geometry reproduction directory or copy the remote directories before running those two commands. Keep the initial four p pairs separate when reproducing the first window manifest. Here `beam` contains both complete targets at 54.3943, 54.3944 and 54.3945 eV. Copy complete new waves into the same directory for later forecasts. The numerical modules take the local exclusive reservation when invoked in the container.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=build/hydrogen-collision-response/env/bin/python
live=build/brain-compute/approach-b544bcd/final/live
extra=build/brain-compute/finite-flight-1214/extra
fits=build/brain-compute/resolved-1214/nodes
geo=build/brain-compute/geometry-1214
beam=$geo/beam
out=build/brain-compute/transit-reproduction
mkdir -p "$out"/{first,pred}
common=("$live" "$extra" "$fits" "$beam")
"$py" -Bm rip_queue.transit_panel "${common[@]}" "$out/panel.json"
"$py" -Bm rip_queue.transit_sweep "${common[@]}" "$out/nodes" 2
"$py" -Bm rip_queue.transit_score "${common[@]}" "$out/nodes" "$out/panel.json" "$out/score.json"
"$py" -Bm rip_queue.transit_basis "$out/refine" 2
cp "$out"/refine/parent-*-p[12]-*.npz "$out/first/"
"$py" -Bm rip_queue.transit_window "$beam" "$out/first" "$out/window.json"
"$py" -Bm rip_queue.transit_hybrid "$beam" "$out/first" "$out/window.json" "$out/hybrid.json"
"$py" -Bm rip_queue.transit_window "$beam" "$out/refine" "$out/more-window.json"
"$py" -Bm rip_queue.transit_hybrid "$beam" "$out/refine" "$out/more-window.json" "$out/more-hybrid.json"
"$py" -Bm rip_queue.transit_robust "${common[@]}" "$out/first" "$out/nodes" "$out/score.json" "$out/hybrid.json" "$out/robust.json" 36-54.3945
"$py" -Bm rip_queue.transit_audit "$fits" "$extra" "$out/score.json" "$out/audit.json"
"$py" -Bm rip_queue.transit_low "${common[@]}" "$out/nodes" "$out/score.json" "$out/audit.json" "$out/low.json"
"$py" -Bm rip_queue.transit_joint "${common[@]}" "$out/nodes" "$out/low.json" "$out/joint.json"
"$py" -Bm rip_queue.transit_pairs "${common[@]}" "$out/nodes" "$out/joint.json" "$out/pairs.json"
"$py" -Bm rip_queue.transit_switch "${common[@]}" "$out/nodes" "$out/pairs.json" "$out/switch.json"
"$py" -Bm rip_queue.transit_union "$fits" "$extra" "$beam" "$out/joint.json" "$out/union.json"
"$py" -Bm rip_queue.transit_union "$fits" "$extra" "$beam" "$out/joint.json" "$out/duo.json" --pairs "$out/pairs.json"
# The complete count libraries are stored on Brain.
remote=/var/lib/rip/pattern-4d14c8c/results
for part in joint controls; do
  rsync -aq "brain:$remote/geometry-$part/" "$out/$part/"
done
wide=("$live" "$extra" "$out/joint" "$fits" "$out/controls" "$geo/price.json")
"$py" -Bm rip_queue.transit_pool "${wide[@]}" "$beam" "$out/refine" "$out/robust.json" "$out/pool.json"
"$py" -Bm rip_queue.transit_expand "${wide[@]}" "$out/low.json" "$out/expand.json"
for n in 34 36; do
  "$py" -Bm rip_queue.transit_predict "$beam" "$fits" "$out/score.json" "$out/pred" "$n"
done
"$py" -Bm rip_queue.transit_compare "$beam" "$fits" "$out/pred" "$out/score.json" "$out/pool.json" "$out/robust.json" "$out/compare.json"
"$py" -Bm rip_queue.transit_library "${common[@]}" "$out/library" 1 "$out/pairs.json"
"$py" -Bm rip_queue.transit_full "$out/full" 2
"$py" -Bm rip_queue.transit_predict "$out/full" "$fits" "$out/score.json" "$out/pred" 0
"$py" -Bm unittest rip_queue.test_transit_{audit,basis,compare,expand,full,hybrid,joint,library,low,pairs,panel,pool,predict,receipts,robust,rule,score,sweep,switch,union,window}
```

Collect new checkpoints separately from the original reports.

```bash
remote=/var/lib/rip/pattern-4d14c8c/results
dest=build/brain-compute/transit-1214/update
mkdir -p "$dest"/{pred,beam,read,refine,full,library}
for host in brain brain-d1 brain-d2; do
  rsync -aq "$host:$remote/transit-predict/" "$dest/pred/"
  if test "$host" != brain; then
    rsync -aq --exclude='*.tmp' "$host:$remote/geometry-beam/" "$dest/beam/"
  fi
done
for pair in read:read basis:refine full:full library:library; do
  rsync -aq --exclude='*.tmp*' "brain:$remote/transit-${pair%:*}/" "$dest/${pair#*:}/"
done
```

230 numerical tests passed with the previous studies included. The 116 targeted hydrogen and parity tests and 956 simulator tests passed. The ideal and stage-survival measurement and parity commands returned status 1 for the recorded discrepancies. All four outputs were byte-identical to the previous run.
