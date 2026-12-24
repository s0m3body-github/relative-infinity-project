# Which parts of the hydrogen collision must retain a phase?

**Latest handoff.** The [first reserved two-orbital result](#first-reserved-two-orbital-result) breaks both 1,038-condition fits. [Resume from the compute hosts](#resume-from-the-compute-hosts) before running any search below.

**14 December 2026.** The most informative change was to recompute the detector after adding one p orbital to the entire 36-orbital target. Six previously successful models all lost the normalized 20° signal. Changes in the outgoing return at J = 4–7 account for much of the loss. At 140° the different partial waves largely cancel, so a good backward ratio can hide an incorrect forward distribution.

[Author’s proposal](../../foundations/five_dimensional_model/hajduch_in_plain_words.md) · [Experimental inputs and independent standard reference](../../quantum/electron_current/collision_light/response/README.md) · [Previous phase models](hydrogen-transit.md) · [First-priority register](../../synthesis/counterexamples/README.md#first-priority-for-research)

## What was measured and what was simulated

Keep the previous launch strengths calibrated to the 25 original 100 eV excitation readings on 34. Use both absolute scales, both 100° reductions, all 21 signed phase readings at 16.5 eV, the 54 eV panel, all five reversed and combined Fletcher settings, the separate 3.2 eV bracket and the 12-, 34- and 36-orbital controls. Retain the 20° 2s count and the original failures in the [detector audit](../../quantum/electron_current/collision_light/response/distorted_return/data/williams-detector-audit.json). The new calculation uses the previous angular and integral reductions. No experimental widths or gains were changed.

* The 398 nominal conditions comprise 64 of the 106 angular and integral measurements at 54.4 eV on each main target, 154 other excitation and elastic checks, 32 spin checks, and 30 of 37 readings at 16.5 eV plus 12 of 13 at 30 eV on each main target. These include the training data. The complete readouts retain the other readings.
* Fold numerator and denominator separately with weights 1:2:1 at offsets ±10 and ±25 meV from 54.4 eV. This gives nested totals of 526 and 654. Requiring the same bands at both 54.3943 and 54.3944 eV gives 910. A full additional p orbital on 36 at 54.4 eV adds 64 for 974. The 34 plus one p target was reserved at that stage and then entered the 1,038-condition fit. Both two-p expansions, the 54.3945 eV point and the ±50 and ±100 meV folds stayed outside that fit.
* Only the original energy and detector settings supply measurements. The folds and extra energies probe numerical sensitivity. The orbital spaces approximate the same atom. These totals count correlated constraints, with no interpretation as independent observations. Signed errors below are in units of the allowed width on the corresponding side of the measured value. Reusing the 54.4 eV bands nearby does not supply a beam distribution.

## What moved when the atom was enlarged?

The [completed wave comparison](hydrogen-coherence-window.json) and [J = 13 substitutions](hydrogen-coherence-hybrid.json) finish the 24-wave test of the previous 45-component solution. On 34, adding one of each s, p, d gives a drift of 2.778 × 10⁻⁶ in the selected complex amplitude between 54.3943 and 54.3944 eV. Adding two of each gives 8.663 × 10⁻⁷. The corresponding 140° ratios are 2.41436 / 2.43264 and 2.52385 / 2.53384. The second refinement misses both. The 36 target moved in the opposite direction in this substitution experiment.

The [whole atom](hydrogen-coherence-36-p1-54.4.json) includes J = 0 through 112, the full open columns of both spins and a recalculated Born completion, magnetic amplitudes and integrated 2p flux. The added response acts at J = 1 through 16. The following six frozen distributions were fitted on the previous 826 conditions, which omitted the 84 lower-energy comparisons.

| Return | Priority passes / 64 | 20° normalized 2p | 140° 2s/2p |
|---|---:|---:|---:|
| Coherent | 50 | 0.40926 | 2.70563 |
| Free spread | 58 | 0.40783 | 2.31289 |
| Uniform cell | 54 | 0.41052 | 2.47015 |
| Half cell | 59 | 0.41019 | 2.41053 |
| Gaussian | 62 | 0.41174 | 2.33929 |
| Exponential | 62 | 0.41286 | 2.48305 |
| Observed band | | 0.413–0.429 | 1.92–2.42 |
| Standard reference | | 0.414 | 2.10 |

The [forward decomposition](hydrogen-coherence-forward.json) assigns each partial amplitude the real part of its change times the conjugate of the sum of the two total amplitudes. Keep the fixed background, bare low waves and added returns separate. For a ratio R = N/D the exact contribution is (ΔNⱼ − mean(R) ΔDⱼ)/mean(D), with arithmetic means over the two targets. Sum intensities over spin, magnetic components and fitted encounters before taking ratios. This symmetric attribution includes interference. It is not a measurement of an individual path.

The directional 2p intensity falls 0.92–2.28% while its integrated normalization falls 0.54–0.94%. Moving the numerator alone loses 20° in all six. Moving the denominator alone keeps all six. The returning amplitudes account for 74–92% of the net change. The largest combined contribution is J = 4 or 6 in every case. The [backward decomposition](hydrogen-coherence-backward.json) has much stronger cancellations. The coherent ratio rises from 2.38650 to 2.70563, with J = 9 contributing +1.12571 and J = 6 contributing −0.47195. No single J = 13 adjustment addresses both effects.

Only half cell keeps 64 on [34](hydrogen-coherence-34-base-54.394.json) and [36](hydrogen-transit-next.json) at 54.394 eV. On 36 the coherent response gives 62 and 60 passes at [54.395](hydrogen-coherence-36-base-54.395.json) and [54.396](hydrogen-coherence-36-base-54.396.json) eV. The five other responses keep 64 at both.

## A local energy exchange independent of orbital spacing

A region carries the previous finite launch envelope, open two-electron exit amplitudes, spin and angular labels, and a record of energy sharing. Neighbouring passages transmit phase over a chosen finite path. A detector sums indistinguishable amplitudes within one record and adds intensities across distinguishable records. These are assumptions about a collision. They supply no derivation of the general computational clock or the gravitational potential.

The [new rule](../../rip_queue/coherence_rule.py) gives a positive residual energy ε and outgoing kinetic energy K a common coordinate z. In atomic units set b = max(0, min(ε, K, S)). During the passage use ε + bz and K − bz. This conserves the sum, keeps both energies nonnegative in the continuum and leaves bound levels unchanged. Use p(K) = √(K(2 + K/c²)) and one-way phase Lp(K − bz). The unshifted waves, external open set, amplitudes at contact and couplings are held fixed. This is a phase perturbation inside the encounter. Exact zero outgoing energy at the limiting split is a mathematical boundary case.

The [spectroscopic scales](../../quantum/electron_current/collision_light/response/distorted_return/encounter-energy.md) give three trial half-widths. Use the Balmer α gap divided by 2π or by 2 and the Lyman α gap divided by 2, respectively 0.300591, 0.944336 and 5.099413 eV. The choices of multipliers, cap, probability distribution and path correlation are hypotheses. No independent continuum packet width has been measured here. In particular these widths do not describe the 54.4 eV electron gun.

* **Shared** draws one z for the entire encounter across sectors, spins, exits, both legs and repeated returns. Solve the coherent feedback at that z, then average the observed counts.
* **Renewed** averages the one-way complex amplitude for each leg. Power outside the retained amplitude is released into separate records indexed by leg, spin, exit and J. Retain its intensity in the outgoing detector. This is a specific choice of record distinguishability.
* Compare equal masses at z = ±r with a uniform distribution on [−1, 1] sampled by Gauss–Legendre quadrature. Zero spread is the coherent control. The small library has 102 previously selected launch and reflection combinations times five path geometries. One normalized nonnegative mixture applies to all observations. Fitted encounter weights remain free parameters.

### What the fits select

For each lower or upper limit use N − lo D or hi D − N with positive denominator D. A nonnegative weighted sum with strictly negative maximum over all tested entries excludes every mixture of that finite list. These numerical bounds have arbitrary normalization. The signed detector comparisons are the appropriate quantities to compare across fits.

The [endpoint search](hydrogen-coherence-score-pair.json) has 3,570 entries after removing the duplicate zero-width response. Each of the seven individual responses fails the 398. Fixed energy plus either form of the largest width reaches 526. Both the shared-only and renewed-only pools fail 654. Combining both reaches 910 with 44 weights. The largest signed magnitude is 0.99999513. A [single renewal probability](hydrogen-coherence-fraction.json) common to all launches and scales fails over the entire interval. On [0, 0.5], [0.5, 0.75] and [0.75, 1] even arbitrary mixing of the endpoint columns fails, with maxima −0.000660, −0.000607 and −0.000905. Each fixed probability interpolates counts linearly within its interval.

The [direct phase replay](hydrogen-coherence-edge.json) computes the shifted momentum from the kinetic energy before taking the square root. A phase computed by adding a momentum difference to the old phase leaves a tiny remainder at zero momentum. That changes the signed scores by up to 3.982 × 10⁻⁶, largest at 140° on 34 in the ±25 meV test. The [independent dense solve](hydrogen-coherence-dense.json) agrees with direct phases to 2.01 × 10⁻¹⁰ in signed widths. Maximum flux defects were 2.03 × 10⁻¹³ for direct phases and 3.51 × 10⁻⁹ for the dense solver. All three keep the 910. Moving r from 1 to the previous representable double already leaves only 905. At r = 0.9999, 0.99, 0.9 and 0.5 the frozen weights retain 832, 858, 781 and 808. The smallest perturbation is a conditioning test subject to rounding, not a physical resolution claim.

At 54.4 eV the endpoint fit gives 140° ratios 2.21800 / 2.29380 and normalized 20° values 0.420436 / 0.414122 on 34 / 36. It retains 88 / 85 of all 106 and 6 / 7 of the 20 third-shell checks. At 54.3945 eV it keeps 61 / 59 priority entries and predicts 2.39669 / 2.50558 at 140°. The wider folds keep 48 / 51 at ±50 meV and 34 / 43 at ±100. On the enlarged 36 target it retains 48, with 20° at 0.411840. At [54.396 eV on 36](hydrogen-coherence-new-36-base-54.396.json) the 140° ratio is 2.10063 but six other priority entries fail.

The [four](hydrogen-coherence-score-4.json), [eight](hydrogen-coherence-score-8.json) and [sixteen](hydrogen-coherence-score-16.json) point uniform approximations each exclude the 398 even with refitting. Applying the endpoint weights gives 749, 784 and 768 of 910. The [joint numerical test](hydrogen-coherence-uniform.json) finds one exclusion valid for both 4 and 8. Allowing 8 and 16 to be mixed gives a 50-component fit. This last operation varies the integration algorithm by encounter. It shows sensitivity to numerical sampling and carries no physical credit. No bound on the exact uniform integral follows.

The [interior search](hydrogen-coherence-interior.json) recomputes all candidates with direct phases. At fixed r = 0.5 the nominal set fails. At each of 0.9, 0.99 and 0.9999 it fits 526 but fails 654. Requiring the extra p orbital in the same fit excludes the ±25 meV set for every radius including 1. A [dense example at 0.9](hydrogen-coherence-mobile.json) keeps the 590 conditions through ±10 meV including the extra orbital. At 54.3945 eV its 140° ratios are 2.76778 / 1.56807, failing on opposite sides.

[Mixing radii](hydrogen-coherence-pool.json) changes that conclusion for the original targets. The 0.5, 0.9 and 0.99 pool fits all 910 with 56 weights. Adding 0.9999 also permits a fit. Both pools still fail the enlarged set through ±25 meV. Requiring one unchanged set of weights to work separately at 0.9 and 0.99 already fails at the enlarged nominal level. The 0.99 and 0.9999 pair survives through ±10 meV. Thus an exact zero is dispensable for the fit to the original targets.

The [56-component replay](hydrogen-coherence-combined.json) independently verifies that statement to 2.02 × 10⁻¹⁰ in signed widths. On the enlarged 36 target, the same mixture gives 49/64 with a ratio of 2.72527 at 140°. [Order 32](hydrogen-coherence-score-32.json) also excludes the 398 for the uniform distribution and keeps 769/910 for the frozen endpoint weights. The [16 and 32 joint test](hydrogen-coherence-uniform-32.json) permits 47 components when either order can be chosen for each event. This again leaves numerical convergence open.

### Uniform energy integration at 64 points

Brain finished this separate calculation at **22:11 UTC on 14 December 2026**. [Order 64](hydrogen-coherence-score-64.json) keeps 765/910 with the earlier endpoint weights. Even after refitting, the maximum weighted margin for the 398 nominal conditions is −0.001602. The exclusion at order 32 alone fails on one order-64 entry, so it cannot be reused unchanged. A [new joint exclusion](hydrogen-coherence-uniform-64.json) gives a maximum of −0.001438 over the union of both orders. This rules out every mixture in that finite test, including mixtures that vary the order by encounter.

The margins use arbitrary normalization. Neither establishes a bound on the exact uniform integral. To extend this result, bound the integration error in the weighted combinations of counts used in the joint exclusion. Keep this small energy-sharing library separate from the larger orbital-spacing model used for the 1,038-condition fits.

## A stronger control from the earlier orbital-spacing model

The [large library](hydrogen-coherence-library.json) has 58,860 eligible choices including the bare control for each of the coherent and uniform-cell responses. It uses the original [continuum cells and first-order phase approximation](hydrogen-transit.md#the-proposed-finite-process). In this library a single 50% chance of using the cell response can already fit 398. The previous failure of a common probability in the small library depended on its restricted launches. The all-coherent control still [fails 398](hydrogen-transit-expand.json). The choice of available launch laws is consequential.

The [independent replay](hydrogen-coherence-compare.json) confirms 910/910 for 43 uniform-cell components and 52 mixed components. Neither used the new 36 plus one p orbital. They score 61 and 60 of 64 on it. Both keep the 140° ratio. Both lose the normalized 20° count (0.412418 and 0.412656 against 0.413–0.429) and the Williams integral (2.54270 and 2.53763 against 2.55–3.03). The uniform-cell fit also gives 7.34920 for the summed 10° excitation against 7.35–8.49. The reference gives 0.414, 2.8526 and 7.408 respectively.

The [first enlarged fit](hydrogen-coherence-extended.json) uses those extra 64 conditions. There are now 974. The [dense replay](hydrogen-coherence-verified.json) verifies uniform-cell and mixed solutions with 52 and 59 fitted weights, to 2.53 × 10⁻¹⁰ in signed widths. The coherent library alone fails even the enlarged nominal set. Both fitted solutions retain 64 / 64 at 54.3945. The cell fit loses the 60° absolute 2p count at 54.394 on 34, predicting 0.009786 against 0.0098–0.014 and a reference of 0.0123. At [54.395 on 34](hydrogen-coherence-follow-34-base-54.395.json) the two fits retain 62 and 64. At [54.392 on 36](hydrogen-coherence-follow-36-base-54.392.json) they retain 61 and 60.

### A correct ratio can conceal too much 2p at 140°

Freeze the two new fits. Verify the [fitted 36 expansion](hydrogen-coherence-follow-36-p1-54.4.json) and then read the [reserved 34 expansion](hydrogen-coherence-follow-34-p1-54.4.json). Both calculations include every J through 112. On 34 plus one p orbital the two fits keep 55 and 51 of 64, respectively. Parentheses give signed errors. The last two 2p readouts share information.

| Reserved 34 plus p at 54.4 eV | Measured interval | Standard reference | Uniform cell | Mixed |
|---|---:|---:|---:|---:|
| 20° normalized 2p | 0.413–0.429 | 0.414 (−0.875) | 0.421810 (+0.101) | 0.423842 (+0.355) |
| Williams 2p integral | 2.55–3.03 | 2.8526 (+0.261) | 2.56534 (−0.936) | 2.57740 (−0.886) |
| 140° 2s/2p | 1.92–2.42 | 2.10 (−0.280) | 1.94363 (−0.905) | 1.45913 (−2.843) |
| 140° absolute 2p | 0.00075–0.00131 | 0.000957 (−0.261) | 0.001406 (+1.342) | 0.001812 (+2.794) |
| 140° normalized 2p | 0.000347–0.000511 | 0.000459 (+0.366) | 0.000548 (+1.451) | 0.000703 (+3.344) |

Both models also predict a low ratio at 70° and a high ratio at 90°. This is a reason to require the angular distribution together with the total and the phase-sensitive channels. A change to the overall light calibration cannot change these ratios.

## Can one distribution fit both whole-atom changes?

After recording the failures, add the 34 plus one p orbital to the constraints. The [joint search](hydrogen-coherence-orbitals.json) uses 1,038 conditions. The [independent replay](hydrogen-coherence-final.json) finds all 1,038 inside their intervals for both fitted distributions. The 45-component solution uses only cell averaging. The 57-component solution permits coherent and cell events. Their largest absolute signed errors are 0.999777 and 0.997992. The largest replay difference is 2.06 × 10⁻¹⁰ in signed widths, and the maximum flux defect is 3.20 × 10⁻¹². These bounds compare numerical evaluations of the same model. They do not measure error from truncating the atom.

| Condition | Uniform cell, 45 | Mixed, 57 |
|---|---:|---:|
| 140° ratio, original 34 / 36 | 2.37198 / 2.30810 | 2.39947 / 2.37681 |
| 140° ratio, enlarged 34 / 36 | 2.08529 / 2.41796 | 2.11151 / 2.39727 |
| Normalized 20° 2p, enlarged 34 / 36 | 0.420600 / 0.413145 | 0.421277 / 0.414234 |
| Integrated 2p, enlarged 34 / 36 | 2.56164 / 2.55032 | 2.57350 / 2.55276 |
| All 106 at nominal energy, original 34 / 36 | 85 / 86 | 88 / 86 |
| Third shell out of 20, original 34 / 36 | 6 / 8 | 5 / 7 |
| 54.3945 eV out of 64, original 34 / 36 | 62 / 64 | 64 / 64 |
| 54.394 eV out of 64, original 34 / 36 | 60 / 62 | 63 / 61 |
| ±50 meV fold out of 64, original 34 / 36 | 51 / 53 | 49 / 51 |
| ±100 meV fold out of 64, original 34 / 36 | 47 / 56 | 38 / 49 |

Both solutions keep the 140° ratio at [54.395 on 34](hydrogen-coherence-reserved-34-base-54.395.json) and [54.392 on 36](hydrogen-coherence-reserved-36-base-54.392.json). At the former both miss the 60° λ and the 80° normalized 2p readings. At the latter both underestimate the ratios at 60° and 120°, with signed errors −1.069 / −1.106 for uniform cell and −1.154 / −1.254 for mixed. The original measurements do not directly reject a prediction at an unmeasured energy. These checks show that the extra orbital fit has not produced stable predictions over the proposed beam preparations.

**Physical interpretation.** Finite phase averaging can remove an excessively sharp oscillation. The data and the failure to transfer put pressure on how the model allocates directional 2p intensity, even when it gets a ratio right. The cell width changes with numerical orbital spacing, the geometry weights are fitted and the two targets give different predictions for the same atom. The 1,038 passes show mathematical feasibility in that class. They neither identify a physical preparation nor establish parity with the standard reference. The simulator’s physical law and its previous failure register remain unchanged.

## First reserved two-orbital result

**14 December 2026, 22:08 UTC.** Brain completed [36 plus two p orbitals at 54.4 eV](hydrogen-coherence-reserved-36-p2-54.4.json). Both distributions in [the frozen fit](hydrogen-coherence-final.json) kept 64/64 on 36 plus one p orbital, which was used in fitting. On the reserved expansion the cell fit kept **55/64** and the mixed fit **53/64**. Replaying all 113 waves locally reproduced all 106 signed scores per fit to within 2.8 × 10⁻¹² allowed widths. This checks numerical agreement across hosts. Both calculations use the same detector implementation.

| Observable | Allowed interval | Standard reference | Cell, 45 | Mixed, 57 |
|---|---:|---:|---:|---:|
| 20° 2s, method 2 | 0.099–0.133 | 0.100 (−0.941) | 0.134640 (+1.097) | 0.128872 (+0.757) |
| 20° normalized 2p | 0.413–0.429 | 0.414 (−0.875) | 0.399263 (−2.717) | 0.397920 (−2.885) |
| Williams 2p integral | 2.55–3.03 | 2.8526 (+0.261) | 2.52732 (−1.094) | 2.52194 (−1.117) |
| 140° absolute 2p | 0.00075–0.00131 | 0.000957 (−0.261) | 0.001273 (+0.866) | 0.001230 (+0.716) |
| 140° normalized 2p | 0.000347–0.000511 | 0.000459 (+0.366) | 0.000504 (+0.909) | 0.000488 (+0.718) |
| 140° 2s/2p | 1.92–2.42 | 2.10 (−0.280) | 2.35198 (+0.728) | 2.75843 (+2.354) |

The shared failure is strongest at 20°. The cell fit gives 0.415089 → 0.413145 → 0.399263 for normalized 2p across the parent, one-p and two-p targets. Mixed gives 0.416894 → 0.414234 → 0.397920. In both, the second change is larger than the first. At 140° the mixed fit loses both 2s reductions while both 2p readings stay inside. Keep that separate from the earlier excess of 2p on 34 plus one p orbital. The earlier J = 4–7 attribution covered six different fits and cannot be carried over without recomputation.

The latest parent-beam controls give 62 and 60 priority passes on [34 at 54.396 eV](hydrogen-coherence-reserved-34-base-54.396.json) and 64 and 64 on [36 at 54.398 eV](hydrogen-coherence-reserved-36-base-54.398.json). These are sensitivity tests against the original 54.4 eV bands.

## Next tests and active calculations

1. Read `34-p2-54.4.json` next. Compare the direction and size of the two orbital changes on 34 with the 36 sequence above. Check the 20° 2s control, the normalized 20° and 40° 2p counts, the integral, both 140° 2s reductions, absolute and normalized 140° 2p, the ratios and signed phases. Record the signed changes before selecting any new launches.
2. Compare the offset one-p and two-p targets at 54.3943 and 54.3944 eV with the corresponding parents. Freeze all weights and the 25 original 100 eV training inputs. To localize the failure, separate changes in directional intensity, integrated normalization and partial-wave interference using the [forward](../../rip_queue/coherence_forward.py) and [backward](../../rip_queue/coherence_backward.py) decompositions as templates. Adapt their hard-coded earlier fits and targets first. If the second orbital change remains large, prioritize continuum convergence over another fitted distribution.
3. Use the [completed 32/64 test](#uniform-energy-integration-at-64-points) when checking integration error separately. A physical successor would need a converged continuum response or a preparation-based scale independent of the chosen orbital grid. A separately specified beam spectrum is needed before weighting the offset predictions as experimental results.

The working directory is `/var/lib/rip/pattern-4d14c8c` on all three hosts. Services are transient in `rip.slice`. The usual queue count need not show them. The host limits and thermal guards were left in place.

* Brain’s `rip-transit-full-1214` builds twelve 113-wave targets. D1 and D2 run `rip-geometry-beam-1214` on the 34 and 36 parents.
* The three hosts run `rip-coherence-predict-1214`, `rip-coherence-follow-1214` and `rip-coherence-reserved-1214` against their own completed waves. These apply the 910 endpoint, 974 and 1,038 fits respectively. Each checks for all 113 files before scoring and waits up to 48 hours. These are separate from the six older forecasts. Results are in `results/coherence-{predict,follow,reserved}`.
* Brain’s `rip-coherence-fine-1214` finished successfully. Both final reports are archived above. The versioned counts are in `results/coherence-scan` for the endpoints and orders 4, 8 and 16, and `results/coherence-fine/nodes` for the higher orders.

## Resume from the compute hosts

At **22:08 UTC on 14 December** the three machines had produced 17 of 36 scheduled reports for the [1,038-condition fit](hydrogen-coherence-final.json). Each report covers two fits to the same waves. The number of reports includes calibration replays. Use the files to establish current progress when resuming.

| SSH host | Wave directory under `results/` | Reports at checkpoint | Next result to look for |
|---|---|---:|---|
| `brain` | `transit-full` | 3/12 | `34-p2-54.4.json`, then both expansions at each offset |
| `brain-d1` | `geometry-beam` | 6/12 | `34-base-54.392.json` |
| `brain-d2` | `geometry-beam` | 8/12 | `36-base-54.402.json` |

Run the following from the project root in Bash. It reads completed reports into a new local directory, checks the frozen fit and detector hashes, and lists missing outputs using the [actual schedule](../../rip_queue/coherence_predict.py). A failed connection leaves that host's status unknown. The outputs under `coherence-predict` and `coherence-follow` use the older 910 and 974 fits.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export RSYNC_RSH="ssh -o BatchMode=yes -o ConnectTimeout=15 -o ServerAliveInterval=10 -o ServerAliveCountMax=2"
py=build/hydrogen-collision-response/env/bin/python
remote=/var/lib/rip/pattern-4d14c8c/results
mkdir -p build/brain-compute
snapshot=$(mktemp -d build/brain-compute/coherence-resume.XXXXXX)
echo "$snapshot"
for host in brain brain-d1 brain-d2; do
  echo "$host"
  $RSYNC_RSH "$host" "systemctl list-units 'rip-coherence-*-1214.service' 'rip-transit-full-1214.service' 'rip-geometry-beam-1214.service' --all --no-pager --no-legend --plain | cut -c1-57
    cd $remote && ls coherence-reserved
    if test -d coherence-fine; then ls coherence-fine; fi"
  rsync -aq --timeout=60 --include='*.json' --exclude='*' \
    "$host:$remote/coherence-reserved/" "$snapshot/$host/" && touch "$snapshot/$host.ok"
done
"$py" -B - "$snapshot" <<'PY'
import hashlib, json, sys
from pathlib import Path
from rip_queue import coherence_reserved as run

root = Path(sys.argv[1])
def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
expected = dict(final=digest("repo/continuity/hydrogen-coherence-final.json"),
                code=digest(run.__file__), detector=digest(run.q.p.__file__))
for host, n in [("brain", 0), ("brain-d1", 34), ("brain-d2", 36)]:
    if not (root / (host + ".ok")).exists():
        print(host, "collection incomplete")
        continue
    for i, key, e in run.schedule(n):
        path = root / host / f"{i}-{key}-{e}.json"
        if not path.exists():
            print(host, path.name, "pending")
            continue
        t = json.loads(path.read_bytes())
        assert all(t[k] == v for k, v in expected.items()), path
        assert (t["n"], t["key"], t["energy"]) == (i, key, e) and len(t["inputs"]) == 113
        for name in ("cell", "mixed"):
            r = t["results"][name]
            assert r["priority"]["total"] == 64 and len(r["signed"]) == 106
            print(host, path.stem, name, r["priority"]["passes"],
                  "signed", {j: round(r["signed"][j], 4) for j in (15, 96, 105, 43, 104, 68)})
PY
```

In order, the printed indices are the second 20° 2s reduction, normalized 20° 2p, integrated 2p, absolute 140° 2p, normalized 140° 2p and 140° ratio. Use `results[fit].prediction` and `results[fit].signed` for all 106 rows. In the frozen file the matching parent at 54.4 eV is in `cases[fit].results.beams["36-54.4"]`, and the one-p control is in `cases[fit].fresh["36-p1"].result`. Substitute 34 for the other parent. On the remote hosts `p1` and `p2` count **added p orbitals**. The measured 2p channel is a separate label.

If a watcher has expired, inspect its journal and the wave files before restarting anything. A transient service can disappear on success. For a local replay, copy the corresponding wave directory and point the [reserved scorer](../../rip_queue/coherence_reserved.py) at it. It skips incomplete 113-wave sets. This example uses the same shell variables and replays all complete Brain targets without fitting.

```bash
rsync -aq --timeout=90 --exclude='*.tmp*' "brain:$remote/transit-full/" "$snapshot/full/"
"$py" -Bm rip_queue.coherence_reserved "$snapshot/full" \
  repo/continuity/hydrogen-coherence-final.json "$snapshot/replay" 0
"$py" -Bm unittest rip_queue.test_coherence_{reserved,receipts,final}
```

For D1 or D2 copy that host's `geometry-beam` directory separately and use 34 or 36 for the last argument. Check the 113 input hashes and all signed scores against the remote report. Keep new signed reports beside this study and preserve the original frozen files.

The integration scorer writes intermediate snapshots. The archived [64-point score](hydrogen-coherence-score-64.json) includes `transfer.pair.tests.pooled-both`. The [joint report](hydrogen-coherence-uniform-64.json) includes `checks.32-64` and the verified SHA-256 hashes of both score files.

## Reproduction

Use the [previous wave and library prerequisites](hydrogen-transit.md#reproduction). The commands assume the 320 calibrated source files, all original wave inputs, the completed J = 13 substitutions, and the new beam and whole-atom directories. The local snapshot in `build/brain-compute/coherence-1214` holds the early beam and refinement results. Larger arrays remain on Brain. For fresh reproduction, keep 34 plus p absent from the first whole-atom directory until the reserved step. With more completed waves, extra forecast rows and changed input hashes are expected. The early dense reports cover the beam points then available. Keep each downstream report with the specific upstream file it hashes. The scan requires one numerical-library thread per worker.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=build/hydrogen-collision-response/env/bin/python
base=build/brain-compute
live=$base/approach-b544bcd/final/live
extra=$base/finite-flight-1214/extra
fits=$base/resolved-1214/nodes
beam=$base/geometry-1214/beam
work=$base/coherence-1214
full=$work/full
out=$base/coherence-reproduction
mkdir -p "$out"/{nodes,pred,first}
common=("$live" "$extra" "$fits" "$beam")
archive=repo/continuity/hydrogen
"$py" -Bm rip_queue.transit_window "$beam" "$work/refine" "$out/window.json"
"$py" -Bm rip_queue.transit_hybrid "$beam" "$work/refine" "$out/window.json" "$out/hybrid.json"
"$py" -Bm rip_queue.transit_predict "$full" "$fits" "$archive-transit-score.json" "$out/pred" 0
for n in 34 36; do
  "$py" -Bm rip_queue.transit_predict "$beam" "$fits" "$archive-transit-score.json" "$out/pred" "$n"
done
for name in forward backward; do
  "$py" -Bm "rip_queue.coherence_$name" "$live" "$extra" "$fits" "$full" "$out/pred/36-p1-54.4.json" "$out/$name.json"
done
"$py" -Bm rip_queue.coherence_scan "${common[@]}" "$out/nodes" 1 pair 4 8 16 32 64
previous=()
for order in pair 4 8 16; do
  "$py" -Bm rip_queue.coherence_score "${common[@]}" "$out/nodes/$order" "$out/score-$order.json" "${previous[@]}"
  previous+=("$out/score-$order.json")
done
"$py" -Bm rip_queue.coherence_uniform "${common[@]}" "$out" "$out/uniform.json" 4 8 16
last=16
for order in 32 64; do
  "$py" -Bm rip_queue.coherence_score "${common[@]}" "$out/nodes/$order" "$out/score-$order.json" "$out/score-pair.json" "$out/score-$last.json"
  "$py" -Bm rip_queue.coherence_uniform "${common[@]}" "$out" "$out/uniform-$order.json" "$last" "$order"
  last=$order
done
"$py" -Bm rip_queue.coherence_fraction "${common[@]}" "$out/nodes/pair" "$out/score-pair.json" "$out/fraction.json"
"$py" -Bm rip_queue.coherence_edge "${common[@]}" "$out/score-pair.json" "$out/edge.json"
cp -r "$full/36-p1" "$out/first/"
cp "$full"/parent-36-p1-54.4-j*.npz "$out/first/"
direct=("$fits" "$extra" "$beam" "$out/first")
"$py" -Bm rip_queue.coherence_dense "${direct[@]}" "$out/score-pair.json" "$out/dense.json" --edge "$out/edge.json"
"$py" -Bm rip_queue.coherence_interior "${common[@]}" "$out/first" "$out/score-pair.json" "$out/dense.json" "$out/interior" 1
"$py" -Bm rip_queue.coherence_pool "$fits" "$out/interior" "$out/pool.json"
"$py" -Bm rip_queue.coherence_compare "${direct[@]}" "$out/interior/interior.json" "$out/mobile.json" 0.9:expanded:ten
"$py" -Bm rip_queue.coherence_recheck "${direct[@]}" "$out/pool.json" "$out/combined.json" wide:original
"$py" -Bm rip_queue.transit_library "${common[@]}" "$out/library" 1 "$archive-transit-pairs.json"
"$py" -Bm rip_queue.coherence_compare "${direct[@]}" "$out/library/library.json" "$out/compare.json" cell-both mixed-both
"$py" -Bm rip_queue.coherence_extended "$fits" "$out/library" "$out/first" "$out/compare.json" "$out/extended"
"$py" -Bm rip_queue.coherence_recheck "${direct[@]}" "$out/extended/extended.json" "$out/verified.json" cell mixed
"$py" -Bm rip_queue.coherence_follow "$full" "$out/verified.json" "$out/follow" 0
"$py" -Bm rip_queue.coherence_orbitals "$fits" "$out/library" "$full" "$out/extended" "$out/verified.json" "$out/follow/34-p1-54.4.json" "$out/orbitals"
"$py" -Bm rip_queue.coherence_final "$fits" "$extra" "$beam" "$full" "$out/orbitals/orbitals.json" "$out/final.json"
for n in 0 34 36; do
  folder=$beam
  if test "$n" = 0; then folder=$full; fi
  "$py" -Bm rip_queue.coherence_predict "$folder" "$out/dense.json" "$out/predict" "$n"
  "$py" -Bm rip_queue.coherence_follow "$folder" "$out/verified.json" "$out/follow" "$n"
  "$py" -Bm rip_queue.coherence_reserved "$folder" "$out/final.json" "$out/reserved" "$n"
done
"$py" -Bm unittest rip_queue.test_coherence_{rule,scan,score,forward,backward,dense,edge,interior,fraction,predict,uniform,compare,pool,extended,recheck,follow,orbitals,final,reserved,receipts}
```
