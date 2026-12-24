# Does a travelling hydrogen pattern need a finite memory?

**14 December 2026.** A small variation in travel distance lets a fitted collision model keep the 70° and 140° readings together with the other priority angles and the 54 eV controls. The previous full-angle fit lost several of those controls. A finite lifetime alone failed this test. The improvement depends strongly on the distribution of travel distances. At the next wider energy check we can fit the angular observations or keep the other energies, but cannot do both with the tested responses.

**Hydrogen parity remains open.** No single tested rule gives the measured forward light and backward ratio on both main target spaces. We found distributions by using the measurements to choose encounter weights. The calculations constrain a proposed mechanism. They do not establish that physical encounters have those weights.

[Previous study and underlying equations](hydrogen-resolved.md) · [Measurements, uncertainties and calibrated reference](hydrogen-approach-grid.json) · [Frozen tests](hydrogen-flight-panel.json) · [Which ingredients matter](hydrogen-flight-origin.json) · [Smoothing](hydrogen-flight-smooth.json) · [Wider fits](hydrogen-flight-stability.json) · [Direct readout](hydrogen-flight-audit.json) · [Incompatible readings](hydrogen-flight-conflict.json) · [Host comparisons](hydrogen-flight-hosts.json)

## What moves and what the detector counts

In [Hajduch’s proposal](../../foundations/five_dimensional_model/hajduch_in_plain_words.md) an energy pattern occupies space. Here a region carries one complex amplitude per open exit of the electron and hydrogen atom at fixed total angular momentum J and spin. A pattern can leave promptly or travel between two regions. The far end can exchange excitation and kinetic energy between exits of equal total energy. At the detector, amplitudes interfere only if the physical records are indistinguishable. Independent events contribute counts. Ratios, magnetic fractions, spin asymmetries and normalized light are formed after pooling counts.

The [previous equations](hydrogen-resolved.md#why-the-detector-can-now-tell-the-phases-apart) specify the scattering column b, the real prompt and transmission matrices R₀ and T, the real reflection M, sign σ, one-way phase φ and distance L. We retain the original orbital energies, dispersion, coupling, phase matching and Born completion. For kinetic energy K in Hartree and light speed c₀ in atomic units, p = √[K(2 + K/c₀²)] and v = p/(1 + K/c₀²). Only open exits propagate. Separate momenta give different phases to different exits. A control assigns one power-weighted momentum to all exits in each J and spin sector. Each exit retains its own travel time in the lifetime test, including under this control.

### Two distinct changes

* **Finite phase memory.** Assume exponential survival with mean lifetime τ of 8192, 2048, 512 or 128 atomic time units. The one-way amplitude factor is q = exp[−L/(2τv)]. A released part retains its exit energy and angular pattern. It leaves an orthogonal record for each leg, J, spin and outgoing channel. Magnetic components of that same record can still interfere. This model has no hard time cutoff.
* **A range of distances.** Keep full coherence within an encounter. Change L to L(1 + x) for the propagation phase only, with x equal to −s, 0 or +s in proportions 1, 2, 1. Test s = 1/4096, 1/1024 and 1/256. A single encounter shares x across channels, J and spin. The launch radius and matching phase remain fixed. This is an assumption about the propagation path. It leaves the spatial launch profile unchanged.

For the first test let D = diag(q exp(iφ)), Z = σDMD and l = (I − R₀ Z)⁻¹Tb. The coherent output is b′ = R₀ b − TZl. The two released powers in channel a sum to

    Va = (1 − qa²) (|la|² + |(MDl)a|²).

Orthogonality of M gives ΣV = ‖l‖² − ‖Zl‖². Orthogonality of the near coupling then gives ‖b′‖² + ΣV = ‖b‖². The elastic detector subtracts the incoming identity from the coherent column only. The same released power enters the angular populations, magnetic cross terms, integrated yield and ionization as appropriate. These are assumptions about distinguishable records. No microscopic recipient for that information has been derived. Norm balance alone does not establish a causal or reciprocal complete scattering law.

## What was held fixed

We reused the strengths of all 320 launch profiles × 192 laws from the [original calibration](hydrogen-resolved.md#training-and-search). Each strength came from the first 25 excitation readings at 100 eV on 34 orbitals. It was held fixed when changing lifetime or distance. Refitting strengths under a new law could change the result. Among 61,440 entries, 30,805 zero strengths reduce to one bare control. The 30,636 retained entries give **214,452 new trials** plus 30,636 coherent controls. The bare control is repeated across families. These counts describe a computational grid.

J = 1–16 acquire the response. The remaining partial waves, positive-energy accounting through J = 112, five Fletcher energies with both reductions, 3.2 eV width check, magnetic coherences, original 12-, 34- and 36-orbital controls and all archived adverse scores remain. The 36-orbital 147 eV ionization baseline differs from its packet replay by 6.62426 × 10⁻⁸. We applied the change to the original baseline and kept the alternative in the direct readout.

At 54.4 eV keep all 106 signed rows and give priority to the 64 explained by the calibrated reference. The two numerical target spaces reuse the same measurements. At each offset h, pool the raw counts at 54.4 − h, 54.4 and 54.4 + h eV in proportions 1, 2, 1. These are hypothetical sensitivity checks at 10, 25, 50 and 100 meV. They do not measure the actual beam distribution. The separate Fletcher width check uses 55.4, 57 and 58.6 eV on 34 orbitals.

The two main targets supply 154 control conditions in total. Each contributes the 25 original 100 eV counts, 13 priority elastic readings there, 28 reserved 50 eV measurements and 11 priority 54 eV counts. The two spin reductions at five energies on both targets and the two width readings give another 22. With the angular panel this makes 304 central conditions. Adding the first energy spread gives 432. Including both spin reductions on 12 orbitals gives 442. These are correlated conditions, including training observations. They are not independent confirmations.

## What changed in the results

The four previous mixtures were replayed with every weight and strength frozen. None passed all 304 conditions. For the 22-component fit the central angular score fell from 52 / 50 to 41 / 44 at the longest tested lifetime. With the narrowest distance variation it became 52 / 49. Among single separate-momentum responses, 13 now reached the normalized 20° light on both targets with s = 1/256, up from one. None also reached the 140° ratio. Even choosing the family separately for each rule by its 25 training counts failed the joint central comparison after fitting event weights.

For the next tests one nonnegative probability vector applies to every energy, target and reading within each fit. The [solver](../../rip_queue/flight_trials.py) works on the two linear margins N − lower × D and upper × D − N for each numerator N and positive denominator D. It rechecks successful weights on the pooled counts. For an exclusion, the saved nonnegative sum of margins has maximum below −10⁻⁸ on the entire indicated library. This numerical separation has arbitrary scaling. It is not a significance level. New strengths, channel laws or propagation distances lie outside the exclusion.

| Fit using separate momenta unless specified | Components | Center, out of 64 on 34 / 36 | ±10 meV | ±25 meV | Other conditions |
|---|---:|---:|---:|---:|---|
| Fixed distances and s = 1/256, length-256 | 31 | 64 / 64 | 56 / 56 | 54 / 50 | 304/304 fitted. All ten small-target spin checks also pass |
| All three spreads with fixed distances and both momentum rules, spread-width | 35 | 64 / 64 | 64 / 64 | 55 / 55 | 432/432 fitted. Small-target 107 eV reversed field fails at +2.548 errors |
| Both momentum rules, lifetimes and distances, hybrid-small | 35 | 64 / 64 | 64 / 64 | 56 / 55 | 442/442 fitted. Small-target 107 eV reversed field is +1.999 errors |
| All families fitted only to angular data through ±25 meV, hybrid-medium | 34 | 64 / 64 | 64 / 64 | 64 / 64 | 111/154 other counts and 17/22 spin checks pass |

The 31-component fit assigns 29.15% of events the three distances and the rest a single distance. Four varying components have original indices 2030, 27552, 39931 and 14342. With the same weights and no variation the central score falls to 62 / 56. Adding all four lifetimes to the fixed distances still fails the central fit for separate momenta even with new weights. A fit allowing a shared momentum for 1.963% of encounters achieves 432/432 with full coherence. In the 442-condition example above, that shared fraction is 2.778% and the finite-lifetime fraction is 0.8695%. We lack a physical rule for choosing a momentum prescription.

### The backward and middle angles

For the 35-component hybrid-small example the independently replayed comparison is below. S and P are the directional 2s and 2p yields in a₀²/sr. h = P/Q with Q the integrated 2p yield in a₀². Signs in the archive give prediction minus observation divided by the accepted half-width on the corresponding side. The reference column uses the published central comparison. No displaced-energy reference prediction was inferred.

| Reading | Accepted band | Reference | 54.4 eV, 34 / 36 | ±10 meV | ±25 meV |
|---|---:|---:|---:|---:|---:|
| h20 | 0.413–0.429 | 0.414 | 0.42185 / 0.41304 | 0.42337 / 0.41345 | 0.42336 / 0.41320 |
| S70/P70 | 1.04–1.26 | 1.22 | 1.16119 / 1.09022 | 1.04007 / 1.04009 | 1.02082 / 0.98125 |
| S140/P140 | 1.92–2.42 | 2.10 | 1.96698 / 1.92041 | 1.92035 / 1.98726 | 1.51952 / 1.69916 |
| P140 | 0.00075–0.00131 | 0.000957 | 0.001305 / 0.001310 | 0.001310 / 0.001301 | 0.001401 / 0.001309 |

On 34 orbitals at ±25 meV S140 falls from 0.002567 to 0.002129 and P140 rises from 0.001305 to 0.001401. On 36 orbitals S140 falls from 0.002515 to 0.002224 while P140 stays near 0.001309. The lower 2s yield is the common problem. Both sides of the 34-orbital energy bracket have weak S140. On 36 orbitals the upper side is worse. The signed ratio errors at ±25 meV are −2.602 / −1.883 accepted half-widths. The 70° ratio errors are −1.174 / −1.534. Of the 442 fitted conditions, 19 lie within the outermost 0.1% of the accepted half-width.

The example passes 87/106 total central rows on each main target, 32/64 priority rows on 12 orbitals, 13/30 and 22/30 at 16.5 eV, 11/12 and 10/12 at 30 eV, and 7/20 and 8/20 third-shell readings. It passes the Williams integral and misses the independent James scale at +2.084 / +2.124 errors. The earlier 22-component fit kept 25/30 and 26/30 at 16.5 eV. Keep this regression visible when comparing alternatives.

## Is loss of coherence needed?

A final [coherent comparison](hydrogen-flight-conflict.json) keeps all 442 conditions with 34 components. It assigns 61.32% to fixed paths and 2.54%, 2.17% and 33.96% to the three increasing spreads. Shared-momentum events account for 1.985% overall. The single largest varying component is 25.76% of the whole distribution. It is rule 2030, a 6 Bohr triplet path with isolated exits, negative reflection and a sector-wide load. Allowing only fixed distances and the largest spread fails the full 442-condition comparison. Using separate momenta exclusively also fails the 432 conditions, even with lifetimes.

The [direct replay](hydrogen-flight-audit.json) of this fit keeps 87 / 86 of all 106 central readings. It retains only 13 / 22 of 30 priority readings at 16.5 eV on the two targets and 7 / 8 of 20 third-shell readings. The 34-component fit gives S140/P140 = 1.96476 / 1.92033 at the center, 1.93558 / 2.10205 at ±10 meV and 1.58493 / 1.78622 at ±25 meV. At the latter spread, S70/P70 also falls below its band at 1.01450 / 0.99568. It scores 56 / 55 priority rows there and 38 / 51 at ±100 meV. The small-target 107 eV reversed field is +1.99923 reported errors. Twenty-three of the 442 fitted conditions lie in the outermost 0.1% of their accepted half-width. A fitted distribution can sit that close to many boundaries because the weights were selected using the same measurements.

### Do three sampled distances stand for a continuous spread?

For an independent sensitivity test replace each discrete fractional shift by a uniform distribution on [−s√(3/2), +s√(3/2)]. Both distributions have zero mean and variance s²/2. Keep fixed paths and any lifetime components unchanged. The [calculation](../../rip_queue/flight_smooth.py) averages counts using Gauss–Legendre orders 16, 64, 256 and 1024. The 256 to 1024 change in the worst absolute difference of signed angular errors is 0.0235 for length-256 and 0.0571 for hybrid-width. These differences monitor convergence. They give no rigorous integration bound at a narrow resonance.

With frozen probabilities the central score falls from 64 / 64 to 62 / 55 for length-256 and 60 / 58 for hybrid-width. The other control counts fall to 148 / 154 and 151 / 154 respectively. Both still keep the central backward ratio. Permitting all 15,543 fixed separate-momentum responses plus the four smoothed alternatives of length-256 gives no central solution, even after refitting the weights. Twelve selected smoothed separate-momentum alternatives also fail with the small spin controls. The 13 selected alternatives with both momentum rules, the fixed paths and the two longest lifetimes fail through ±10 meV. The exclusions apply to those numerical quadratures and those selected alternatives. The full continuous family remains open.

### One short path sits close to a resonance

[Replacing the distances in the 34-component coherent fit](hydrogen-flight-confirm.json) by the same uniform distribution gives 59 / 56 central passes, 58 / 55 at ±10 meV and 150/154 other counts. Both quadrature orders 256 and 1024 give those pass counts, with a maximum angular error change of 0.0497 accepted half-widths. The main spin readings still pass. The small-target 107 eV reversed field now misses at +2.017 errors.

Changing the largest varying component alone keeps the full 64 / 64 angular panel through ±10 meV. Changing only event 469152, 5.223% of encounters, drops the central score to 60 / 60. This is rule 39072. It samples 4.5 and 6 Bohr with equal sign, opposite electron positions, a dipole launch, sector loading and positive isolated reflection in both spins. Its calibrated strength is 0.04690319. The one-way distance before variation is L = 5.25 Bohr.

For an isolated positive return the scalar denominator is 1 − r exp(2i pL). For a nonzero coupling with 0 < r < 1 and fixed r its magnitude is minimized at pL = mπ. The shortest sampled path has length L₋ = 5.25(1 − 1/256). Set p = 3π/L₋ and invert the dispersion. With orbital gap Δ in Hartree,

    E = (Δ + p²/[1 + √(1 + p²/c₀²)]) × 27.211386245981 eV.

For 2p this gives **54.394383 eV** on both target spaces. This is a phase condition of the added return model. The true energy dependence of r and detector interference can move a peak. The experiment has not established a resonance there.

A [one-endpoint calculation](hydrogen-flight-resonance.json) holds every other path and weight fixed. This branch carries just 1.306% of all events. Move its length by +0.000001 L and the 36-orbital central S140/P140 drops from 1.920326 to 1.919346, across the 1.92 lower edge. Move it by −0.000001 L and the ±10 meV S70/P70 falls to 1.039949 / 1.039962 against 1.04. Moving the phase condition to exactly 54.4 eV by shortening the branch by about 63.3065 parts per million of L leaves 60 / 55 central passes. These angular changes demonstrate the sensitivity of the fitted solution. They give no bound for every refit or for the physical size of the atom.

## A smaller test for the next physical rule

At ±25 meV a distribution can still keep all 64 priority angles on both targets at all three widths if we omit the other energies. Requiring the other controls excludes every probability distribution over the 245,088 entries. One [35-condition exclusion](hydrogen-flight-conflict.json) uses 31 angular conditions at 54.4 eV and its two hypothetical spreads plus only these four 54 eV excitation inequalities.

| Orbitals | Angle | Needed direction |
|---|---:|---|
| 34 | 20° | At least the lower bound |
| 34 | 140° | At most the upper bound |
| 36 | 120° | At most the upper bound |
| 36 | 130° | At most the upper bound |

The maximum combined margin is −0.00888549 with the saved coefficients in tests.only54.edges. Every one of these readings passed its calibrated reference at the original energy. Spin, elastic, 50 eV and training conditions are unnecessary for this exclusion. The hypothetical width tests add a stability requirement to that empirical comparison. The archive also gives a different 25-condition exclusion without 54 eV, using a training row without a reference score. Dropping 70° or 140° restores feasibility in the original 44-condition subset. This observation applies only to the subset. Neither angle has been removed from the research criteria.

First test whether the large sensitivity survives replacing the three sharp distance samples by a **derived** spatial envelope and resolving the energy interval near 54.394 eV. The next physical question is whether a common finite region sets the distance through its boundary and the wave’s direction. A uniform spread represents many intermediate distances. A few distinct paths could instead come from reflection at distinct interfaces. Derive their lengths and relative powers from the same spatial profile before looking at the angular table. First check whether that response can increase the 140° 2s yield across 54.375–54.425 eV while limiting total backward excitation at 54 eV. Test the 35 inequalities, then require all energy and spin controls, the 16.5 eV data and the third shell. Test the lower-energy observations before treating any recovered central score as a physical advance.

## Computation and reproduction

Brain ran 40 initial batches, D1 and D2 each ran 140. Brain later recomputed those 280 batches because local transfer of the full arrays from the other machines was slow. Its four-worker limit was maintained. The analysis uses each launch shape once. The [host archive](hydrogen-flight-hosts.json) records the digests of the 320 scored files and their fits. For the 280 repeats the fitted identifiers and fit digests matched. Across the minimum, maximum, mean, mean absolute value and every-seventh-entry mean per family and array, the largest difference was 9.19 × 10⁻⁹. Elementwise checks of batches 002 and 009 differed by at most 1.52 × 10⁻¹¹. The summary comparison cannot bound every entry of every batch.

The sweep’s largest probability defect was 1.99 × 10⁻¹². The [independent dense solve](../../rip_queue/flight_audit.py) reconstructed 144 distinct component and distance combinations for eight distributions, including the small-target and 16.5 eV comparisons. The largest defect was 3.41 × 10⁻¹¹ or less. Differences from the sweep were below 3.79 × 10⁻¹¹ in raw counts. Changing integration orders for the 2p and third-shell totals changed predictions by at most 2.17 × 10⁻¹¹. These are replay differences. They do not bound truncation of the scattering basis or physical model error.

Use the archived waves and calibrated nodes from the [previous reproduction](hydrogen-resolved.md#independent-checks-and-reproduction). The extra packet directory also needs J = 1–16 at 54.3 and 54.5 eV on both main targets, plus the raw 113-sector beam records. The cached study used build/brain-compute/resolved-1214/nodes and build/brain-compute/finite-flight-1214/extra. Use a fresh output directory for a new run. The local process budget limits the worker count. On the cluster the last arguments of flight_memory partition shape indices by remainder modulo 16. Equivalent feasible weights can differ across numerical libraries.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=build/hydrogen-collision-response/env/bin/python
dir=build/brain-compute/approach-b544bcd/final
fits=build/brain-compute/resolved-1214/nodes
extra=build/brain-compute/finite-flight-1214/extra
out=build/brain-compute/flight-reproduction
mkdir -p "$out"
nodes="$out/nodes"
panel="$out/panel.json"
origin="$out/origin.json"
smooth="$out/smooth.json"
cache="$out/change.npz"
stability="$out/stability.json"
conflict="$out/conflict.json"
"$py" -Bm rip_queue.flight_memory "$dir/live" "$extra" "$fits" "$nodes" 4 {0..15}
"$py" -Bm rip_queue.flight_trials "$nodes" "$fits" "$extra" "$panel"
"$py" -Bm rip_queue.flight_origin "$nodes" "$fits" "$extra" "$panel" "$origin"
"$py" -Bm rip_queue.flight_smooth "$nodes" "$fits" "$extra" "$panel" "$origin" "$smooth" --cache "$cache"
"$py" -Bm rip_queue.flight_stability "$nodes" "$fits" "$extra" "$panel" "$origin" "$smooth" "$cache" "$stability"
"$py" -Bm rip_queue.flight_conflict "$nodes" "$fits" "$extra" "$panel" "$stability" "$conflict"
"$py" -Bm rip_queue.flight_audit "$fits" "$extra" "$panel" "$origin" "$stability" "$conflict" "$out/audit.json"
"$py" -Bm rip_queue.flight_check "$nodes" "$fits" "$extra" "$origin" "$conflict" "$cache" "$out/confirm.json"
"$py" -Bm rip_queue.flight_resonance "$fits" "$extra" "$conflict" "$out/resonance.json"
"$py" -Bm unittest rip_queue.test_flight_{memory,scores,trials,audit,origin,smooth,stability,conflict,check,resonance,receipts}
```

The combined numerical suite passed all 153 tests. All 40 targeted hydrogen checks and 956 simulator tests passed. The two measurement tables and two parity reports match the earlier study byte for byte. The measurement and parity commands retain exit status 1 for the scored discrepancies. No simulator law was promoted.
