# Evidence for travel and delayed copies

[Results](README.md) · [Timing proof](timing.md) · [Gain proof](synthesis.md) · [Inventory](inventory.json) · [Previous review](../veto/regression.json)

The designs were published on 28 December 2026 UTC. The working pins identify computations. Each study includes all independent trials, its controls and one dependent review. All 364 entries completed, with no numerical or forecast flags.

| Design issue | Study | Working pin | Entries | Inputs, source and results |
|---|---|---|---:|---|
| [17:55:25](push.json) | present-coast | `51b903be` | 216 | [Design](protocol.md) · [Approach](approach.py) · [Contact](passage.py) · [Study](coast_study.py) · [Data](coast.json) |
| [18:02:25](synthesis-push.json) | present-synthesis | `6783a5d7` | 148 | [Design](synthesis-plan.md) · [Copies](synthesis.py) · [Study](synthesis_study.py) · [Data](synthesis.json) |

## Travel

A key such as `64_1686_-70` encodes inverse pitch, distance in thirty-seconds and signed radial velocity in thousandths. Each pair is fresh first, older second. The 192 new paired releases keep the same 64 initial configurations at each of three pitches. The nine-way intersection also keeps the same history within each pair at a speed of 99%, 100% and 101% of nominal. Each score is correct, blank, wrong and eight times the total loss. The loss of one mistake equals eight blanks. The additional output from the reviewer never enters the latch.

* In `results.shape.layout`, the approach lengths are divided by nominal speed. Times are in model units. `bias` is fractional frequency error, `speed` the forward speed ratio and `relative` the lateral speed of either half with opposite sign on its partner. The folded wells require about 0.160 contact lengths of depth at nominal speed. The longer original well takes about 0.319. The shared-frequency design with tail occupies about 0.322 on the longer side, including the tail.
* Each paired reading contains both impulses, then both absolute exit times measured from release. A direct single reading has one of each. The `shaped`, `cancel`, `reverse` and `together` settings have a reversed second contact. Apply that sign before comparison. The stored `changes` use the physical port order against the two returns. For a comparison of like phases, match the second plain return to the first shaped contact, and the first plain return to the negative of the second shaped contact. The portable check reports both the number of phase-aligned pairs that differ and their maximum continuous difference.
* `return` has two well frequencies. `tail` has one with extra travel. `fold` has shortened waits and reversed odd attachments, and `bare` omits this reversal. On the coarse sample a 0.1% common frequency error gave 117 or 110 correct and no mistakes. A 1% opposite frequency error gave 75 or 102 blanks. A relative sideways drift of magnitude 0.0001 in both approaching guides gave 31 or 27 wrong. These controls are predictions of a deliberately perturbed apparatus.
* The later reference in `reference` is a possible physical distinction evaluated from the spring trajectories. Its columns give the first position a fixed interval after each exit and the maximum state difference after comparing at the same later time. On the 128 new coarse recordings the greatest opposite-sign residual was below 1.1e-14 while the largest individual difference exceeded 35 in the scaled coordinates. The largest common-time difference was below 7.1e-11.
* The earlier 128 guided histories reproduced each original mark for the duplicate at opposite phases and for all three shaped orders. The earlier two ambiguous raw single impulses changed sign across the grids but stayed below threshold. The original seven-pitch challenge and both 1709, +72 errors remain in `audit.controls`. All five [component tests](test_coast.py) passed.

## Delayed copies

The second experiment reused both grids from [the previous two-contact data](../veto/veto.json). It did not use the new travel releases. The original shaped target has the first mark oriented positively and the second negated. The ordinary positive shift now goes in the first slot to match phases directly.

* The shape check estimated nonzero matrix coefficients at all harmonics from zero through 16. The largest complex moment error for the positive channel was below 2.7e-16. Its recovered quadratic form differed from the derivative target by less than 3.8e-17 in Frobenius norm. Retaining only the largest weight gave about 0.00116 and the single ordinary shift about 0.000843.
* `readings.signed` and `exit` retain the individual contributions and arrival times for both channels at the minimum gain. `raw` is their signed sum per channel. `marks` rounds the sums and `separate` rounds before adding. `answer` and `digital` store the two decisions. The values in `target` are the original oriented impulses. `words` lists indices where either target mark changed, and `changed` lists changed final decisions. Indices start at zero. The meter had to retain the first contribution for as much as 25.011 time units.
* On the archived fresh 1709, +72 case at pitch 1/64, reducing the amplitude to half and then a quarter lowered the maximum departure from the leading prediction, normalized by amplitude squared, from 0.007859 to 0.001943 and 0.000485. These are finite-amplitude checks. The equality proved in [the derivation](synthesis.md) is a first variation.
* The seven earlier fresh challenges all produced a blank. The six silent inputs gave blanks. Full replacement gave identical responses within each pair. The three [component tests](test_synthesis.py) include extremal harmonics, incomplete arrivals and the two extreme mass fractions.

## Numerical checks and reproduction

The [completed simulator review](regression.json) at `8ba903eb` covered 64 contracts and 274 assumption definitions. All 1,075 simulator tests and 140 study tests passed. The two new archive checks raised no flags. Every existing flag, both full measurement report hashes and the priority results matched the [preceding review](../veto/regression.json). Each preparation retained 261 cases and 9,284 observations with 132 joint passes, 83 joint gaps, 33 reference-only passes and 13 candidate-only passes.

Against the older frozen baseline, stage survival matched all 261 case digests. Ideal matched 258. The [known arithmetic differences](../../../../../../../simulator/lab/arithmetic.md) remain in the Stanford narrow Bragg, three-cloud gravity and tungsten-source phases. Both measurement replays and both priority checks retained scientific gaps. None of the seven tested assumption changes earned replacement credit.

The [portable checks](portable.json) at working revision `8ba903eb` independently reconstructed the two new contracts. At nominal speed, matching by effective phase gave maximum continuous discrepancies of 0.593112, 0.590351 and 0.589252 in order of increasing resolution. The second experiment uses a wait of $h$ for the positive shift and $T-h$ for the negative shift in its ordinary control. The first uses $T+h$ and $T-h$. The extra free period at nominal speed preserves spring phase, while changing the time the first mark must be held. The portable verifier reconstructed the signed sums for all 256 archived history and pitch combinations and checked the two sets of Fourier moments.

Independent integration of the harmonic return differed from the analytic time by less than 2e-11. The mechanical trials used a position integrator at 1/1024 and 1/2048 and an individual-parts integrator in time. The comparison included the free transverse motion before entry. The maximum discrepancies were below 0.000061 for travel and 0.000022 for delayed copies. Energy defects stayed below 0.000025 and 0.000012, respectively. Neither study encountered conflicting integer marks across fine solvers. These are numerical checks on the given data. They supply no continuum error bound or physical calibration uncertainty.

For independent verification in a scheduled job or an external checkout, use the repository root.

```sh
python3 -S -m simulator.lab verify present-coast.v1 present-synthesis.v1
python3 -S -m unittest simulator.lab.test_clock_memory
```

For fresh computations start each named study at its working pin through the scheduler. The manifests include the tests and enforce the complete parent set. An external checkout with the study dependencies can repeat an individual study as follows, exchanging the module for `synthesis_study` to check the second experiment.

```sh
python3 - <<'PY'
from foundations.present.launch.memory.switch.transit.coast import coast_study as study
rows = {p: study.evaluate(p) for p in study.PARTS}
print({p: row["flags"] for p, row in rows.items() if row["flags"]})
print(study.review(rows))
PY
```
