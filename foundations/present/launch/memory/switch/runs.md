# Finite readout evidence and reproduction

[Questions and results](README.md) · [Inventories](inventory.json) · [Earlier studies](../runs.md)

Collected the five earlier clock reductions and the public projection of the previous architecture review first. All six matched the issued records byte for byte. The designs below were registered separately on 28 December 2026 UTC. Each successor had access to the preceding findings. The working pins identify computations and the links to the receipts identify public design revisions.

| Receipt | Study | Working pin | Entries | Design, implementation and readings |
|---|---|---|---:|---|
| [15:31:23](push.json) | present-crossing | `c2b07c7e` | 129 | [Plan](protocol.md) · [Issued comparison](https://github.com/s0m3body-github/relative-infinity-project/blob/09850437c0e8d64672846598542950a3559f03ac/foundations/present/launch/memory/switch/contact_study.py) · [First crossings](crossing.json) |
| [15:35:59](scale-push.json) | present-length | `36c9b069` | 59 | [Correction](scale-plan.md) · [Both durations](scale_study.py) · [Timing](length.json) |
| [15:35:59](scale-push.json) | present-return | `bb456105` | 89 | [Plan](return-plan.md) · [Sections](return_study.py) · [New starts](return.json) |
| [15:41:55](spectrum-push.json) | present-spectrum | `23af4acb` | 89 | [Plan](spectrum-plan.md) · [Track](spectrum_study.py) · [Test](spectrum.json) |
| [15:45:59](balance-push.json) | present-balance | `073e2326` | 102 | [Plan](balance-plan.md) · [Opposite contacts](balance_study.py) · [Test](balance.json) |
| Shared controls | architecture-review | `914fda87` | 11 | [Independent record checks](../../../../../simulator/lab/clock_memory.py) · [Public reduction](regression.json) |

## What to compare

* **Same inputs.** [Replay the first switch](contact_study.py) on the older releases. Keep the 110/128 two-block and 127/128 full readings, their unresolved cases, separate and pooled work, robust signs and old wrong reading. The six old apparatus flags and their review belong to the initial geometry error. Find the original source bytes in [the pinned archive](../../../../../simulator/lab/issued/present-crossing.v1.zip). The active implementation has the corrected geometry.
* **New starts.** Each new flight bank contains both histories for four signed strengths at 16 separations. A key gives inverse pitch, distance numerator and signed amplitude in thousandths. Divide the numerator by 16 in the first temporary test and 32 in the next two. The initial mesh is 1/64. Every row labelled fresh is followed by the corresponding older start. All three groups have 128 main decisions. Training uses only 136 coarse releases. Consult each design for the different held-out starts.
* **Numerical checks.** Compare both integrations and refinement. The largest work discrepancies in meter units were below 0.000016 in the original sweep, 0.000056 in the section study, 0.00053 in the harmonic study and 0.00158 across the two-arm trajectories. These include an independent time formulation and a coarser displacement step. The two-arm figure is per carrier. Signs were separately checked after the subtraction. No error enclosure extends to the original field solution, a threshold exactly on a bin edge or physical uncertainty.
* **Interpretation.** Scores are pairs of correct and unresolved counts. Subtract both from the total for the wrong count. Work is in units of $10^{-10}$. Where the individual arm outputs are retained, the incoming reserve has already been subtracted. Only the rounded local kinetic difference is classified. The source history and simulation checks are available to the scorer only.

## Reproduction

The central simulator uses Python's standard library to verify the ten mathematical contracts from the reciprocal recorder to the differential readout. The checks independently reconstruct decisions from stored data, including the two missed forecasts. They do not execute the archived C++ or Python programs.

```sh
python3 -S -m simulator.lab verify present-memory.v1 present-hold.v1 present-twins.v1 present-work.v1 present-work-check.v1 present-crossing.v1 present-length.v1 present-return.v1 present-spectrum.v1 present-balance.v1
python3 -S -m unittest simulator.lab.test_clock_memory
```

For fresh numerical reproduction from the repository root use Python 3.12 with NumPy and g++ supporting C++17. The cluster runs each trial separately followed by its dependent review. A serial equivalent follows. Native floating-point differences can affect readings near a rounding boundary. All studies keep the specified input archives fixed. Use the issued revision for the original incorrect length calculation.

```sh
mkdir -p build/impact
python3 - <<'PY'
from foundations.present.launch.memory.switch import contact_study, scale_study
from foundations.present.launch.memory.switch import return_study, spectrum_study, balance_study

for study in (contact_study, scale_study, return_study, spectrum_study, balance_study):
    rows = {k: study.evaluate(k) for k in study.PARTS}
    print(study.__name__, {k: v["flags"] for k, v in rows.items() if v["flags"]})
    review = study.review(rows)
    print(review["flags"], review.get("fresh", review.get("primary", review.get("table"))))
PY
```

## Review of shared experiments

All 479 entries completed, 35 on Brain, 214 on D1 and 230 on D2. The scheduler records 464 diagnostics, one pass and 14 gaps. Six incorrect length controls and their first reduction account for seven gaps. The two missed temporary forecasts account for two. The other five are the two historical measurement preparations, their two parity checks and the shared reduction. These are counts of scheduler entries.

The [shared review](regression.json) passed 1,072 simulator and 140 study tests. The 52 archive verifications and three fresh calculations retain twelve flagged studies, including the original instantaneous forecast, the first finite controls and the two missed forecasts. For each preparation the 261 measured cases and 9,284 observations retain 132 joint passes, 83 joint gaps, 33 reference-only and 13 candidate-only passes. The stage-survival report matches all 261 case digests. The ideal preparation matches 258. Its full hash starts with `d529d765`, a [previously diagnosed arithmetic variant](../../../../../simulator/lab/arithmetic.md) affecting the narrow Stanford Bragg phase, three-cloud gravity phase and tungsten source. The mechanical memory studies add mathematical checks. The measured register and its scores are unchanged.
