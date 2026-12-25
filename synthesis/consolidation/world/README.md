# One energy account

**25 December 2026 · [Two clocks and one exchange history](relational/README.md)** A finite source and a returning signal test how recoil changes a clock. The [simulator programme](../../../simulator/programme.md) keeps the common-law assessment beside the experimental register.

**Evidence and tooling preview · 23 December 2026**

What happens if you use the same energy to set a clock’s rate, carry a signal and charge the orbit that emitted it? For a steady circular orbit, an entire family of delay models gives the same answer. Change the masses and the same calculation can move outside the measured interval.

[**Download the standalone replay**](https://github.com/s0m3body-github/relative-infinity-project/releases/download/v2026.12.23-preview.1/Hajduch-world-replay-preview.zip) · [Equations and assumptions](MODEL.md) · [Python model](../../../simulator/world.py) · [Signed comparisons](scores.json)

## Reproduce ten readings

Use Python 3.12 from the repository root or the extracted ZIP. The replay needs only the standard library.

~~~sh
python3 -S -m unittest simulator.test_world
python3 -S -m simulator.replay_world
python3 -S -m simulator.replay_world --json
~~~

The [inputs](../../../simulator/world_inputs.json) separate the preparations from the expected answers and observations. The [replay](../../../simulator/replay_world.py) computes one clock lift, the critical ray for two Sagittarius A* priors, four eccentric orbital derivatives and three choices of mass for one circular binary. Each residual is prediction minus observation. The numerical check asks whether the code reproduces the saved forecast. A reproduced forecast can miss the measurement.

## The same clock with three mass choices

For the eclipsing white dwarfs J0651, the [survey](https://irsa.ipac.caltech.edu/Missions/ztf.html) and early timing calibration give a period derivative of −8.987 with a widened acceptance interval from −9.5225 to −8.4557, in units of 10⁻¹² seconds per second. Keep zero spin. Only the mass inputs change between rows.

| Masses in Suns | Earlier fixed quarter | Reduced rule | GR | Reduced result |
|---|---:|---:|---:|---|
| 0.247 and 0.490, central Brown values | −5.496 | −7.703 | −7.703 | Miss |
| 0.277 and 0.520, selected with timing | −6.630 | −8.931 | −8.931 | Conditional pass |
| 0.340 and 0.580, earlier broad example | −9.189 | −11.656 | −11.656 | Earlier pass lost |

These are three calculations on **one observation**. The second row demonstrates feasibility at masses selected with the timing measurement. It cannot count as an independent prediction. The eleven later journal eclipses still fail a separate check.

For a circular source the signal repeats in the rotating frame. A normalized sum of delayed copies therefore has exactly the same steady amplitude, regardless of how much went into storage. This lets us remove the stored fraction and the individual return times from that reading. The inertia of a spinning star still matters.

For the four eccentric binaries the shape of the delay distribution can change the central prediction. The original timing decisions survive every nonnegative normalized response supported within one orbital crossing, under the [stated continuity and calibration assumptions](MODEL.md#what-a-memory-can-change). Both long-delay controls fail. In J1757 the central distance estimate still misses even though the allowed input range passes.

## Inspect the larger comparison

The [historical register](../../../simulator/measurement-results.csv) retains all 261 cases and their verdicts. The preview revisits the selected general and special relativity comparisons in both preparation modes. The [archived scores](scores.json) report the same decisions in both modes.

| What was checked | Result |
|---|---|
| 49 direct whole cases | All retain the required decision |
| 13 earlier failures | Each has a replacement among those same 49 |
| 19 separately scored components | All retain their required decisions |
| Additional Brown calibration of J0651 | Conditional at the timing-selected example |

These counts overlap. A repeated observation, a new reduction of the same data and a new experiment have different evidential weight. The archive also records three shared whole-case misses, the hydrogen 6P and repeated 8S/8D comparisons and the EPTA reduction of J1012.

In a **full repository checkout**, run the following audit.

~~~sh
python3 -S synthesis/consolidation/world/check_scores.py
~~~

The [audit](check_scores.py) checks the ZIP manifest, the replay files, the mapping of earlier failures to replacements and the original criteria, verdicts and reading counts against both preparations. In `scores.json`, `readings` holds the measured values, earlier predictions (`hajduch`), new predictions (`reduced`), reference predictions (`standard`) and residuals. Use `aliases` to trace a replacement back to the previous failure. The `contacts`, `support`, `optical` and `laboratory` sections retain additional controls.

The ten-reading replay starts from supplied physical inputs. The wider comparison uses archived observations, trajectories and instrument reductions. The public audit checks their recorded outcomes. It does not refit spectra or reintegrate the solar system. The model assumes a stationary exterior, universal coupling to supported energy and two transverse radiation components. Their derivation from a proposed limit on local change remains open. Matching results under shared assumptions cannot establish an advantage over GR or SR.

## Credit and files

Martin Hajduch founded the Relative Infinity Project and originated its physical proposal. The project provides the software. OpenAI Codex assisted with the derivations, code, calculations, checks and writing. [Contributions and limits of the review](../../../repo/publication/evidence/contributions.md) · [License](../../../LICENSE) · [Original comparison review](../../../repo/publication/evidence/README.md)

The [ZIP in this checkout](Hajduch-world-replay-preview.zip) was prepared on 22 December. Its SHA-256 is `49bae1f1ab207d6772abcf21be2ba62cf8a453be1199744d314b5c204ff331d1`.
