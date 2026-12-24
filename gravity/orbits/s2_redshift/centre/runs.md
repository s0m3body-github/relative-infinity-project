# Galactic Centre studies on Brain, D1 and D2

[Completed results and limitations](results.md) · [Offline verification](results.md#audit)

**16 December 2026** · [Live dashboard](https://scheduler.invalid/#studies) · [Frozen inventory](studies.json) · [Previous campaign and original failure](../../../../build/field-and-observer/joint/status-2026-12-16.md)

The scheduler accepted 1,827 jobs in six studies. Do not start a second copy. The radio study has separate terminal jobs for measured visibility transfer and simulated substitutions.

| Study and ID | Jobs | Pinned revision | Terminal evidence |
|---|---:|---|---|
| s2-precision [c42123ad07c84ed788b02839d5849063](https://scheduler.invalid/?study=c42123ad07c84ed788b02839d5849063#studies) | 49 | `e956e8f07d67853eaf775f49340c8848cc266e9a` | [0dd1bc48eb6943b795f6f1ef02860b41](https://scheduler.invalid/api/runs/0dd1bc48eb6943b795f6f1ef02860b41/evidence) |
| centre-exp [ec0fd90888f94dd78666c484854baa32](https://scheduler.invalid/?study=ec0fd90888f94dd78666c484854baa32#studies) | 332 | `6e7d8ceb2c70b1e24da5af28324574ca5cf8ff8a` | [235525e0642c4af481d61724f8e6bcc6](https://scheduler.invalid/api/runs/235525e0642c4af481d61724f8e6bcc6/evidence) |
| centre-gr [4f82ff10fcd243f48b79501496762022](https://scheduler.invalid/?study=4f82ff10fcd243f48b79501496762022#studies) | 332 | `6e7d8ceb2c70b1e24da5af28324574ca5cf8ff8a` | [89666199e0264ae8a052c019e92c8d89](https://scheduler.invalid/api/runs/89666199e0264ae8a052c019e92c8d89/evidence) |
| centre-mutations [6e09b430c2f145cbb4c16db1abcc5f17](https://scheduler.invalid/?study=6e09b430c2f145cbb4c16db1abcc5f17#studies) | 326 | `6e7d8ceb2c70b1e24da5af28324574ca5cf8ff8a` | [1885e1ca1f7a4037ae2d6b5911900d81](https://scheduler.invalid/api/runs/1885e1ca1f7a4037ae2d6b5911900d81/evidence) |
| centre-radio [cdcfda2a5a7448a593ef3a870af2ef01](https://scheduler.invalid/?study=cdcfda2a5a7448a593ef3a870af2ef01#studies) | 377 | `21ab913ea74f87abaf877044f53265287abafc7b` | [50104715b53641ceba910435140cf040](https://scheduler.invalid/api/runs/50104715b53641ceba910435140cf040/evidence) · [cdc6d603ff834682b904d8d2db27c31b](https://scheduler.invalid/api/runs/cdc6d603ff834682b904d8d2db27c31b/evidence) |
| centre-field [36e78fdaf2de4211864f4db52facc4db](https://scheduler.invalid/?study=36e78fdaf2de4211864f4db52facc4db#studies) | 411 | `88bd84b3409a184ca6ddcfd827ddd47f82ffeffb` | [82e4bf6aac5742fba529f503fe2e12ef](https://scheduler.invalid/api/runs/82e4bf6aac5742fba529f503fe2e12ef/evidence) |

## Completed precision check

The [recheck of the frame omitting IRS 15NE](repair.md) passed. The entire chain of 49 packets was verified. The hosts supplied 23 jobs on D1, 21 on D2 and five on Brain including the reduction. The worst pairwise spread was 0.006735 km/s on spectra and 0.00002476 mas on sky, below the original limits. All three settings gave the same joint tails of 0.37743 with the clock terms and 0.01946 without. All fits resolved. No additional independent measurements enter through the repeated settings.

This provides a separately verified result for the one missing calibration of the earlier shared-orbit calculation. Across its eleven calibrations ten now support the shared clock terms at the original 5% threshold. All eleven reject the refitted omission. Including the confused September observation still fails for both. The old failed jobs and the original numerical discrepancy remain. These results do not score the new independent dynamics.

## What to collect

1. [Orbital dynamics](README.md) compares 15,360 resampled fits across two main models and five changes. Keep each law's early orbit, mass and distance, signed records and predictions together. Separate the primary and adverse sensitivities. Numerical instability blocks a credit.
2. [Radio transfer](radio.md) uses released EHT data. Compare each saved stellar state with its matching orbit fit before claiming a common solution. Keep a calibration discrepancy over the original tolerances open. Inspect the held loss and the signed closure products, convergence, day, band, pipeline and the simulated cases that hide a wrong law. The measured and artificial records have separate final packets.
3. [Local field dynamics](field.md) compares two kinetic assumptions, five static exteriors, two loads and five signed pulse preparations with four mesh sizes. Preserve the solar and shadow comparisons separately. A pulse comparison supplies no empirical gravity speed.

After the named study finishes, collect it from the project root using the corresponding ID and name in the table. The verifier checks revisions, receipts and the complete dependency graph against the downloaded terminal packets. It also reproduces the precision decision. Keep the reported terminal digests for comparison with the scheduler.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies STUDY_ID --fetch
OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 build/lunar-rotation/env/bin/python -B -m gravity.orbits.s2_redshift.centre.collect STUDY_NAME
~~~

The 25 local study checks, 49 gravity control checks and 972 simulator tests passed at launch. Both measurement preparations were replayed. Each parity register retains 49 open, three unscored and two merged entries. Logs are in build/field-and-observer/centre/.
