# Collect the four pulse studies launched on 15 December 2026

**All 1,141 jobs finished on 15 December 2026.** [Results, limits and verification](followup.md) · [Shared scheduler](https://scheduler.invalid/#studies). Use these IDs for collection. The 397-job [original result](results.md) is a separate baseline.

| Study and dashboard | Jobs | Final job |
|---|---:|---|
| [pulse-receivers](https://scheduler.invalid/?study=d671bdf82c6040bbbcc713980cec7979#studies) | 289 | [957042767c6446a8a299f439f0d7a124](https://scheduler.invalid/api/runs/957042767c6446a8a299f439f0d7a124) |
| [pulse-refinement](https://scheduler.invalid/?study=0b656bb9259d47a683dac7dc5ed3ec09#studies) | 114 | [c516da6829df44b18435cdbf5cc8e6c7](https://scheduler.invalid/api/runs/c516da6829df44b18435cdbf5cc8e6c7) |
| [pulse-spatial](https://scheduler.invalid/?study=07565383c3a4422aaa6320246d9bd7ad#studies) | 397 | [b808623e386c441c88d098daae476357](https://scheduler.invalid/api/runs/b808623e386c441c88d098daae476357) |
| [pulse-support](https://scheduler.invalid/?study=3c57fedd3821459f9e22d93431a01876#studies) | 341 | [7fd684ee6ccd4ea388a1acbe4eae8069](https://scheduler.invalid/api/runs/7fd684ee6ccd4ea388a1acbe4eae8069) |

The receiver study is pinned to `85a6f41a16d64675f44413169db5eb629509bd98`. The three field studies use `008914553e1049eb3322f40537f77beab0373378`. None requires a second launch. The six [64³ cross-checks](https://scheduler.invalid/api/runs/81b4afc2a39741bcaccf657b9b1a035b/evidence) passed the accounting checks. The largest absolute difference from the saved original samples was 4.44 × 10⁻¹⁶ or less. The 512³ replay matched the archived samples within 8.26 × 10⁻¹⁵.

~~~sh
python3 -S -m rip_queue.client studies
for id in d671bdf82c6040bbbcc713980cec7979 0b656bb9259d47a683dac7dc5ed3ec09 07565383c3a4422aaa6320246d9bd7ad 3c57fedd3821459f9e22d93431a01876
do
    python3 -S -m rip_queue.client studies "$id"
done
~~~

For completed final jobs, fetch the compact evaluations with the following commands. For the individual signed records use `python3 -S -m rip_queue.client studies STUDY_ID --fetch`. Verify parent hashes and receipts before publishing a reduction. The local results directory is `build/brain-compute/results`.

~~~sh
for job in 957042767c6446a8a299f439f0d7a124 c516da6829df44b18435cdbf5cc8e6c7 b808623e386c441c88d098daae476357 7fd684ee6ccd4ea388a1acbe4eae8069
do
    python3 -S -m rip_queue.client fetch "$job"
done
~~~

## How to read these results

1. Inspect [receiver timing](instruments.md) in `timing.json`. Look for a common-offset failure on the finer sampling first. Compare the full three-way scores with and without electric timing correction at the same noise draw. Report biases by true speed, especially with independent channel latency. The 2,580,480 paired conditions reuse 36,864 offset and noise draws.
2. In [refinement and spatial updates](spatial.md), read `score.json` and distinguish accounting, accuracy and speed discrimination. Keep all 37 earlier misses. For the 768³ nearest rule check the forecast of 0.768% worst error. Compare the spatial updates at Courant factor 1/4 before using the other time steps. Inspect newly lost cases as well as recoveries.
3. For the [support study](spatial.md#additional-material-assumption), compare the histories with the matched rigid case, then isolate the additional direct source at fixed core history. Separate the zero mechanical coupling case from both coupling signs. The second displacement is a model assumption with no measured material calibration.
4. Keep these simulations out of the empirical score. All 972 local simulator tests and 22 pulse and scheduler tests passed at launch. Both preparations were replayed. The parity register still has 49 open, 3 unscored and 2 merged targets. Logs and tables are under `build/field-and-observer/followup/`.
