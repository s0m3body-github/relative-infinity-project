# Expansion, local clocks and work on bound matter

24 December 2026 · [Findings](README.md) · [Queue](../../../../ansible/README.md#queue-a-whole-study)

Collected [all 349 angular jobs](../reaction/source/isotropy/runs.md#collect-first) first. Brain, D1 and D2 ran the numerical studies through the shared scheduler. Every comparison below has been collected. Source commits are on the private scheduler repository.

| Recipe or study | Revision | Study ID | Final job or single ID | Record |
|---|---|---|---|---|
| `world-expansion-rates` | `72b0c5904eca951901390acfa1e087674e97a9e7` | [`2bb6a47438ae42608e15265c35e7f1d0`](https://scheduler.invalid/?study=2bb6a47438ae42608e15265c35e7f1d0#studies) | `6ea7299f56c4418c8d6efe624da7f9e0` | 28 jobs, rates and controls |
| `world-expansion-balance` | `d99654962a47922136a6653582386a75624723cb` | single | `40150e7396244d7aa52e5f55858442bd` | Rapid limit, three tests |
| `world-expansion-memory-check` | `9201e08317c4cc4541108252e19e5068235453fa` | single | `e58b9def655d4e5895480d650d99a059` | History checks, four tests |
| `j0651-debug-regression` | `9201e08317c4cc4541108252e19e5068235453fa` | [`a8c89509d94048f2b03392b625e32def`](https://scheduler.invalid/?study=a8c89509d94048f2b03392b625e32def#studies) | `706a88eb52f14f39aba881629e503340` | 6 jobs, both preparations |
| `world-expansion-memory` | `4cbaf26b5d3991719c382315c0dfa8458476c899` | [`82011b28824e4d149576b607d777a5ec`](https://scheduler.invalid/?study=82011b28824e4d149576b607d777a5ec#studies) | `25b582d28ce440dd909e7588b5f249fc` | 90 valid, 18 export errors and blocked score |
| `world-expansion-warm` | `9296428c82fa9e58d23c6c06887d3667d7125adc` | [`0cddb00d0de8442c8865e5b8e093ebff`](https://scheduler.invalid/?study=0cddb00d0de8442c8865e5b8e093ebff#studies) | `827882b57bcf42a8b2735bfcde96b99e` | 18 replacements and five checks |
| `world-expansion-recover` | `9296428c82fa9e58d23c6c06887d3667d7125adc` | single | `040432cbe8784eefb190024dc69f54a4` | Combined score using 109 parents |
| `world-expansion-elastic` | `49e2059eb8b2a14c8079c4420885b99998fcfda4` | [`1f5581ac1416448eb17312c934500077`](https://scheduler.invalid/?study=1f5581ac1416448eb17312c934500077#studies) | `4b898a9f2a764129a251a55e2eccee07` | 20 jobs, two-layer test flagged |
| `world-expansion-ceiling` | `da5580da3bd5e8f2ed26403b31706662243859f0` | single | `b5b7da3958c14078a4193e1f36e8169b` | Four tests and continuous heat ceiling |

## Collect and reproduce

From the project root, check the exact revisions and successful parents. Retain the flagged and recovered runs together. Fetching the following packets returns existing work.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 2bb6a47438ae42608e15265c35e7f1d0
python3 -S -m rip_queue.client studies a8c89509d94048f2b03392b625e32def
python3 -S -m rip_queue.client studies 82011b28824e4d149576b607d777a5ec
python3 -S -m rip_queue.client studies 0cddb00d0de8442c8865e5b8e093ebff
python3 -S -m rip_queue.client studies 1f5581ac1416448eb17312c934500077
python3 -S -m rip_queue.client fetch 6ea7299f56c4418c8d6efe624da7f9e0
python3 -S -m rip_queue.client fetch 40150e7396244d7aa52e5f55858442bd
python3 -S -m rip_queue.client fetch e58b9def655d4e5895480d650d99a059
python3 -S -m rip_queue.client fetch 706a88eb52f14f39aba881629e503340
python3 -S -m rip_queue.client fetch 827882b57bcf42a8b2735bfcde96b99e
python3 -S -m rip_queue.client fetch 040432cbe8784eefb190024dc69f54a4
python3 -S -m rip_queue.client fetch 4b898a9f2a764129a251a55e2eccee07
python3 -S -m rip_queue.client fetch b5b7da3958c14078a4193e1f36e8169b
jq '.files["summary.json"].data | {tests, flags, positive, decisions}' build/brain-compute/results/6ea7299f56c4418c8d6efe624da7f9e0.json
jq '.files["summary.json"].data | {flags, missed, forecasts, maximum, counts:.counts.all}' build/brain-compute/results/040432cbe8784eefb190024dc69f54a4.json
jq '.files["summary.json"].data | {flags, tests, previous, rows}' build/brain-compute/results/b5b7da3958c14078a4193e1f36e8169b.json
~~~

Archive the summary payload with `jq -ce '.files["summary.json"].data'`. The [rate comparison](rates_results.json), [rapid response](balance_results.json), [initial controls](memory_checks.json), [all histories](memory_results.json), [seismic comparison](elastic_results.json), [small-layer audit](ceiling_results.json) and [full regression](regression.json) are the returned records. The radiation and solar rate readings use their own original units. D and C are per Julian year. The distance columns in the rate summary use zero, the generous solar ceiling and both central expansion inputs in microwave then local order.

- [Rates](rates.py) checks four new cases and 28 earlier unit tests. The clock baseline uses the existing 78 window weights. The solar baseline independently rebuilds the two rates. Binary settings are read from the frozen selection, with the three Galactic columns and five motion choices recomputed separately on all 401 distances.
- [History comparison](survey.py) uses keys expansion input, time history, exposure index and initial preparation. Use `times`, `ages`, `residence` and `columns` for the array order. The heat and escaped energy arrays cover the four finite thermal delays only. The power array also has prompt and retained endpoints. Thermal units in the full-history packet use b = 1. The `strong_prompt` and related counts permit an inferred common invisible fraction, in contrast to the pure heat `prompt` decision. The allowed solar value uses the generous envelope. Equal clock responses cancel.
- The first history run failed to serialize a NumPy boolean on the 18 preloaded mixed backgrounds. Its dependent score never ran. Preserve that attempt. The correction cast the initial strain to a native scalar and added an output regression. [The combined score](recover.py) accepted only the original 90 other jobs and the 18 appropriate replacements, plus the revised tests. It checks full source hashes for both groups and the exact parameter grid. The original packets remain in the queue. A future complete run of `world-expansion-memory` on corrected code has its ordinary dependent score and needs no recovery job.
- The first [elastic comparison](elastic.py) returned all 18 numerical rows, with a separate failure on a one-unknown library solve. [The audit](ceiling.py) checks the correction, a single sphere, additional resolution and both polynomial profiles. The [time-independent bound](elastic.md#all-response-times) assumes small strain along the entire history.
- The full regression at the physical memory revision replays both measurement preparations and both parity reports. A scientific gap in each is expected. The test results and both report summaries agree with the [preceding run](../reaction/source/isotropy/torque_regression.json). The subsequent output conversion and independent material calibration do not change simulator code.

For a new experiment use `python3 -S -m rip_queue.client start NAME --revision REV` for a study and `python3 -S -m rip_queue.client submit NAME --revision REV --key KEY` for a single job. The table identifies the pinned revisions. Use the corrected revision or later for a clean memory or seismic replay. The recovery reduction is for the original parent set only.
