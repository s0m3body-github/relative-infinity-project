# Stanford camera calculations on Brain, D1 and D2

23 December 2026 · [Findings](README.md) · [Earlier selection runs](../runs.md) · [Shared scheduler](../../../../../../../../ansible/README.md#queue-a-whole-study)

Collected the earlier pulse refinement `76c77f0ee8fd468296b345a5ec2ec04a` at `9d29fc58d7b9c1127543a48ab088a67acb94c203` first. The controller prepared [the figure coordinates](extraction.md). The scheduled jobs converted the coordinates, fitted the profiles, integrated the pulses, tracked atoms, ran the tests and compared the results. Each archive is the summary returned by a verified scheduler fetch. The inputs field gives the parent IDs and their digests.

| Study or recipe | Private revision | Study ID | Comparison job | Record |
|---|---|---|---|---|
| world-camera-profiles | `f4c35052e7e516fd556f08126db25b36e19eb42a` | `49fb1bb9fe6e4c1085e8d7ba1eb03c05` | `011af6329a3b4b4b84d523004a2b578d` | [overprint](overprint.json) |
| world-camera-profiles | `31141ae4495dcf578315eb05963d4be399f523c0` | `d98643d4bd6347ac89a3022ff175e61e` | `27ecf336bf3a4fe79cfa27170359dcf7` | [profiles_results](profiles_results.json) |
| world-camera-envelope | `07240be51a9b17cdfc8caa0c59dfba3586fcfd84` | `48109af49cca476d895ecfc3d85cf6a7` | `7bbc4a25ff194738a2b4f4e66d409b38` | [envelope_results](envelope_results.json) |
| j0651-debug-regression | `07240be51a9b17cdfc8caa0c59dfba3586fcfd84` | `e568de9402cf42da89ce5102261c3b2c` | `c49427d0ea0042aca823a7d9eba05219` | [regression](regression.json) |
| world-camera-verify | `318cda5995fd8e27aca46c0ce1ac05b9c0164f1e` | standalone | `c87ee7db8eff408d93f2c6f92fa7f522` | exact equality failed |
| world-camera-verify | `d1a60bd9735643ea92c321469d9e539daa3e7f96` | standalone | `df685426953242a79134b35ed24f44d1` | [verified](verified.json) |
| world-camera-paths | `4928501c28f0813899054c2e4c991039df986b38` | `39f727402d5d4a5e9c568b636a2f2f4d` | `2cc4c6e0ac724d7e894312ddc60be981` | [paths_results](paths_results.json) |

## What ran

* Each profile study completed 111 jobs. The first coordinate test caught three overprinted markers in the upper red trace. The second study kept the original input, used unique locations and passed five tests. Both comparisons remain available.
* The 98 envelope jobs completed. The first comparison flagged a probability test at zero velocity. At 60 and 300 µs the independent reference state had both raw transfer probability and norm squared 1.0000000000000053. The revised test checks the norm separately to 10⁻¹¹ and uses the normalized probability, exactly one in both cases. The numerical enclosures and measurement criteria are unchanged.
* The two standalone jobs reused all 97 original parents. The first required identical floating point results and failed. The second checked every parent digest, repeated the three tests, retained both raw excursions and measured a maximum absolute replay change of 1.11 × 10⁻¹⁶ over the result values. The comparison tolerance was 10⁻¹². No new pulse bins were needed.
* All six registered regression jobs completed. All 976 unit tests passed. Each preparation retained 260 cases, 8,926 readings and 55 open priority targets. The measurement and parity jobs include existing discrepancies. The later changes were confined to the separate study, scheduler templates and documentation.
* All 317 trajectory jobs completed, with 52 on Brain, 120 on D1 and 145 on D2. The 312 trajectory jobs used four independent seeds at each of two resolutions. The four test jobs passed 12 camera tests, 14 timing and related checks, 17 clock and exchange checks and 13 phase and three-cloud checks. The reduction found no sampling or test flags. The physical failures remain. No job awaits collection.

## Collect existing results

Run from the root. Each successful fetch writes `build/brain-compute/results/JOB.json`. Read `.files["summary.json"].data` for the archived record. Use status for the failed standalone attempt.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 49fb1bb9fe6e4c1085e8d7ba1eb03c05 --json
python3 -S -m rip_queue.client fetch 011af6329a3b4b4b84d523004a2b578d
python3 -S -m rip_queue.client studies d98643d4bd6347ac89a3022ff175e61e --json
python3 -S -m rip_queue.client fetch 27ecf336bf3a4fe79cfa27170359dcf7
python3 -S -m rip_queue.client studies 48109af49cca476d895ecfc3d85cf6a7 --json
python3 -S -m rip_queue.client fetch 7bbc4a25ff194738a2b4f4e66d409b38
python3 -S -m rip_queue.client studies e568de9402cf42da89ce5102261c3b2c --json
python3 -S -m rip_queue.client fetch c49427d0ea0042aca823a7d9eba05219
python3 -S -m rip_queue.client status c87ee7db8eff408d93f2c6f92fa7f522
python3 -S -m rip_queue.client fetch df685426953242a79134b35ed24f44d1
python3 -S -m rip_queue.client studies 39f727402d5d4a5e9c568b636a2f2f4d --json
python3 -S -m rip_queue.client fetch 2cc4c6e0ac724d7e894312ddc60be981
~~~

## Reproduction

Use the following commands when a fresh comparison is needed. Each study includes its reduction. The revised envelope pin includes the independent norm check. The original pins in the table reproduce the historical test failures.

~~~sh
python3 -S -m rip_queue.client start world-camera-profiles --revision 31141ae4495dcf578315eb05963d4be399f523c0
python3 -S -m rip_queue.client start world-camera-envelope --revision d1a60bd9735643ea92c321469d9e539daa3e7f96
python3 -S -m rip_queue.client start j0651-debug-regression --revision 07240be51a9b17cdfc8caa0c59dfba3586fcfd84
python3 -S -m rip_queue.client start world-camera-paths --revision 4928501c28f0813899054c2e4c991039df986b38
~~~

To repeat the historical audit with the unchanged 97 parents, use the original study ID and the standalone verification recipe.

~~~sh
mkdir -p build/one-rule
python3 -S -m rip_queue.client studies 48109af49cca476d895ecfc3d85cf6a7 --json > build/one-rule/48109af49cca476d895ecfc3d85cf6a7.json
python3 -S -m rip_queue.client submit world-camera-verify --revision "d1a60bd9735643ea92c321469d9e539daa3e7f96" $(jq -r '.stages[0].jobs[].id | "--after " + .' build/one-rule/48109af49cca476d895ecfc3d85cf6a7.json)
~~~
