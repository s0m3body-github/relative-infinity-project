# Node handoff for growing space and material support

## Collected on 21 December

All four studies finished, including the 957 scheduled entries and their four comparisons. D2 completed the additional joint report `077c3f5b9950409c93ebbc9c079f218e`. The client verified all five returned files. The dimensional screen accepts the supplied cubic lattice and rejects the 2D and 4D controls. No tested growth rule made the cut. Deriving three spatial dimensions remains open.

The shared selector and the cosine reference clear the held ion rows. For full sharing, parallel minus perpendicular, the simulated single-outcome difference is −0.0003624 ± 0.0007143. Charging only the selected branch gives −0.2505984 ± 0.0003312 for the competing local probe. Charging both gives exactly zero in this control. Errors here describe simulation sampling. No laboratory measurement of that workload was used. The [prepared-link follow-up](../entanglement/transfer/README.md) tests whether joint readout of a probe and a spin can carry information even with silent marginals.

The cold helium comparison retains a shared gravity discrepancy. Even the conventional TOV calculation misses the white dwarf surface gravity by +25.246 reported widths. None of these idealizations solves the joint calibration. The unmodified register retains 260 cases, including 33 reference-only passes, in both preparations.

## Original submission

21 December 2026 · [Questions and tests](README.md) · [Stellar calibration](../../../gravity/compact_binary/strong_fall/support/elastic/README.md) · [Input IDs](parents.json) · [Scheduler snapshot](node-status.csv)

All four studies were accepted by the shared scheduler. The original source revisions below fix the production alternatives and controls. This note was written after the first packets arrived. The comparisons are retrospective. Preserve the prior optical cloud studies in parallel.

| Study | Entries | Pinned private revision | Automatic comparison |
| --- | ---: | --- | --- |
| [Growing cells and transport](https://scheduler.invalid/?study=6529ee854132472e99456f08ab237539#studies) | 325 | `a693d60fe6111af8275c5778f7dc0d16e69eb224` | `fe16b389057f4b4795917101ea9fa49f` |
| [Shared selection and local work](https://scheduler.invalid/?study=2862fb58a94141db853b7e382bb3e1c7#studies) | 225 | `283606b6956dc3bcccc5775a05ec3eaa70175cbc` | `ccdff117401249a9bb5c7b3196c6cc93` |
| [Stellar structure and optics](https://scheduler.invalid/?study=ad3560a32c3e4e4fbbde691a1de39f3c#studies) | 190 | `52b761d7db989f50484e557aa165c4762052d093` | `59a5c80332604e1c94256c616ec62165` |
| [Load on the same growing graphs](https://scheduler.invalid/?study=1e549e72c7344a02983a8bc3e6dca396#studies) | 217 | `254ac30906ad4e1b343d6ccf22dfb19592d49298` | `bfa5f18d5039472a82385b4f945c9131` |

The [combined assessment](review.py) is `077c3f5b9950409c93ebbc9c079f218e` at `5e4f3dd9ffdbdbc0bf05ecfead7961ac966d5b2e`. It waits for the four analyses, five pilots and eight regression or calibration jobs. Verify the input hashes and receipts through the client. A diagnostic status records successful computation. The physical decisions are inside the files.

## Early evidence

* Five growth checks passed on Brain, three detector checks and six matter checks on D1, and five loaded-path checks on Brain. Brain also ran the two-coordinate stress test above the sampled density grid for the free, repulsive and helium materials. All five pilot IDs and revisions are in the input manifest. D1 and D2 both returned production graph samples. The assignment file is a dispatch snapshot. A dash means no recorded worker at the time of collection.
* Brain completed the 968-test simulator replay `08f429a1eba148ddb14323d113408bb8` with no failures or errors. The two base measurement replays `93220de6a5f542628595439164391fd3` and `9113779011ae4dc4a0fea8983d112935` each preserve 131 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only successes. Retain the [separate published 261-case reconciliation](../../../gravity/compact_binary/strong_fall/support/runs.md#completed-comparisons-on-21-december).
* The variable-support optical packets for two, four and eight independent bonds, respectively `1533ffaf317741f695201025f77ae815`, `7ea6713179ce480581b4fd3425571676` and `f8830cffc4cb47008b28ac0b442f9700`, predict +4.6241%, +4.6209% and +4.6145% shadow shifts. The 16 and 32 bond packets `fbcba79dcc4d401487735efe309f0dd2` and `8086f3e605f640c784f1a188256afaf2` give +4.6017% and +4.5761%. All five remain outside the nominal VLTI 68% interval and inside the Keck interval, with S2 primary and flagged tails of 0.5754 and 0.0259. Keep all other image variants and the velocity feasibility tests separate.
* The exact ring control `63c84c68ca3c40cd9f74e67d01720476` on Brain uses 4,096 cells, a 0.5 central load and an eight-hop grounded radius. The sampled 32-step outward walks plus retracing use 8.082 distinct contacts on average with free motion, and 32.0 with immediate reversal suppressed. The pair-product budget permits the two clocks to read 26.6359 counts each for an echo with 17.1006 expected one-way steps. The mean-input alternative needs probabilities above one at two grounded points. This deliberately one-dimensional case checks the instrumentation.
* D1 packet `f671baef8e514cd6a1aa69c4633bdce6` uses that same geometry. One of its sampled former neighbours is now 217 ordinary hops away. Giving it a traversable bond reduces the minimum to one. This illustrates the difference between storing a relationship and allowing transport over it. It is a synthetic example.

## Collection

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client status 077c3f5b9950409c93ebbc9c079f218e
python3 -S -m rip_queue.client fetch fe16b389057f4b4795917101ea9fa49f
python3 -S -m rip_queue.client fetch ccdff117401249a9bb5c7b3196c6cc93
python3 -S -m rip_queue.client fetch 59a5c80332604e1c94256c616ec62165
python3 -S -m rip_queue.client fetch bfa5f18d5039472a82385b4f945c9131
python3 -S -m rip_queue.client fetch 077c3f5b9950409c93ebbc9c079f218e
~~~

Fetch completed jobs only. Read the verified JSON in `build/brain-compute/results`. The joint file is `comparison.json`. Check the known-dimensional controls first, then the full curves, pulse flux, paired geometry, impossibilities at the boundary and in the interior, and the difference between balanced and selected local work. For stars, retain branches, numerical flags, the cold companion optical result, heavy mass witness, adverse orbit and both priors. A measured mean count on simulated walks cannot replace the complete contact distribution or calibrate a star without a material law. No registered case has been changed.
