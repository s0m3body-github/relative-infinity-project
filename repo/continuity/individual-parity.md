# Collect the individual GR/SR comparisons

[23 December review on common inputs](../../synthesis/consolidation/world/status.md) · [24 December full simulator replay](../../cosmology/emergent/turn_regression.json) · [Current session handoff](README.md#current-research). The clock publication leaves both measurement preparations unchanged. The selected 62 whole cases and 19 components are a subset of the full register. The extra J0651 calibration remains conditional.

22 December 2026 · [Current assessment](../../synthesis/relativity/individual/README.md) · [Frozen choices](../../synthesis/relativity/individual/protocol.md) · [Queue](../../ansible/README.md#queue-a-whole-study)

Keep each calibrated experiment as a regression test while simplifying [the common simulator](../../simulator/programme.md). Preserve failures, repeated measurements and the assumptions behind each recovery. Compare each change against the complete set of affected observations. All calculations go to the shared scheduler.

| Study | Private revision | Study ID | Final job |
|---|---|---|---|
| individual-original, 9 jobs | `03092748cc81da7b4356b3ec7c22662d82172227` | `7b521bc6604e48938484497f014e1dee` | `b18f9a5d662f4161aef5d90ea4189024` diagnostic |
| individual-shadow, 22 jobs | `5c47fe900cac98de41fcb10ced85c8154609a560` | `891882647ab64bbf8c759a91a7fb29aa` | `b377db72c3d645eead2ae713696b17a4` pass |
| individual-brown, 17 jobs | `add16ac31eb0715e40f8046e7a5ec7142d222ef8` | `8c297e7aa3aa443297817d56d8b05024` | `6e70ba321a7f444188b4382636d2c116` failed a bitwise comparison |
| individual-brown-score, one replacement comparison | `7fedb7444c4a15cf6039866d22fd2e1ae4fcf493` | All 16 original parents | `ceae77e6327a44b1aa2d2c224e409f1b` pass |

The original run used the released overlay and retained the expected discrepancy exit code from each complete replay. Test groups passed. The two summaries are [original.json](../../synthesis/relativity/individual/original.json) and [shadow.json](../../synthesis/relativity/individual/shadow.json). Their full fetched packets have SHA-256 digests `c2c5adf9d78b6d507155dc73a17fe129d8227ef3a70e4650ed9975bef08bd182` and `4bf0dd8a4ecc83e2c2b6c539e368b4f15a86a226c1fc1cb879f1cd0676894462`. To read them again, use the root of the project.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 7b521bc6604e48938484497f014e1dee --fetch
python3 -S -m rip_queue.client studies 891882647ab64bbf8c759a91a7fb29aa --fetch
~~~

## J0651 recovered

The power outage interrupted submission. The controller retry expired without a receipt. After power returned, Brain confirmed that it held the two prior studies and had never accepted this one. The pinned request was accepted once. Both preparations produced the same decisions. The first comparison required identical floating point values and stopped. The replacement accepts an absolute difference up to 10⁻¹² only on calculated spin endpoints, the eight-arrival interval and the minimum eleven-arrival discrepancy. The largest observed difference was 1.78 × 10⁻¹⁴. Measured values, survey thresholds, shapes, pass flags and calibration inputs must agree exactly. The new job checks the recorded source hashes before accepting a complete parent set.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 8c297e7aa3aa443297817d56d8b05024 --fetch
python3 -S -m rip_queue.client fetch ceae77e6327a44b1aa2d2c224e409f1b
~~~

The [comparison](../../synthesis/relativity/individual/brown.json) is extracted from the packet with SHA-256 `c35a3d5846f6f54fc0fb2f0c376d9bf9e7462e84c0a096e479726cc737dd2da9`. No parent was recomputed. The new response establishes conditional feasibility in the Brown box. Keep the original material exclusion, inherited zero-spin example, nominal five-pixel miss, alternative seven-pixel fit, and shared eleven-eclipse miss. The next physical question is whether independent data identify the material response and optical geometry. [Results and assumptions](../../synthesis/relativity/individual/README.md#results-after-recovering-the-comparison)

Previous interference batches `169093f751f64b9787036536bff6130f` and `5ee842ef8bd14808876c9d1f8077e035` were collected before switching priorities. Both comparisons returned diagnostics without quality flags. Files are in `build/hidden-phase-returns/`. Keep [those trials](github-20261222-returns.md) separate from the relativity counts.

## J0651 optical selection and spin work

22 December 2026 · [Photometry](../../synthesis/relativity/individual/photometry/README.md) · [Spin intervals](../../synthesis/relativity/individual/spin/README.md)

| Study | Private revision | Study ID | Comparison |
|---|---|---|---|
| gemini-controls, 8 jobs | `b0a44332467b995a4424e0fe6843dacd06ca8cc8` | `e3658c3e7a6f4d90833e1827de74a743` | `f731333afd56480f9cc77bb1a87aa36a` |
| gemini-orbits, 41 jobs | `8604bd8e7ebc1b586ea7be86576c17a706661ff1` | `2a37c9d65e644b12b2c719050a6720fe` | `f4cc5a1e90be4bc2ad76639f493c3718` |
| j0651-spin, 26 jobs | `a764fc329da151ab1bd4ef35fb92eacd2df31878` | `3e22e8e186254f91a51d29ef37e95efe` | `d50e83751d5a47e8b4c30140be0abae2` and `34e9007ef318483aa0e18fb871d010cd` |
| j0651-spin-profile, 121 jobs | `d48664350711e534521fb6357cc47431ecbb498e` | `ff93c9a2f391407fb9c3ad1ee06e4a46` | `eb06f37f7e064ce8b34e875d6bd08f1c` |
| j0651-spin-limit, 65 jobs | `655b6ae999a6e12ef26d43886f84c96693d4f804` | `6360e94fd85d421a89b5769496476dac` | `68ebd95ae70f412ca881c3eee48365c4` |
| j0651-modes, 65 jobs | `fe43fce1b4a50c78e2e25fb6db069ba058eb5fc8` | `8c67017186524d15b04645eab25090ae` | `1ba0eaecd302446b86eb5d17fc09ddde` |

The first three studies returned all 75 verified packets. The comparison packet SHA-256 values in table order are `4cefd53856814cc84c4f6818bab4e495e4e1e185e6c70b29f0422056df739c06`, `3117057509cab4d08d45581d49fc97b6dd7cc5ca1fa26b7514749c07ab939c63`, `767564df60ee238e5d94ad5bb40120ebbfc29f48a92c38cd5b1853faa32176d0` and `b11cc91f0bb0623ead118cfe6dd8c26f6fc0afeecb5af9b775e101c61ef0cede`. Each saved summary is the data field of the packet’s summary.json. The ten full-exposure calibration records in spin/calibrations.jsonl come from the optical parents of the third study, with their original parameters, n, scales and free solutions. Keep the 690 and 691 rows distinct.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies ff93c9a2f391407fb9c3ad1ee06e4a46 --fetch
python3 -S -m rip_queue.client studies 6360e94fd85d421a89b5769496476dac --fetch
python3 -S -m rip_queue.client studies 8c67017186524d15b04645eab25090ae --fetch
python3 -S -m rip_queue.client studies 3e22e8e186254f91a51d29ef37e95efe --fetch
python3 -S -m rip_queue.client studies 2a37c9d65e644b12b2c719050a6720fe --fetch
python3 -S -m rip_queue.client studies e3658c3e7a6f4d90833e1827de74a743 --fetch
~~~

The [direct search](https://scheduler.invalid/?study=ff93c9a2f391407fb9c3ad1ee06e4a46#studies) and the [whole-box bound](../../synthesis/relativity/individual/spin/separation.md) returned all 121 and 65 packets. Their comparison hashes are `3fd8a38d78f2e1fcd6c75884a3cb745a44ac1357f32eaeae4d16a2e333d3e595` and `3593d335801b827fd2de3ec5a324c7f4e9beb9d9e98beffd045b0adb77acc283`. Check both starts and the physical certificates for each goal. One sequence-header shared fit reached the iteration limit. A large achieved cost cannot exclude lower costs. Keep these timing-selected fits separate from the Gemini predictions. The five-pixel extra-harmonic overlap at −8.787042 uses parent `f6d15355c5f746abbd1e3b10ea441cc9`. The joint five-pixel Roche solution is in `c48e5d3a41314976ba5943fd72023d4f`.

The [mode comparison](../../synthesis/relativity/individual/spin/modes.json) has packet hash `7b38ee9b07a5dbfa5bffd21239a252301e17f92a6d3735dc0b2763749ec046f1`. Its power envelope preserves the spin-work separation for the tabulated spectra. It does not certify the near-touching examples found under the single return. The next empirical question is whether each fit survives using the tabulated return directly and imposing a separate constraint on secular spin work. Do not equate synchronous surface rotation with measured spin work. Keep both apertures, the extra brightness harmonic, the pre-existing velocity and pressure alternatives and the failed eleven-eclipse test.

Brain, D1 and D2 have a read-only copy of the archived ellc build under `/opt/rip-queue/envs/ellc-1.9.1-2003e4ba591b`. This extra runtime is separate from the standard locked Python environment. On a replacement machine, provision it with `bash synthesis/relativity/individual/photometry/provision.sh` from the controller with the original build available. Jobs check all four file hashes before loading it. For deliberate reproduction use `python3 -S -m rip_queue.client start NAME --revision SHA` with the row above. The original source build is described in the [Gemini methods](../../gravity/compact_binary/j0651/secondary/quadrature/method.md#reproduction).

## J0651 secondary torque, heat and Keck spectra

22 December 2026 · [Findings and data](../../synthesis/relativity/individual/spin/heating/README.md) · [Thermal assumptions](../../synthesis/relativity/individual/spin/heating/protocol.md) · [Detector protocol](../../synthesis/relativity/individual/spin/heating/rotation.md)

Collected the 326 earlier optical and spin packets before this work. The corrected replay used all 120 archived fit parents from study `ff93c9a2f391407fb9c3ad1ee06e4a46`. Each subsequent complete study used Brain, D1 and D2. All 170 packets from the four accepted runs below were fetched and verified.

| Run | Pinned private revision | Study ID or parent set | Final job |
|---|---|---|---|
| j0651-heat-replay, one job | `5e581c8c72a7ecd2a7c3b01ea2847b14808dc4d8` | 120 profile parents | `8afcf4b18843442fa55d1841493b975f` |
| j0651-heat, 99 jobs | `671e987b069d9b7ad0dd30b789df8fae16035bad` | `227f7e99b6174beb890d23b1962bd28a` | `282c1e3997844989903705dd4e874baf` |
| j0651-radius, 21 jobs | `55b7aae97e95dddf0ff82fdf09ca316e60a3273a` | `7f3a2094cdcb4a278870967bff51c99b` | `edf812f60e8d4404b8d423144198247a` |
| j0651-rotation, 49 jobs | `619189d7aabdd11041420d8c4356cbe85523dd9e` | `68469ff984684c438be5fefd6a6972be` | `c1f4395d64f94d86a4f1069564a332a4` |

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client fetch 8afcf4b18843442fa55d1841493b975f
python3 -S -m rip_queue.client studies 227f7e99b6174beb890d23b1962bd28a --fetch
python3 -S -m rip_queue.client studies 7f3a2094cdcb4a278870967bff51c99b --fetch
python3 -S -m rip_queue.client studies 68469ff984684c438be5fefd6a6972be --fetch
~~~

Each local JSON is the data field of summary.json in the indicated packet. Full packet SHA-256 values follow.

| File in spin/heating | Digest |
|---|---|
| replay.json | `bd4f24eb946abcd690e0d867891a4ed5e15884def9e9045410d911fdbd2711e1` |
| cover.json | `e7a8112bafbf95ff624df677c79a97a2cb6591a0137770824975d4c31888b256` |
| radius.json | `3b7dd4a1b6564b3d6e3cf14f5925fc32b340a1c3e2141463316c99d4f8eecf17` |
| rotation.json | `ff552cc09c65cd74023e19fbb64c77e09f10741c15f74030934b398e5a932fff` |

Heat job `0b2d25a29547428dbb35cefad5acbb68` passed 74 archival J0651, eclipse and binary tests. Job `3f04f864451944b994611d46b0673b90` passed 22 heat, interpolation, spin and control checks. The replay, radius and rotation reductions also passed four, two and four checks respectively, with some overlap. For reproduction use the pinned study commands above. For the one-off replay use the listed recipe and revision with one `--after` argument per first-stage profile job. The radius checks need the archived ellc build. Keck data manifest [j0651-keck.sha256](../../rip_queue/datasets/j0651-keck.sha256) was provisioned from the two original ESI extractions at revision `51daaabd8ac3af273fa6e02c5ccdbe31ec1792ff`. The two exposure lists matched their archived copies.

Keep both superseded runs. Job `86d427ad855342db98ed5639838a513e` on `3c0f59d507796082d23d0a81f19133ebc2b96aa5` gave excessively wide heat bounds because the reciprocal of an SI mass reached the dyadic grid floor. Scaling the mass first and testing interval widths fixed this without changing the timing decisions. Study `e08bb2b7c98c458c8fca93de004b30e8` on `dd40369dc5a03072010071a63f0ee0c553d90688` stopped at the orbital control. I reversed the comparison sign relative to the archived Keck ordering. The replacement keeps the archived sign and separately tests additive versus noiseless injections.

The original survey remains a finite band. The 5.78% secondary lag ceiling concerns exact equality inside it under model 577 and immediate heating. Neither the fitted radius adjustments nor the lack of sensitivity in magnesium supplies another independent pass. Keep the 19 prior losses and all eleven adverse eclipse times. The next useful input is an independent constraint on secular spin-up or a temperature and heat-transport calibration that breaks the degeneracy. No new timing law or simulator decision was introduced.

## J0651 matched inertia and the absolute clock bound

22 December 2026 · [Results and controls](../../synthesis/relativity/individual/spin/inertia/README.md) · [Proof](../../synthesis/relativity/individual/spin/inertia/protocol.md) · [Optical questions](../../synthesis/relativity/individual/spin/inertia/survey.md) · [Absolute bound](../../synthesis/relativity/individual/spin/inertia/ceiling.md)

Verified the previous 170 returns and the four recorded comparison hashes before extending the physical model. All new calculations used the shared scheduler. Keep the 0.2 example and 5.78% conditional limit separate from the profile-inertia branch. The latter excludes equal rates before a heat assumption enters.

| Recipe or study | Private revision | ID | Return |
|---|---|---|---|
| j0651-inertia | `0db66ea22bba7c0c256ce6666bebd6cd1afe34f1` | `230a136ac2d54283881a98a622efefef` | 98 verified, final `71af8300ca0747be9ef49c3090b3ad88` |
| j0651-inertia-fit | `6ac350617f2f27da7441f8226777ce010a15cc8f` | `b48807b0494d4fea9e19b0f675c9af66` | 111 verified, 90 failed jobs and blocked score `37763903be9246cf9949a54063b26792` |
| j0651-inertia-recover | `9096ea6e021035a6456caec7a15bf397f549c36c` | `220e06bca4364c7aa234da4f362f3fa7` | 91 verified |
| j0651-inertia-join | `9096ea6e021035a6456caec7a15bf397f549c36c` | `6b8c9f3eb6814c2da8f3f193a0db8a15` | 110 retained and 90 recovered optical results |
| j0651-inertia-ceiling | `0ee430ac4fec40480ce129c65094bcad7afbb312` | `6236f8b61cd344a6af0681d1fb2c011f` | Original numerical ceiling packet as parent |

The first 83 checks and the expanded 84 checks passed, including the original J0651 measurement in both preparations with no differences, the 74 binary and optical controls and the new physical checks. The archived interval cube root used for unconstrained optical controls only accepted total mass below one solar mass. Nine free light fits with extra modulation approached the 500 km/s boundary and went outside that domain. Their 90 jobs stopped while saving those comparisons. Only those jobs ran again using the general integer cube root for these out-of-box inputs. The optical cuts, measurement goals, exposures and fits in range are unchanged. Keep both revisions and the failed attempt. The numerical solver's distinct 80 nonconvergences are scientific results in successfully returned packets. The separate ceiling job explains the two infeasible objectives.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 230a136ac2d54283881a98a622efefef --fetch
python3 -S -m rip_queue.client studies b48807b0494d4fea9e19b0f675c9af66 --fetch
python3 -S -m rip_queue.client studies 220e06bca4364c7aa234da4f362f3fa7 --fetch
python3 -S -m rip_queue.client fetch 6b8c9f3eb6814c2da8f3f193a0db8a15
python3 -S -m rip_queue.client fetch 6236f8b61cd344a6af0681d1fb2c011f
~~~

For a fresh reproduction use the pinned studies. The join accepts the 110 successful trial parents at the original fit revision and 90 replacement parents, each with a separate `--after` argument. The ceiling uses `--after 71af8300ca0747be9ef49c3090b3ad88` and verifies that original packet's digest. The following SHA-256 values refer to the full fetched packets.

| Record | SHA-256 |
|---|---|
| replay.json, from reading.json row.replay of calibration `d2e8a212e5004fe3919d4fa3e46bab5f` | `2ed91b03ba71a20dfb34780a5a75d5795158aaebdc5f0d00a5e02faf060d0497` |
| limit.json | `7d3b83479a2d199ca554f10a2197208c49819a914595f50ef5978bc8a3707bce` |
| fits.json | `89d50d5bf4b4a79dd711f74ce912854d8c0f162253be99743efd99eb05f2ee32` |
| ceiling.json | `d7020fb54d49660c08857fbb3be1ccb3c48581db8b138298d6431f4b33667d97` |

## J0651 external 2019 timing

The [2019 comparison](../../synthesis/relativity/individual/spin/inertia/hermes.md) was designed after reading the four slides. It is separate from the original parity calculation. The external rates were located after the absolute ceiling at `0ee430a`. Preserve the two reported primary masses, both period estimates and the original survey. Use the same eclipse time convention. The archival slide files are under `build/individual-parity/inertia/hermes2019/` with zero-based numbering. No original 2019 arrival table or full covariance was recovered.

[Dashboard](https://scheduler.invalid/?study=c3c61214322a43d188b44e3d1d282595#studies) · Study `j0651-hermes`, 153 jobs, revision `7fba48c5cbdf019cd86f388fa07f64f566d442b6`, ID `c3c61214322a43d188b44e3d1d282595`. Rate bounds `57990e5e0d3b488dbf3a254e1c05b0da` and signed examples `5b767eede72947e8843bb9a87abd16b3` are separate reductions. Preserve all resolutions and compare both the one- and two-error boxes to each reading. An upper bound alone cannot demonstrate a pass.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies c3c61214322a43d188b44e3d1d282595 --fetch
~~~

**Use the replacement reductions.** The 48 frequency strips completed and were verified. The unit test `7d162c0b65f640889c31d527ab76a897` then rejected the view that the annual eclipse headline and graph differ only by last-digit rounding on a Julian year. The original two reductions were blocked. Keep all 48 original parents. Job `47225cbf48eb479dbbd53f37f36ac6a9` on `d288f95e48c29c94f7c898f4749801c124b1c374` verified both printed values and assembled the two tables. Its packet SHA-256 is `7b56ae9c09b06af5ef0fb676bc78e770d64c1eaf709c3dce7c8bb85e86e710db`. File frequencies.json is the data.row field from reading.json. The replacement checks its hash.

[Corrected study](https://scheduler.invalid/?study=a304f14f2a10414ea61af9a3e03a5b68#studies) · `j0651-hermes-return`, all 105 jobs verified at `9d393bc3e3e4bc84bed7ce44c7f596712a2a645e`, ID `a304f14f2a10414ea61af9a3e03a5b68`. The two reductions are `31ce16a48cfc48a69d1f73af07120003` and `2aae796077fb4b4b96502fffefd08e58`. Preserve both optical mass calibrations, both print conventions, all error widths and the graph as the primary reading.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client fetch 47225cbf48eb479dbbd53f37f36ac6a9
python3 -S -m rip_queue.client studies a304f14f2a10414ea61af9a3e03a5b68 --fetch
~~~

## J0651 velocity constraint on the remaining fit

22 December 2026 · [Results and signed examples](../../synthesis/relativity/individual/spin/inertia/README.md#can-the-2019-eclipse-measurement-separate-the-laws) · [Proof and rounding controls](../../synthesis/relativity/individual/spin/inertia/conditions.md)

The preliminary eclipse magnitude is 9.090 ± 0.023 in 10⁻¹² s/s. All three two-error optical boxes admit GR at the centre. Only the spectroscopic box admits the matched-inertia delayed model at two timing errors. Its largest magnitude is between 9.060612 and 9.061066. Even allowing last-digit rounding on the clock, the model misses at one timing error. The unrestricted companion control still leaves that one-error question open. The timing test assumes no external acceleration contribution and uses independent marginal bounds. The original cases and parity score are unchanged.

The strongest single observation for follow-up is the primary velocity. Under the 2019 spectroscopic box the two-error fit needs K₁ above 628.15 km/s. Under even the relaxed rounding and arbitrary companion phase it needs more than 627.70. Replacing just the velocity window by the 2012 adopted range cuts it off at 626.9. Under those same restrictions a GR example at 621.89999 and zero spin-up gives −9.088624. Keep the 2012 formal and adopted errors separate. The [existing velocity records](../../gravity/compact_binary/j0651/secondary/scale/README.md) are the next place to check whether the two reductions used the same exposure correction, phase convention and spectra. Determine any permitted apparent period drift independently before interpreting a narrow miss. Do not combine the two velocity estimates as independent data.

All three follow-ups and their dependent reductions completed. Every packet was fetched and verified. Brain, D1 and D2 shared the two 65-job covers. D1 and D2 took the nine final velocity jobs. The eight depth-limited cells in the second cover are counted at their full upper bounds. The 2019 example passed the direct check under both enclosures.

| Study | Pinned revision | Scheduler ID | Final job |
|---|---|---|---|
| j0651-hermes-edge | `42f103153de309b742f34f6a86a262bfb3c5a262` | `7440c873562c478db381f5f722232303` | `05e23db3ecc4466692e626c1ad03a757` |
| j0651-hermes-conditions | `8bc31b53111a69d9277a5039688cf2f7e534172b` | `778b1b9e4cef4664bb1a9305ed515122` | `5a493b3f37c241ef863c3caef62a5df6` |
| j0651-hermes-velocity | `1cbcba570e85524596a65a593571ca6f24359b85` | `2ea93f61a20e4b90b34e8d2744675b73` | `b502226e4fc741709f9cfcd7dbe9ed65` |

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 7440c873562c478db381f5f722232303 --fetch
python3 -S -m rip_queue.client studies 778b1b9e4cef4664bb1a9305ed515122 --fetch
python3 -S -m rip_queue.client studies 2ea93f61a20e4b90b34e8d2744675b73 --fetch
~~~

For a fresh replay use `python3 -S -m rip_queue.client start NAME --revision SHA` from the project root using the corresponding table row. The three follow-ups read the checked-in parent data. The following SHA-256 digests are for the complete scheduler packets. The saved files in the study directory contain the data field of each packet’s summary.json.

| Saved file | Packet SHA-256 |
|---|---|
| hermes-limits.json | `5f0b919424c9fd3d6c0fbcea2916261a3e5b4c2e077c00bcd49c3775b43faeb7` |
| hermes-examples.json | `5428856d9d01c135a7446dc08df227c84fea23040ad277ae5f712d44e1a66dc2` |
| hermes-edge.json | `9649f12ab7142dcc6bca06660a6316c741d3bd770e1ccba20e851cbedeb3f31e` |
| hermes-conditions.json | `27442965369208de6b6d4e0e840a241736a211c99f28f75aae8b606e2d8aad4a` |
| hermes-velocity.json | `4fd7d07738d56e7735eab8071370a4ba37e408826a3dfc0e64c982677064e4d5` |

## J0651 fault isolation

22 December 2026 · [Findings and data](../../synthesis/relativity/individual/spin/inertia/diagnostics/README.md) · [Queue](../../ansible/README.md#queue-a-whole-study)

Collected the two 65-job spectral limits and the nine velocity jobs above before starting. Brain, D1 and D2 shared the new work. Each saved JSON is the data field of the named job's summary.json. The packet digests below refer to the full scheduler returns. Keep these exploratory scores outside the published register.

| Recipe or study | Private revision | Study ID or parent set | Last job and outcome |
|---|---|---|---|
| j0651-rv | `afb0248ef0740dcdb41288931039250d2e3c5f2b` | `27b12a7aca0e4db193e5e3e72bdec780` | `9d46e7dccef743a6a92f0acb782c5700` blocked, 163 good inputs and six solver failures |
| j0651-rv-center | `4f8d73a1e9f366ff480a4d6662f0b2d0288c18c8` | `710cddb2f46847b3a77ff4ff7fa3c5c6` | All six corrected fits verified |
| j0651-rv-score | `4f8d73a1e9f366ff480a4d6662f0b2d0288c18c8` | 163 original and six corrected parents | `1dc0ed5015e64cf3a6dda9e2341727c1` spectroscopy.json |
| j0651-transport | `55fdd5beb16ee4fb5c71262aa0be5e82fa3de535` | `a0dc21396e6141f0a594a06fb285b0ba` | `d1d8e07dc4d44655a7ec2fa88594b981` transport.json |
| j0651-clock | `4dc41d5127ebb944417e30c12eaa8838100f9d9f` | `b0349f6dc5724e2fb40de773bdb60117` | `d6aa165aed764fd2ab29a0cf12ef373d` failed a padded identifier comparison |
| j0651-clock-score | `a33da49accc63dde8dcc98b0f0baee675c4dda65` | All 34 original clock trials | `2b5b87518b364af6b974b4b80d7c99e5` clock.json |
| j0651-rv-optics | `f09321148d1b5e1f264617005772489fdfdc5370` | All 40 input IDs in [orbits.json](../../synthesis/relativity/individual/photometry/orbits.json) | `2697efeb6e8a458faac1b79911c1e5fa` geometry.json |
| j0651-optical-debug | `4a06bc2e03edcb83bbcb2016578dbc4f84ec11b6` | `245f84f8bd384596bd0906147e84421d` | `3c222ff226d646c9bbbd733cf6b11daa` optical.json |
| j0651-debug-regression | `8a895bc6e61f827be6c7ef117abbfc863cae4b17` | `115b43eadda54813b9eae55e21b5128d` | `fb380111c55b41ca904202509a055173` regression.json |
| individual-original | `e796d186b5b89fda89a1e31d95834acd7047e347` | `869bbbf6ee0c4c1f80c4d4391e7d1fbd` | `4cd130a84a5d4d91a92f9ce66748db3d` edition.json |
| j0651-shape-debug, broad reciprocal | `e796d186b5b89fda89a1e31d95834acd7047e347` | `f0d812d7c4cf486db27d495a54012384` | `8d2ba8abc73b4fed8cf376e44fcde3b8` failed independent point check. Discard these bounds |
| j0651-shape-debug, precision repaired | `6cfc9fa16a6429d68038d5a0a0d2100301924816` | `501a57d6a0e8418abe8c1e8adae8d5bb` | `a3852c1ce0b141979a06a502f314801f` failed a test comparing a free mass ratio with a single value |
| j0651-shape-debug-score | `4ea3123b75a999401d408737bf118880d156b070` | All 300 precision-repaired parents | `63ac565b129343fca64e6c95583e397d` shape.json |
| j0651-scale | `b4a382e5dfe679af5b12a508ab5fcaa419cb73c8` | `4f0e9b8712a04b6e85979fb36c788565` | `4dbf8b9580a843c1b7d9e5dbbbb249f3` scale.json |

Collect any study from the project root using its third-column ID. Collect a standalone comparison with the last-column job ID.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 501a57d6a0e8418abe8c1e8adae8d5bb --fetch
python3 -S -m rip_queue.client fetch 63ac565b129343fca64e6c95583e397d
python3 -S -m rip_queue.client studies 4f0e9b8712a04b6e85979fb36c788565 --fetch
python3 -S -m rip_queue.client fetch 1dc0ed5015e64cf3a6dda9e2341727c1
python3 -S -m rip_queue.client fetch 2b5b87518b364af6b974b4b80d7c99e5
python3 -S -m rip_queue.client fetch 2697efeb6e8a458faac1b79911c1e5fa
~~~

For a fresh replication use `start STUDY --revision REVISION` with the row's revision. The three salvaged comparisons use `submit RECIPE --revision REVISION` and one `--after JOB` per completed parent listed above. The spectroscopy comparison explicitly checks the original revision for unchanged fits. The clock comparison strips field padding before matching the two catalogue source numbers. Keep the 78 public velocities, 120,000 resampled draws, 42 timing-selected geometries, the 260 frozen optical fits, both eclipse lists and both measurement preparations separate. The shape calculation needed all 300 trials repeated because the same arithmetic affected every cell.

| Saved file | Packet SHA-256 |
|---|---|
| spectroscopy.json | `6d128c56a53cbbd76df49242fff71ebf69cd51d422b5d29787c13e4bfd15c184` |
| transport.json | `e1d3ccffd76dfc62004164699c825b66b4f892178c921cf0a08c5d8b21b79162` |
| clock.json | `06afa1f643dfc87c8426314bb380787e32617f2b7803ed78c3818b493f816061` |
| geometry.json | `298343e05ac527881e3c0929b9b127d9bfeb7fdd5fd9a24aba72d3eb06f77a28` |
| optical.json | `64f3c6751e1b8bc0af52e7242ac748cb0afcfcc438627aa27215673de4905d27` |
| regression.json | `1d3f09068b40054aea683c576de1a9affa661ddfcd0d716280e2932f2505c5a9` |
| edition.json | `9824e5beaebe8ddc692c1240cca9b6a4075f815010d1551ee293aa0f28ebf49b` |
| shape.json | `4f81696cc8a445b3b112a8cdb739fa116bd18fd0ff685a776eec19875d157151` |
| scale.json | `22f185a868a951c7c3de07e489d8af881e67a034696b10109785e2d6dc1a45d2` |

All 300 repaired shape inputs passed both the range and the point tests in the separate reduction. The next 100 trials reproduced all 80 archived held scores and tested the common velocity scale. At fixed brightness and 95% spin both prompt GR and the rotating version can meet the preliminary eclipse band under Brown for the nominal seven-pixel Roche curve. The updated radius excludes them both. The five-pixel curve instead runs into the primary velocity cut. Preserve the failed earlier fits and the eleven adverse eclipse times. No registered law changed.

Next isolate whether a change of **ratio** compatible with the tighter clock spoils held fluxes. Keep the two data reductions separate. Compare against both the fitted differential delay and a separately predicted light travel time with explicit assumptions on eccentricity and timing origin. The fifth-power change at fixed ratio is now a regression control. Do not select a speed by the eclipse derivative and describe its timing as an independent forecast.

## J0651 velocity ratio and brightness

22 December 2026 · [Findings and controls](../../synthesis/relativity/individual/spin/inertia/diagnostics/brightness.md) · [Refit protocol](../../synthesis/relativity/individual/spin/inertia/diagnostics/refit.md)

The previous scale result was collected first. The scheduler verified its original packet digest. All three new studies used Brain, D1 and D2 on the private branch.

| Study | Pinned revision | Study ID | Final comparison |
|---|---|---|---|
| j0651-ratio | `6f972fa68525fd4b9cad542d3b94abbc016bfd58` | `6ac9b2664d97439e9f831839769737c5` | `645269e4b5b2447f8175dace70f74fe8`, 101 packets verified |
| j0651-harmonic | `f1c15c43c66d74e4625ed27bf7754b4569ddd66f` | `a5dfd0719b424fcfabe9d62b9d02d5b7` | `d2a24f81e23c4f3cb6a35a678c18c310`, 81 packets verified |
| j0651-refit | `ff06858f41f81133ebcd5df6675f229961ee6f2e` | `e6b616681db842ec96df272b197cbb3b` | `5b2f39b25d4b4e45ba29eac8763b96fc`, 401 packets verified |

The archived summary data are in `synthesis/relativity/individual/spin/inertia/diagnostics/`. Full SHA-256 digests of the scheduler packets are `0717788fc453b036cc6caae46e1c29b8284d40f5c2dadb4972a5c5f79ad8ab33` for ratio.json and `1e7624f159948fbd832221753cc9512eccaa9ed3419d7db57a77641afa8d5b6a` for harmonic.json. The original signed residuals per exposure are in the trial packets. To retrieve evidence run these commands from the root, fetching the refit comparison after completion.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies e6b616681db842ec96df272b197cbb3b --json
python3 -S -m rip_queue.client studies e6b616681db842ec96df272b197cbb3b --fetch
python3 -S -m rip_queue.client fetch 5b2f39b25d4b4e45ba29eac8763b96fc
python3 -S -m rip_queue.client studies 6ac9b2664d97439e9f831839769737c5 --fetch
python3 -S -m rip_queue.client studies a5dfd0719b424fcfabe9d62b9d02d5b7 --fetch
~~~

The first refit packet `3147d7aab6684cda8d0ff49dcc14597b` passed three new tests and 39 original tests without skips. The first 165 jobs completed without a scheduler failure. Read the optimizer flags and optical cuts separately. The six settings per trial cross a free or predicted relative eclipse time with loose, Brown or updated spectroscopic constraints. Only `blind` excludes the derivative from the fit. Compare the returned signed rates on the same geometry, including the eleven adverse eclipses. An incomplete fold disqualifies that pooled comparison.

The five-pixel penalty changed from +24.74 to −0.17 with a single shared cosine at twice the orbital frequency. Changing just the relative eclipse delay did not resolve it. Next assess which refitted geometries meet the optical and timing limits together. Test any proposed physical change to this cosine against independent stellar atmosphere or field-star controls before treating it as predictive. Keep the frozen registrations unchanged.

### Completed geometry comparison

The [refit summary](../../synthesis/relativity/individual/spin/inertia/diagnostics/refit.json) is the data field of the final packet, SHA-256 `5d8fab10318c633c19d789a530918319974456557b45267b97c949b57d26393e`. With a circular eclipse delay and no timing target in the fit, GR and rotating storage both pass all five full seven-pixel Roche reductions under Brown. Both miss all five with the updated spectroscopic box and all five five-pixel reductions under each box. The fixed-storage branch misses the full seven-pixel Brown comparison. The optical-only five-pixel training fits include unresolved optimizer failures. Exclude incomplete fold comparisons.

The [test plan](../../synthesis/relativity/individual/spin/inertia/diagnostics/next.md) reconciles the synchronous light-curve assumption with the 95% timing spin, with failed fits and the original mixed assumptions kept as controls.

## J0651 surface rotation and speed recovery

22 December 2026 · [First findings](../../synthesis/relativity/individual/spin/inertia/diagnostics/rotation-results.md) · [Optical fits](../../synthesis/relativity/individual/spin/inertia/diagnostics/matched.md) · [Velocity recovery](../../synthesis/relativity/individual/spin/inertia/diagnostics/inject.md)

| Study | Private revision | Study ID | Final job |
|---|---|---|---|
| j0651-surface, 81 verified packets | `fc0be72c0f80f8fd96f29e34c893ca201ebaad86` | `6b9b4ed34f774739acb7bcac231cf380` | `3063da4ffcfe4691aad4ac4020582c80` |
| j0651-matched-controls | `b0777036a9614ea6eb69966584c5e563ca2f5384` | Standalone job | `247b44ba22bd4293822f02cc1b120f9c` |
| j0651-matched, 400 fits plus comparison | `b0777036a9614ea6eb69966584c5e563ca2f5384` | `fa7b90686cfe4520af33692a9fb8810c` | `50668a85121d4e1a95d3e3b6d8de8c9c` |
| j0651-inject, 390 trials plus comparison | `320e3ebcf2f923a6666de40fe6bf082b9b3a354c` | `c92dd151ad8643b9800ed59bbec4ee86` | `d1ea4535118b4f25a1d6245be95a87db` |

The [surface summary](../../synthesis/relativity/individual/spin/inertia/diagnostics/surface.json) came from the final packet with SHA-256 `54b7bf7280ee29d23d87800cbe9540403e74f1c12779f405e2bf7e4bf35a8087`. Three surface checks passed. The separate matched controls passed 45 checks. Packet hash `45f0f38a1ef3fe6c3526babcf3b6da0c97e5ba97bda4ee403fb3179c7840caa8`. The 100 starting records in starts.jsonl retain the optical-only parent IDs from the earlier refit.

Both new studies have active workers on Brain, D1 and D2. At the handoff check 221 refits and 128 injection jobs had returned without a scheduler failure. Check solver flags separately. The five-pixel nominal parent jobs are `c74b97af93384cb1b5cc3a6c122d531c` and `3a2b4404401042e5862b213dd7bc5d61` for 95% and 100% optical spin. The seven-pixel pair is `db3ad0bcf7fd48e78c536ef256e2a6cb` and `8fddc7a0ce8b4ba28d17ee14c1ba3da3`. Use the 100% job's `at95` to hold timing spin fixed. The first noiseless 332 km/s example is `5bcc4e5b9c3f45048c58fe3780539f35`. Its deliberately changed gravity darkening shifts the estimate to 378.13 km/s in both apertures. This is a synthetic control.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies fa7b90686cfe4520af33692a9fb8810c --json
python3 -S -m rip_queue.client studies c92dd151ad8643b9800ed59bbec4ee86 --json
python3 -S -m rip_queue.client studies fa7b90686cfe4520af33692a9fb8810c --fetch
python3 -S -m rip_queue.client studies c92dd151ad8643b9800ed59bbec4ee86 --fetch
python3 -S -m rip_queue.client fetch 50668a85121d4e1a95d3e3b6d8de8c9c
python3 -S -m rip_queue.client fetch d1ea4535118b4f25a1d6245be95a87db
~~~

After both comparisons finish, preserve each verified summary and packet digest. Check all four folds, the uncertainty across converged starts, both timing conventions, the updated spectroscopic box and the eleven adverse eclipses. Compare the 337 km/s classification for each injected speed and aperture with the paired 342 minus 332 response. Keep the 312 control, ties, boundary fits and failures. The 64 noisy draws are conditional tests of sensitivity. Do not select a stellar calibration or aperture by its clock match.

## J0651 tidal direction

22 December 2026 · [Result and limits](../../synthesis/relativity/individual/tide/README.md) · [Frozen choices](../../synthesis/relativity/individual/tide/protocol.md) · [Every decision](../../synthesis/relativity/individual/tide/coverage.json)

The Gemini studies above are complete. All 401 matched and 391 injection packets were collected with checksum checks. The archived summaries are [matched](../../synthesis/relativity/individual/spin/inertia/diagnostics/matched.json) and [injected](../../synthesis/relativity/individual/spin/inertia/diagnostics/inject.json). Scheduler summary packet SHA-256 digests are `6e2d828f7fde53a826a60e565dfaea467749e6798b004cf79ae7370dcaf2ff51` and `364a855f0095a069af1133550acf9a9834de5fe5db4b0b5e383ca295abcafcb3`. The [completed comparison](../../synthesis/relativity/individual/spin/inertia/diagnostics/recovery.md) retains the aperture ambiguity, optimizer spread and failures. The nominal five-pixel fit still misses the survey. The matched injections classify the 332 and 342 km/s trials correctly only 32–40 times out of 64 at each speed, despite correct ordering in every paired draw.

The contact keeps three signed components relative to the principal tidal direction. The [first tests](../../synthesis/relativity/individual/tide/test_source.py) and protocol were committed at `fcc9e39` before implementation. At the inherited GR state zero spin gives [−8.93092, −8.91825] versus the old −6.63016. Keep the original index-1.5 response and the separate inertia coefficients of 0.2 for the survey replay. The 391-mode optical comparisons use their own matched profile inertias. Every GR pass in the 320 full and 1,280 fold comparisons is covered. These are repeated analyses. Keep the shared failures, the separate heating decision and the eleven adverse eclipse times.

| Work on Brain, D1 and D2 | Private revision | Study or parents | Result job |
|---|---|---|---|
| individual-tide | `4391809c7360cb1c6fc6702be397e2d26fee2537` | `d33e515a411b423a85d2752d520becda` | 75 completed parents, first comparison blocked |
| j0651-debug-regression | `4391809c7360cb1c6fc6702be397e2d26fee2537` | `cd931f19a2a045cc96454f49097d8401` | `c78a68a6031c4fe9a5d1067d717c7649` |
| individual-tide-run, part optics | `7ec0923373c7ccadda65d20985d496986ca6badc` | standalone replacement | `8615193423874fbc99d82cc1c7e093b6` |
| individual-tide-score | `7ec0923373c7ccadda65d20985d496986ca6badc` | 75 original parents and repaired optical packet | `b5875fa31550440ab4f0da91493ffa01` |
| individual-tide-optical | `b2bcba2ca598ec3f599ec84839acd695e396ee35` | 400 matched trial parents | `593e337160db4a5082f7fa6b241d60fb` |
| individual-tide-coverage | `e0d49f14b744a26eb7518dbc15b04ac200b66083` | frozen files and original release archive | `ce948cd157ae47bf921d333a403f6110` |
| individual-tide-eccentric | `fd908cf519284d5fa32ec31a30304046d6fdbf75` | `14cffe35f8754db88b81e945474285db` | `962f169464514780a29909af2c28ef2e` |

The first optical job `133d05a75fe94ca9a91668475dd1cd4f` exceeded the unit cube-root domain at two high-mass controls. Original reduction `ee1a1d8fab1e4dba8a3cf1603f3ab7e1` could not run. The [replacement](../../synthesis/relativity/individual/tide/repair.md) at `cf344830920bfddf0c7b5957f5f152ef047e08e9` failed the point comparison with an overly wide bound in `89d75586725243b7a66be2f593450d4c`. Scaling before squaring at `5118cb95a1fb152fbf1df2211f244f35bedc6331` fixed it. Job `bcb2521df2d544b5818fd657683627a7` then failed serializing a NumPy boolean. The final job adds a JSON round-trip test. Preserve the earlier attempts. The reduction verifies the exact source changes before accepting mixed revisions.

| Saved data field | SHA-256 of the entire fetched packet |
|---|---|
| regression.json | `b2cc099e04af984064c89bf6a86bf74cb59ba77d11474860e3ab9225417cc022` |
| result.json | `96ab9ae93867d9e381388f13c8b844b67795bf70794946b90e576efad4f97844` |
| optical.json | `929fc41ea4ab61f4aab532bb02822b6f431f7a06efca31f9dde2306eaf028015` |
| coverage.json | `a37ad5ca8b623a2932edde34c588d3780ce3c62288be2d7b7c6ebc2feeae78c3` |
| eccentric.json | `8af4f69ccf10622fb4bd2cacf8680ac1bd64158a0ffa793c05fefaddee65eb94` |

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies d33e515a411b423a85d2752d520becda --fetch
python3 -S -m rip_queue.client studies cd931f19a2a045cc96454f49097d8401 --fetch
python3 -S -m rip_queue.client fetch 8615193423874fbc99d82cc1c7e093b6
python3 -S -m rip_queue.client fetch b5875fa31550440ab4f0da91493ffa01
python3 -S -m rip_queue.client fetch 593e337160db4a5082f7fa6b241d60fb
python3 -S -m rip_queue.client fetch ce948cd157ae47bf921d333a403f6110
python3 -S -m rip_queue.client studies 14cffe35f8754db88b81e945474285db --fetch
~~~

Both preparations give the same selected decisions. The released edition has 261 cases and the separate private replay has 260 cases with 968 passing simulator tests. Preserve both registers. The [eccentric pulsar check](../../synthesis/relativity/individual/tide/eccentric-results.md) retains both short-delay passes and long-delay exclusions, including the nominal J1757 miss. The selection has no remaining reference-only target under its experiment-level criterion. The Brown result is conditional. The physical origin of the tidal readout and its angular momentum balance remain open. No consolidation or public release was attempted.
