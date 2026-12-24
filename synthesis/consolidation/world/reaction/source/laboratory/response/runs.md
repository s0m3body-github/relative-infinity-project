# Two tungsten experiments and the Stanford readout

23 December 2026 · [Findings](README.md) · [Previous camera runs](../selection/camera/shots/sequence/runs.md) · [Scheduler](../../../../../../../ansible/README.md#queue-a-whole-study)

Before launching the studies, checked the previous aperture study `888d386d409b469bb2cb0376a2d99081` at `cbe97c2f2c4e2de1a4b8802548464f0ebe40e3a8`. The archived summary and returned reduction `7249ce30c74f43f392b6c00e0bd06e02` matched byte for byte. The shared queue ran the new calculations, tests and reductions on Brain, D1 and D2. Each of the five studies used all three machines. The controller prepared inputs and code and collected the receipts. All 349 jobs finished.

| Study or recipe | Jobs | Private revision | Study ID | Reduction | Evidence |
|---|---:|---|---|---|---|
| world-distance | 151 | `763cb33af0ef9dd4dc9a0ea318605dc1d3e985bb` | `ca0beb9bef8c49508720ef2a5435a3a6` | `a5d803a0abd446c4a6ef180851b79528` | [distance_results](distance_results.json) |
| j0651-debug-regression | 6 | `763cb33af0ef9dd4dc9a0ea318605dc1d3e985bb` | `600a4d0cea1347f6b335c3ea8a2bcc30` | `4b7f891befa640c89a29646627c33878` | [regression](regression.json) |
| world-transfer | 64 | `55613c71536b49a2aa9d7fa548201569fb8af14a` | `bdffce201c8745e6a0b1c38d26646733` | `0459578fd1e04a79a6df3f9ea7cfd758` | [transfer_results](transfer_results.json) |
| world-horizontal | 71 | `436085a1937d5bd94017c2608921f1a7b45f41d2` | `2f45eb53a2d64ae7bc83375a130124fc` | `6f96cbeb444b403684daf28d09f1694d` | [horizontal_results](horizontal_results.json) |
| world-mixture | 56 | `741339915e01bb4b84ad18446a4f218f5b148eda` | `0fb59f3d55884c5bbe3ee04af6ff5306` | `a70d3a6d2f154eb094da377cbafe81df` | [mixture_results](mixture_results.json) |
| world-two-readings | 1 | `72fcbd3e75c2048af6f371c0d1f3278492a623ef` | standalone | `777cb41fe8c94554a6845974deb261a5` | [two_results](two_results.json) |

## Verification and corrections

All 980 simulator tests passed. Both preparations produced 261 cases and 9,284 readings with 132 shared passes, 33 reference-only passes, 83 shared gaps and 13 candidate-only passes. Both parity ledgers have 52 open entries. No simulator law, status or uncertainty was changed. The new studies run outside the scored cases.

The first study passed 4 response, 8 Stanford timing, 17 clock and 19 phase checks. The transfer passed 4 new and 3 original Florence tests. The camera study passed all 5 tests. The continuous-radius study repeated the 13 response, transfer and camera tests and the 3 Florence tests successfully. Its first grid test `4fca156a7d9845d3b94a92766c1d15c3` expected a physical knot beyond 1.024 m. The final physical knot is exactly 1.024 m, followed by a guard knot. The initial result retains that failed assertion in its flags.

The final job verifies all 55 parent hashes against the archived reduction. It checks all source hashes except the changed test file, repeats all 4 mixture tests with the correct endpoint assertion and independently evaluates two rounded combinations of the measured phases using the original signed and absolute sums. All four passed. Both meshes exclude unit strength in both checks. No change to a physical input or integration was needed. Use the original mixture results together with the final correction.

## Collection

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies ca0beb9bef8c49508720ef2a5435a3a6 --json
python3 -S -m rip_queue.client fetch a5d803a0abd446c4a6ef180851b79528
python3 -S -m rip_queue.client studies 600a4d0cea1347f6b335c3ea8a2bcc30 --json
python3 -S -m rip_queue.client fetch 4b7f891befa640c89a29646627c33878
python3 -S -m rip_queue.client studies bdffce201c8745e6a0b1c38d26646733 --json
python3 -S -m rip_queue.client fetch 0459578fd1e04a79a6df3f9ea7cfd758
python3 -S -m rip_queue.client studies 2f45eb53a2d64ae7bc83375a130124fc --json
python3 -S -m rip_queue.client fetch 6f96cbeb444b403684daf28d09f1694d
python3 -S -m rip_queue.client studies 0fb59f3d55884c5bbe3ee04af6ff5306 --json
python3 -S -m rip_queue.client fetch a70d3a6d2f154eb094da377cbafe81df
python3 -S -m rip_queue.client fetch 777cb41fe8c94554a6845974deb261a5
~~~

Each linked JSON is the data object of the fetched summary.json. The input hashes refer to whole parent receipts. The study grids and reductions are pinned. The phases use SI units except where a height, radius or image scale is explicitly labelled.

## Reproduction

Check for existing results before launching. The following reproduce the historical runs, including the original endpoint test. To reproduce the corrected mixture study in one pass, substitute the final revision for its pin.

~~~sh
python3 -S -m rip_queue.client start world-distance --revision 763cb33af0ef9dd4dc9a0ea318605dc1d3e985bb
python3 -S -m rip_queue.client start j0651-debug-regression --revision 763cb33af0ef9dd4dc9a0ea318605dc1d3e985bb
python3 -S -m rip_queue.client start world-transfer --revision 55613c71536b49a2aa9d7fa548201569fb8af14a
python3 -S -m rip_queue.client start world-horizontal --revision 436085a1937d5bd94017c2608921f1a7b45f41d2
python3 -S -m rip_queue.client start world-mixture --revision 741339915e01bb4b84ad18446a4f218f5b148eda
~~~

The extra contrast check is bound to the exact original receipts. To repeat it against those receipts use

~~~sh
mkdir -p build/one-rule
python3 -S -m rip_queue.client studies 0fb59f3d55884c5bbe3ee04af6ff5306 --json > build/one-rule/0fb59f3d55884c5bbe3ee04af6ff5306.json
python3 -S -m rip_queue.client submit world-two-readings --revision 72fcbd3e75c2048af6f371c0d1f3278492a623ef $(jq -r '.stages[0].jobs[].id | "--after " + .' build/one-rule/0fb59f3d55884c5bbe3ee04af6ff5306.json)
~~~
