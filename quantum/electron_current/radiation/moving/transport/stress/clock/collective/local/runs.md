# Evidence for a finite drive and two clocks

[Results](README.md) · [Local equations](mechanics.md) · [Interference and the joint test](comparison.md) · [Full review](../../../../../../../../../simulator/lab/shell-review.json)

Martin Hajduch posed the research problem. OpenAI Codex prepared these model variations, derivations, computations and review. All calculations ran through the shared scheduler on Brain, D1 and D2. The table gives runtime revisions. The public checkout contains selected evidence. The two versions of each repeated study use the same grid.

| Study | Runtime revision | Study ID | Reduction | Jobs |
|---|---|---|---|---:|
| [scale-chain](springs.json) | `857919e69a736a3926284e5c0479db916aeed351` | `a21e7873877e4d109b07567c194fa40d` | `e56138c2c12f47379414f00f972d25dd` | 27 |
| [scale-pump](loads.json) | `b8d5f72cd29be9838c7b002924e936b75b1fdfab` | `f2394ef5002d41398b54920d6d95c68e` | `f85f10fb6d2140759954ce149bd816e7` | 195 |
| [scale-uniform v1](adaptive.json) | `fbe346b51d69cc67ef89afba4c7a1dd3c5620aa8` | `86971fae77f14868b6b6fe447d674886` | `048103c35958444d89f61a3045029d68` | 27 |
| [scale-uniform v2](retuned.json) | `423a59730428eed195ac445cbf7b7aebb53fcb42` | `963317ee8db84c27b3c7fa12a41dde96` | `26b6d4b2219442a1a147ac35f0e1ff33` | 27 |
| [scale-copies](parity.json) | `f242c8ed8f7276ee76a56b1c8844103347a50626` | `7dd31204f46140cb96f52894519b54ac` | `0c9387659deb4aae9ce3f2148dbd1271` | 27 |
| [scale-transfer v1](first-transfer.json) | `52ea7e8216ce806125cf173ea530ca8b9c225041` | `60029d139e1840638433a2911530e888` | `9bed79c7f15c4cc48e837d1b14455144` | 65 |
| [scale-transfer v2](together.json) | `c0ca8056edc935b69376d4ce3dd42a5bdb8a2b13` | `c6597bee8f7042f8adccb31fad173678` | `06647d073b3c4226a7931f855a04f475` | 65 |
| [architecture-review](../../../../../../../../../simulator/lab/shell-review.json) | `3f26068c5d9a454e019538b64f1789f99473ec94` | `5264f92c184a47bfacceb1d6dd044fe6` | `dde7963918cf4ef3aeb1db118572eb6c` | 11 |

## Sequence and adverse cases

1. The [first plan](protocol.md) and [timestamp](forecast-push.json) preceded the local support, mechanical pulse and two-copy calculations. These use the earlier material derivatives, fixed gain and field histories. The sign of the ordinary mixer was known. The constituent parity comparison was new to this model.
2. The small leakage from a uniform spring motivated the [one-rate test](uniform.md), [timestamped here](uniform-push.json). The first reduction preserved the failing joint residual despite the small outgoing transform. Keep the missing cell weight and negative unsupported direction distinct. The second version fixed the weight on the same preparations. The [issued sources](../../../../../../../../../simulator/lab/issued/scale-uniform.v1.zip) preserve the original error.
3. The [transfer plan](transfer.md) and its [timestamp](transfer-push.json) preceded joining the clock and the new sources. The first mechanical reduction duplicated the emitter normalization. Its [issued sources](../../../../../../../../../simulator/lab/issued/scale-transfer.v1.zip) and all raw comparisons remain available. The corrected calculation derives the mechanical vertices separately. The one actuator operates on all eight sources without adjusting work to equalize their responses.
4. The initial architecture review `2d12cbc2a6214881a7d48eac4b883225` at `38bf7e94672c2db9b377f4491604b07804ab342a` stopped before reduction. Both the portable replay and the simulator suite required identical floating point calibration values across machines. For example, at pitch 1/32 the same calibration returned 0.31816945264689483 and 0.3181694526469516. The review now requires exact step counts and relative agreement within $10^{-12}$ in the angle, spring and acceleration. A deliberate $10^{-10}$ relative force change must fail. The evidence files are unchanged.

## Whole simulator result

The [repeated review](../../../../../../../../../simulator/lab/shell-review.json) completed on D1 and D2. All 1,070 simulator tests and 140 study tests passed. The review checked 45 experiment contracts and 230 assumption definitions. Both preparations kept all 9,284 observations with 132 joint passes, 83 joint gaps, 33 reference-only passes and 13 model-only passes. The priority and adverse controls remain in the register.

The strict byte comparison **retains a gap**. Stage survival matches all 261 baseline case digests. Ideal matches 258. The three differences are the Stanford narrow Bragg, three-cloud and tungsten-source phase cases. Both complete outputs match the previously archived native [arithmetic variants](../../../../../../../../../simulator/lab/arithmetic.md), including the full ideal digest beginning with `d529d765`. The two reported totals are computed independently for the two preparations. No acceptance criterion or historical formula changed.

## Reproduction

The [portable adapter](../../../../../../../../../simulator/lab/shell.py) verifies the archived controls, projects parity distributions into differential phases and checks the mechanical projections. The full arithmetic, grids and force histories are generated by the named studies. The portable check reads issued source bytes without executing them.

~~~sh
python3 -S -m simulator.lab verify scale-chain.v1 scale-pump.v1 scale-uniform.v1 scale-uniform.v2
python3 -S -m simulator.lab verify scale-copies.v1 scale-transfer.v1 scale-transfer.v2
~~~

For fresh scheduled work inspect the existing receipts first. The exact launches were

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client start scale-chain --revision 857919e69a736a3926284e5c0479db916aeed351
python3 -S -m rip_queue.client start scale-pump --revision b8d5f72cd29be9838c7b002924e936b75b1fdfab
python3 -S -m rip_queue.client start scale-uniform --revision fbe346b51d69cc67ef89afba4c7a1dd3c5620aa8
python3 -S -m rip_queue.client start scale-uniform --revision 423a59730428eed195ac445cbf7b7aebb53fcb42
python3 -S -m rip_queue.client start scale-copies --revision f242c8ed8f7276ee76a56b1c8844103347a50626
python3 -S -m rip_queue.client start scale-transfer --revision 52ea7e8216ce806125cf173ea530ca8b9c225041
python3 -S -m rip_queue.client start scale-transfer --revision c0ca8056edc935b69376d4ce3dd42a5bdb8a2b13
python3 -S -m rip_queue.client start architecture-review --revision 3f26068c5d9a454e019538b64f1789f99473ec94
~~~

The source studies share the same calibration and the receiver preparations supply independent reference copies. The experiments count as mathematical tests under those assumptions. There is no new empirical match, independent physical transfer or verified removal of a physical law.
