# Evidence for a moving shell and two ways to read its clock

[Overview](README.md) · [Carrier and motion](source.md) · [Flow and energy](support.md) · [Clock detector](clock.md) · [Full review](../../../../../../../../../simulator/lab/cavity-review.json)

Martin Hajduch posed the research problem. OpenAI Codex prepared the variations, derivations, computations and review. All six dependent reductions and their trials ran through the shared scheduler on Brain, D1 and D2. The table gives runtime revisions. The public tree keeps the selected source and evidence.

| Study | Runtime revision | Study ID | Reduction | Jobs |
|---|---|---|---|---:|
| [scale-cavity](zeros.json) | `d21c3c2729f3ac4db137808c41b2587ac15fa346` | `66408ea5eb5d48a192f9d80f7901b59e` | `1fb34bffed164b869eedd87d5e361c9f` | 51 |
| [scale-recoil](motion.json) | `13fe344a38f5e12312c224213f2af949fb6d49a9` | `70cf5a6c10ec466cab79390ecdc6587b` | `416941a997b84ee7a0b8620b8e8da704` | 99 |
| [scale-flow](redistribution.json) | `97c66dbbfe7764067d923b13b36482285d5eaaea` | `0a29d2053b2f47aa805fd51c3aa820eb` | `d3028238f0fc4432975f97230e396580` | 35 |
| [scale-fringe](fringes.json) | `5c55d4c703cd7ffbcc5104d17b1caf01ada67849` | `91c74bf14cf54337a752aa8604ebeb7a` | `6144f0a9b8d245eebfa6e780f8cce4c6` | 165 |
| [scale-resolution](resolved.json) | `b4423082b2d0eaf6f890d18ff7c3e098053c7aa6` | `6f204d960d1d43a6a8c2c54f57d88763` | `19971c6a0fbd49598c2be792a7674ea7` | 27 |
| [architecture-review](../../../../../../../../../simulator/lab/cavity-review.json) | `24c9bfdafe205504b9443be0a7dd313260273b88` | `fd53f6db5218489ba226e26ca39ef873` | `13635f4cfb104602b50e52d519cb614c` | 11 |

## What was known

* The [old switched-source discrepancies](../signals/runs.md) motivated a conserved number source with no imposed history after release. The [first plan](protocol.md) was [recorded](forecast-push.json) before the geometry and recoil runs. The support stores energy, responds to a force and requires an initial state. The restricted two-body calibration and separate optical failures remain in force.
* The new layer motion followed the failure of a rigid translation to suppress all open channels at twice the frequency. The [flow proposal](flow.md) was [recorded](flow-push.json) before comparing amplitudes and energy placement. It retains the force residual without the extra inertia. Static equilibrium changed. This does not count as removal of a dependency on identical inputs.
* After the diagonal readings were known the [analyzer comparison](detector.md) was [fixed](detector-push.json). Keep the original three momentum grids, ordinary mixing, wrong transfer and all windows. The opposite signs emerged in these data. The [higher-resolution criterion](resolution.md) was [recorded](resolution-push.json) before increasing the momentum grid. This reuses the same physical preparations and addresses numerical sensitivity.
* The [full review](../../../../../../../../../simulator/lab/cavity-review.json) covered 38 contracts, 216 assumption definitions, 1,069 simulator tests and 130 study tests. Both historical preparations matched all 261 case digests and their complete reports, with 9,284 observations each. Both retain 132 joint passes, 83 joint gaps, 33 reference-only passes and 13 model-only passes. The parity and measurement jobs accordingly retain scientific gaps. No measured success, withheld physical transfer or verified removal has been added.

## Reproduction

The [portable checks](../../../../../../../../../simulator/lab/cavity.py) recompute radiation and harmonic minima, reconstruct the energy account and field-to-beat comparison, and recover the fringe derivatives from the bit records. These archive checks leave the full quadratures, time evolution and spectral calculations to the scheduled studies.

~~~sh
python3 -S -m simulator.lab verify scale-cavity.v1 scale-recoil.v1 scale-flow.v1 scale-fringe.v1 scale-resolution.v1
~~~

For fresh work on the project scheduler inspect the existing receipts first. The exact commands below identify the issued studies. A dependent review requires every trial and its source hashes.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client start scale-cavity --revision d21c3c2729f3ac4db137808c41b2587ac15fa346
python3 -S -m rip_queue.client start scale-recoil --revision 13fe344a38f5e12312c224213f2af949fb6d49a9
python3 -S -m rip_queue.client start scale-flow --revision 97c66dbbfe7764067d923b13b36482285d5eaaea
python3 -S -m rip_queue.client start scale-fringe --revision 5c55d4c703cd7ffbcc5104d17b1caf01ada67849
python3 -S -m rip_queue.client start scale-resolution --revision b4423082b2d0eaf6f890d18ff7c3e098053c7aa6
python3 -S -m rip_queue.client start architecture-review --revision 24c9bfdafe205504b9443be0a7dd313260273b88
~~~
