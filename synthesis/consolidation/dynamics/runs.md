# Moving-star studies and handoff

22 December 2026 UTC · [Findings](README.md) · [Methods](derivation.md) · [Paired inputs and IDs](jobs.json) · [Host and parameters per job](nodes.csv) · [Returned receipt digests](receipts.json)

The [closing audit](audit.json) checked **2,248 completed jobs** including the six automatic reductions. Brain ran 2,075, D1 ran 93 and D2 ran 80. The test jobs, pilots, joint comparison and closing audit are separate. The [joint result](results.json) at `beeca31c5632a26ee6858c1062168e559bd83032` covers the first five studies with a dispatch-time host snapshot. The [sixth study](rotation-jobs.json) uses that result. The closing audit `bfe48fc6fe53454ab7a5667fe451408d` at `cad33a79af35eafabb7da016d082687c8397db78` checks the final CSV, source receipts and all six score payloads. Keep calculations, tests, pilots and reductions on the shared scheduler. Fetch the pinned runs before any replay.

| Study | Jobs | Revision prefix | Reduction |
|---|---:|---|---|
| [shell-stability](https://scheduler.invalid/?study=21cac840f1284185957393392ea8b1b6#studies) | 361 | 9bdd944b | `d7e678efe5314b7792120ba6edc767b1` |
| [shell-pulse](https://scheduler.invalid/?study=f90027ae98cd434bbbfeeef26481bf8a#studies) | 433 | 757264d4 | `4eaaead124be48899f0c2eb6823af37e` |
| [shell-radius](https://scheduler.invalid/?study=f1f0e112efd94f2cba97c742054acbe3#studies) | 497 | b6923e21 | `ed18a37b1d70486b8aed47d2f18b9c38` |
| [shell-ray](https://scheduler.invalid/?study=328ab42b2ba042b7ba05eb0f10b53f8d#studies) | 289 | fe059b07 | `490d1ea2d3a047c98f208bbfb051d225` |
| [shell-transfer](https://scheduler.invalid/?study=a9194d49203d476c9c360fe420abfdfc#studies) | 505 | 00d76949 | `8b8380b04e9546e29affea3fe61ab75e` |
| [shell-spin](https://scheduler.invalid/?study=2c24922e95d34fea96823493f6dadeb1#studies) | 163 | 87440c9b | `faf4cbdfc466444c8012a3a53f0ad2ca` |

### Collection

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client fetch bfe48fc6fe53454ab7a5667fe451408d
python3 -S -m rip_queue.client fetch 139f9a0706cb4b18a5b9471281155759
python3 -S -m rip_queue.client studies 2c24922e95d34fea96823493f6dadeb1 --json
python3 -S -m rip_queue.client fetch faf4cbdfc466444c8012a3a53f0ad2ca
python3 -S -m rip_queue.client status f635319511424fa3897e559f7177b51d
```

Files appear in `build/brain-compute/results`. Read the embedded `summary.json` for an individual study or `comparison.json` for the joint run. The older optical comparison has independent dependencies. [Joint code](review.py) checks the source hashes, individual parent IDs, revisions and tests and retains the prior consolidation. The original constraints, two preparations, 968 simulator checks and archived measurement suite are unchanged and reused. No registration or simulator code was changed.

### Checks and mistakes caught

* Run the recipes `shell-variation-check`, `shell-pulse-check`, `shell-material-check`, `shell-ray-check`, `shell-transfer-check` and `shell-spin-check` on a new revision before changing the corresponding models. The pilot `shell-joint` can verify the first four scores against controls while the transfer study runs. For fresh studies pin all new IDs in [the plan](jobs.json), preserve the original plan, and update the extracted curves and response receipts consistently.
* The first direct clock pilot `28b710169cb74558b8c6f89ac61038ed` used the square root of the inertia in the eigensolver. The signed contrast regression caught it. The corrected calculation checks the four lowest eigenvalues separately before propagating a ray. This precedes every full ray job.
* The first spin check `e3dbfc3dff5c4226a9280417fddb8104` found duplicate keys for the material and spin source digests. Both are now retained. The corrected test `2717f9c343b74b9b92582d2ae0255854` passed. The CLI converts digit-only single-job values to integers. Keep choice parameters as strings through the study manifest or the client JSON API.
* Numerical flags are independent of experimental outcomes. The radial, pulse and direct timing tests share the same material profiles. The normal-mode test changes the evolution and readout method while retaining the same spatial operator.

### Rotation

The [sixth study](spin.py) at `87440c9b41645d227c1d2b1dff77ac1caa472f9d` consumes the nine frozen materials and the previous comparison. Its [automatic score](spin_score.py) keeps the two selected cases separate from the seven controls. Use the [prior rotation law](../../relativity/motion/rotation.md) with local angular inertia proportional to energy density plus pressure for isotropic matter. With the local lapse and radial slope, take the dimensionless shear coefficient to be the slope divided by the lapse. This angular continuation and uniform slow rotation are additional assumptions. Check the discrete angular work identity including the exterior gap and compare to the [conventional slow-rotation equation](https://arxiv.org/pdf/2206.08579#page=7). Omitting pressure or the lapse is an adverse control.

Use 1,024, 4,096 and 16,384 layers. Start the mass solution from each archived count and areal table separately and refine it on a common areal background. Pair these initializations with two grids in the square root of the enthalpy deficit. Keep the nine masses, four interpolation checks, the 129 original settings and the five orbital laws from [the Double Pulsar study](../../relativity/action/README.md). The reference advance shares each trial's stellar inertia. The independent Hartle comparison separately tests that inertia. Keep the joint clock/shape contour, old marginal, extra radiation term, shape-free tilt limits, hierarchical spin reduction and the adverse iterative eclipse reduction. No calibration setting represents a new observation.
