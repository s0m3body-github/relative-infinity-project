# Runs and reproducibility

22 December 2026 · [Result](README.md) · [Frozen protocol](protocol.md) · [Shared scheduler](../../../ansible/README.md#queue-a-whole-study)

All numerical jobs, tests, sensitivity runs, reductions and archive checks ran on Brain, D1 or D2 through the scheduler. The controller prepared inputs and fetched the resulting evidence. These are private Git revisions. The archived results pin the physics sources, measurements and parent evidence. All listed final jobs have completed.

| Run | Pinned revision | Study ID or single job | Reduction or returned evidence |
|---|---|---|---|
| Simulator tests, measurements and parity, both preparations | `3d75b775cdea43bcb1fe0908987e0a83c084aec3` | `8f08209af0db4051a5c3b7cbe96383d6` | [976 tests](regression.json) · `833748733eb749d2af0d75602a5d4462` |
| Two eccentric systems, endpoints, three resolutions and controls | `1e6cdc464392d5fc999e4f9c0e415270d0c5126e` | `96912dc2c5a847d980c5c59cb4096d7c` | [110 jobs](crossing.json) · `602438e00abe45369c1d9f41f41a3ee9` |
| All 400 sealed optical parents | `fdd19022a9b0d978ce7a70f2d341bae94954d6de` | `9ba32946effd4da096b7d13c4f3f2ddd` | [1,600 states](circular.json) |
| Full selection in the 261-case edition | `be2b8f9b03ff942c681e773dca7e019db3b43238` | `f7ff7ccf3639408f8f744892aea1b33e` | [51 jobs and 19 tests](edition.json) · `2cda6bbd22474bc0b0740e2a17c09a92` |
| Any positive delay distribution within a crossing | `7a166cf13ed69260f0a03e03116c051ccbf18e32` | `d5a7b3c9747749a1a31bf743af9ddc3b` | [Bounds and three tests](support.json) · `89be4f47f56a44eba30b1a2970a5707a` |
| Public package compatibility | `f88eb4b293c8739ac8df00e504771d7f0598c385` | `bfa022e93d6143479e87d601c913e155` | [Completed base job](base.json) · `cc351c03ff7d42ba83447eaaf1e9ac1f` |
| Verified preview, common inertia range and public comparison | `e1c44fca36da784c9bd11f9029471db38194294a` | `530cdcaeda7c46d7be0e879d55b710e6` | [Final checks](verify.json) · `94212249bff74c0483e19885d3a3de11` |
| Inspect archive and perturb seven individual source masses | `e14863b6900b32715f134cfbb659b093bbff15d4` | `c2ba681ce7984574a259aac1780b5b85` | [Manifest, workspace and isolation](inspect.json) |

The first partial adapter batch `c8c8ba54991448b4991fc2a14d9c1c7d` at `084f92b4e842e65c82884c35be1c7703e185b169` tried to look up the shared EPTA failure in the GR-pass register. The replay `6d73ffc299f947d9aec17e4fff88aeb8` at `8114476f8cbaee21163d55a4556f58df53d2af3c` pinned its complete measurement digest instead. That partial replay compared one timing-selected J0651 example to a nominal GR reading. Supersede it with the complete edition run, which keeps both nominal columns together and reports the timing example separately. The first export check compared rows by position across a JSON sort. Only the public-base job from that batch is used. The verified export checks predictions by case and setting. It rejects a changed benchmark and tests that changing an observation cannot change any prediction.

## Collect without recalculating

From the repository root, query the scheduler before requesting new work. Fetch a reduction by job ID. Each summary contains the parent hashes. The preview is stored as data in the completed preview job.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies f7ff7ccf3639408f8f744892aea1b33e --json
python3 -S -m rip_queue.client fetch 2cda6bbd22474bc0b0740e2a17c09a92
python3 -S -m rip_queue.client fetch 94212249bff74c0483e19885d3a3de11
python3 -S -m rip_queue.client fetch fd6a73d0a13f4a27bc54297b54b7e2b0
mkdir -p build/one-rule
jq -er '.files["reading.json"].data.row.zip_base64' build/brain-compute/results/fd6a73d0a13f4a27bc54297b54b7e2b0.json | base64 --decode > build/one-rule/Hajduch-world-replay-preview.zip
~~~

Archive SHA-256 is `49bae1f1ab207d6772abcf21be2ba62cf8a453be1199744d314b5c204ff331d1`. The workspace probe ran `python3 -S -m synthesis.consolidation.world.replay_world --json` on a node. In the exported package the equivalent entry point is `python3 -S -m simulator.replay_world --json`.

## Reproduce after a relevant change

Use the normal studies on the desired committed revision. These examples show the original pins. Preserve the existing evidence files when comparing a change. The edition step uses the supplemental register, including the combined lunar rotation, in a temporary directory. It preserves the private simulator tree. The baseline regression recipe retains all simulator tests, both measurement runs and both parity reports.

~~~sh
python3 -S -m rip_queue.client start j0651-debug-regression --revision 3d75b775cdea43bcb1fe0908987e0a83c084aec3
python3 -S -m rip_queue.client start world-crossing --revision 1e6cdc464392d5fc999e4f9c0e415270d0c5126e
jq -r '.inputs | keys[] | "--after", .' synthesis/relativity/individual/spin/inertia/diagnostics/matched.json | xargs python3 -S -m rip_queue.client submit world-circular --revision fdd19022a9b0d978ce7a70f2d341bae94954d6de
python3 -S -m rip_queue.client start world-edition --revision be2b8f9b03ff942c681e773dca7e019db3b43238
python3 -S -m rip_queue.client start world-support --revision 7a166cf13ed69260f0a03e03116c051ccbf18e32
python3 -S -m rip_queue.client start world-verify --revision e1c44fca36da784c9bd11f9029471db38194294a
python3 -S -m rip_queue.client submit world-inspect-export --after fd6a73d0a13f4a27bc54297b54b7e2b0 --revision e14863b6900b32715f134cfbb659b093bbff15d4
~~~
