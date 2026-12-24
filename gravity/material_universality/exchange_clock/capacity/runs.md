# Node experiments on 17 December 2026

All six studies finished. The 158 jobs comprise 152 numerical jobs and six automatic evaluations. Each numerical job ran its module's tests first with assertions enabled. The evaluations read the parent receipts and verify grid coverage. All were diagnostic studies with self-contained controls. They leave the registered simulator laws, measurement criteria and parity baseline unchanged. No general simulator or parity replay was run for these standalone alternatives.

The shared scheduler served the studies on Brain and D2. D1 was busy on longer pulsar work. The scheduler now offers a mix of recipes to satellite workers when there are more than 128 candidates, preserving already admitted work. The web service change at `eac09d7d3b0707116d966e9f514fad0de23e0b50` passed 31 infrastructure checks on Brain. [Scheduling guide](../../../../ansible/README.md)

## Read or reproduce a study

The links below point to the study dashboard, test module and selected JSON results from the corresponding evaluation. The result extracts retain the evaluation's numerical values. Full signed rows, alternative parameters and parent hashes are available from the scheduler. Read the commands from the repository root. Fetch retrieves a completed evaluation into `build/brain-compute/results`. Starting a study creates new jobs.

### capacity-mirror

[41 jobs on the dashboard](https://scheduler.invalid/?study=f4eac17420c3429b9628867fee1fb3da#studies) · [Study definition](../../../../rip_queue/studies/capacity-mirror.json) · [Tests](test_mirror.py) · [Results](data/mirror.json)

```sh
python3 -S -m rip_queue.client studies f4eac17420c3429b9628867fee1fb3da
python3 -S -m rip_queue.client fetch ba4834b2ca874800b4707d6fb47eca05
python3 -S -m rip_queue.client start capacity-mirror --revision 1ec9331433ee5546b82a3565eb35d5543541b7b4
```

### capacity-boost

[33 jobs on the dashboard](https://scheduler.invalid/?study=dc3264efce4a495094b30bd2c7520488#studies) · [Study definition](../../../../rip_queue/studies/capacity-boost.json) · [Tests](test_boost.py) · [Results](data/boost.json)

```sh
python3 -S -m rip_queue.client studies dc3264efce4a495094b30bd2c7520488
python3 -S -m rip_queue.client fetch fdd44c7893d041b2ba7bab487ccc5aaa
python3 -S -m rip_queue.client start capacity-boost --revision bad70fd9cafad1a35545aa8b4974d0ac9b5a74e0
```

### capacity-axes

[25 jobs on the dashboard](https://scheduler.invalid/?study=abc079fa9f8548da90a643627591c22a#studies) · [Study definition](../../../../rip_queue/studies/capacity-axes.json) · [Tests](test_axes.py) · [Results](data/axes.json)

```sh
python3 -S -m rip_queue.client studies abc079fa9f8548da90a643627591c22a
python3 -S -m rip_queue.client fetch 826cc6b1c9e6476da959ce6e75fe01d4
python3 -S -m rip_queue.client start capacity-axes --revision 42e6717962137f4a08d7f64edf871eece4242168
```

### capacity-rubidium

[9 jobs on the dashboard](https://scheduler.invalid/?study=10346453261641438934accc117d358e#studies) · [Study definition](../../../../rip_queue/studies/capacity-rubidium.json) · [Tests](test_rubidium.py) · [Results](data/rubidium.json)

```sh
python3 -S -m rip_queue.client studies 10346453261641438934accc117d358e
python3 -S -m rip_queue.client fetch 25f0a525c30e4f31bf743fa32e0405fa
python3 -S -m rip_queue.client start capacity-rubidium --revision 79660aee3927eaea751c26d9fdfcfd371000b4d7
```

### capacity-register

[17 jobs on the dashboard](https://scheduler.invalid/?study=d5975a7a3e49449b9dc29f1818f92cad#studies) · [Study definition](../../../../rip_queue/studies/capacity-register.json) · [Tests](test_register.py) · [Results](data/register.json)

```sh
python3 -S -m rip_queue.client studies d5975a7a3e49449b9dc29f1818f92cad
python3 -S -m rip_queue.client fetch bcff24ba321a4abebdee27c3ff875e5a
python3 -S -m rip_queue.client start capacity-register --revision 0dce79a1b33f5259bfbb02c1f1efcf4cabbb18af
```

### capacity-diamond

[33 jobs on the dashboard](https://scheduler.invalid/?study=af8de98b72b84eaf882d3e767aa45be5#studies) · [Study definition](../../../../rip_queue/studies/capacity-diamond.json) · [Tests](test_diamond.py) · [Results](data/diamond.json)

```sh
python3 -S -m rip_queue.client studies af8de98b72b84eaf882d3e767aa45be5
python3 -S -m rip_queue.client fetch 187eff5527e84a9389c33b41ac856dfa
python3 -S -m rip_queue.client start capacity-diamond --revision 18f86e9a3bf35fb29ccc879370062f3364b5685a
```

## Pilots outside the study totals

The first mirror pilots were `1ce4694c4ece4fd99067bd722371f489` and `ce91cb3f914d46ee847e91cc4d0256d4` at `efc46cab3ab8b00dc92c1d5281523e065731e4fb`. The latter hit the principal-band guard for $a=0.02$, 32 sites per unit, box length 14 and quadratic response. A regression preserves that failure. The common comparison grid begins at 80 sites per unit, where every response stays on the chosen branch. Revised pilots were `dc3ec59d4d464d9da77b971576ac88f6` and `f66a06591a294b03b3b7df34801f0ec5` at the mirror study revision.

At `00d647ad10309e8faa272fac5e6ded57027b7ecd`, pilot `c472966e7fce4f20b49c940c8b03af13` exposed the unreported uncertainty at zero in the caesium spin histogram. The corrected pilot `25744fc4557a4a4ea19db82439778d38` preserved that row with a null uncertainty and added a regression.

Other pilot IDs at their study revisions were `209f49b8acfa454cb8187cad063aacb9` and `0b8a6e9309754bc789173e5d1deae23f` for boosts, `70b2b368cb82458a9f508b086ee39da3` for spatial axes, `7d562ab05f2e4361a0cbb91f2d8cb42c` for rubidium and `dce08cef3bd0497dae14116698c470d1` for the causal diamond. The diamond pilot used the same deterministic seed as its matching study cell. No pilot is counted as independent evidence.

[Research conclusions](README.md)
