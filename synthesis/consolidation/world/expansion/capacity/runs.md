# Shared scheduler record

24 December 2026 · [Findings](README.md) · [Study submissions](../../../../../ansible/README.md#queue-a-whole-study)

Collected the [previous expansion study](../runs.md) first. Brain, D1 and D2 shared the new studies. Each numerical job used the private scheduler revision below. Read the stored summaries before considering a new launch.

| Recipe or study | Revision | Study | Summary job | Record |
|---|---|---|---|---|
| `world-capacity-clocks` | `5309cd94c0d2822c58c554d86b5b2860bcbf82ce` | [`4b4d40adaeed4a90be62fd384fd901d5`](https://scheduler.invalid/?study=4b4d40adaeed4a90be62fd384fd901d5#studies) | `6f56208916594bbaa52a035dd40e4db7` | 13 jobs, [ratios](clocks_results.json) |
| `world-capacity-check` | `6f26e15c602d56186fdb2e29ee170adf2feb4039` | single | `4ddc044eb53640a8a11d888789405895` | [8 checks](checks.json) |
| `j0651-debug-regression` | `6f26e15c602d56186fdb2e29ee170adf2feb4039` | [`54e239ced83e4b2297136e787833db70`](https://scheduler.invalid/?study=54e239ced83e4b2297136e787833db70#studies) | `0d4adf4813ba4e55970da8cef8a51179` | 6 jobs, [full replay](regression.json) |
| `world-capacity-grid` | `c51800a86c877ee58f942d9479eabe84b3f1cde5` | [`d2915f166f544adcb5887138d7456e0a`](https://scheduler.invalid/?study=d2915f166f544adcb5887138d7456e0a#studies) | `ac00d6e4e9a04189a58904e32ae21fca` | 112 jobs, [grid](grid_results.json) |
| `world-capacity-moments` | `c667acfb87b8de841ef28cb564c20a38d214adae` | [`a78eb24c4cc8448792434556a3f72247`](https://scheduler.invalid/?study=a78eb24c4cc8448792434556a3f72247#studies) | `54490e1fe9174740abad3fa9dcc285d0` | 112 jobs, [bound](moments_results.json) |
| `world-capacity-carry` | `2c699e9cd1a202b50231361b39cbdb1ec294025c` | [`4a7aa5e3aaf4472aad25db254cc65b8b`](https://scheduler.invalid/?study=4a7aa5e3aaf4472aad25db254cc65b8b#studies) | `d208f6196cf74965906052f3dab68c45` | 112 jobs, [forward transport and return](carry_results.json) |

Every listed study has been collected. The forward comparison completed with three tests and no numerical flags. Keep the six coarse mean-only wrong signs at both step sizes, the retained boundary tail and all nonzero return discrepancies. In the forward summary, p0 and p1 denote mean-only and limited first-moment transport. The t2 setting halves the original t1 step.

## Collection from the project root

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 4b4d40adaeed4a90be62fd384fd901d5
python3 -S -m rip_queue.client studies 54e239ced83e4b2297136e787833db70
python3 -S -m rip_queue.client studies d2915f166f544adcb5887138d7456e0a
python3 -S -m rip_queue.client studies a78eb24c4cc8448792434556a3f72247
python3 -S -m rip_queue.client studies 4a7aa5e3aaf4472aad25db254cc65b8b
python3 -S -m rip_queue.client fetch 6f56208916594bbaa52a035dd40e4db7
python3 -S -m rip_queue.client fetch 4ddc044eb53640a8a11d888789405895
python3 -S -m rip_queue.client fetch 0d4adf4813ba4e55970da8cef8a51179
python3 -S -m rip_queue.client fetch ac00d6e4e9a04189a58904e32ae21fca
python3 -S -m rip_queue.client fetch 54490e1fe9174740abad3fa9dcc285d0
python3 -S -m rip_queue.client fetch d208f6196cf74965906052f3dab68c45
jq '.files["summary.json"].data | {flags,tests,checked,baseline,excess,first}' build/brain-compute/results/54490e1fe9174740abad3fa9dcc285d0.json
jq '.files["summary.json"].data | {flags,tests,maximum,counts,examples}' build/brain-compute/results/d208f6196cf74965906052f3dab68c45.json
~~~

Each archived file is the summary.json data inside the returned packet. The input hashes identify the contributing jobs. The four measurement and parity jobs in the regression record scientific gaps in both preparations. Compare the tests and results branches with the [previous regression](../regression.json) separately from the scheduler outcome.

The grid columns follow [grid.py](grid.py). In [clocks_results.json](clocks_results.json), each integer under `inside` is a bit mask in the stored H order. A value of 63 includes every supplied H, and zero includes none. The complete signed predictions for the principal example are in `cases.axis_4.models["0.5"][mode].ratios[bits + "/" + stretch][rate]`. The silicon rates are in 10⁻²¹/s and optical/Cs rates in 10⁻¹⁷/year. The length sensitivity is a symmetric limit on magnitude, with no measured central value. Its numerical residual field is displacement from zero.
