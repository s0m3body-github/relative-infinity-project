# Prepared links on the shared queue

**Completed 21 December.** [Results and controls](results.md) · [Returned comparison](comparison.json) · [Final assignments](node-status.csv)

21 December 2026 · [Protocol, evidence and interpretation](README.md) · [Study definition](../../../../rip_queue/studies/transfer-links.json) · [Live dashboard](https://scheduler.invalid/?study=57791d936ee0428185717657c6f601f8#studies)

The first Brain pilot `01fbf20cfb1c4ef49becc05efdeaec7a` at `784e6557f53797b4355d63c9f43fc6040d56eefd` passed eight checks. Those include a direct trace of the two readers, delayed selection, the lower two-width lottery inequality in all three published pairs, the two timing routes and a check of the memory archive. The production study also tests a receiver holding two individually uninformative records.

The scheduler accepted 152 entries for `transfer-links`, ID `57791d936ee0428185717657c6f601f8`, at `eb8054748303e8618ae169edf141f427380285a6`. The [node snapshot](node-status.csv) retains each request, its parameters and any assignment already returned. Unassigned jobs remain in the common queue. The scheduler continues during suspension.

D1 passed all nine production checks, releasing the four physics stages. The pilot and production tests both verify that the lower two-width combination of S₁ and S₂ already exceeds the projection-lottery bound for all three quoted rows. The independent physical question is whether any surviving rule has the right disturbance, storage and receiver statistics together. The same restriction does not govern full teleportation of a new input.

Brain returned the ideal measurement replay with the existing 131 joint passes, 83 joint gaps, 33 reference-only passes and 13 candidate-only passes on 8,926 observations. The ideal priority replay still lists 52 open components. These baseline gaps are separate from the new comparison.

| Stage | Entries | Control or output |
| --- | ---: | --- |
| tests | 1 | Expanded checks `fbb70394553548f1842f3a6a7caf4e32` release the following four stages |
| contact | 8 | Full precision `482e54024aca4435bb371c946d3e56f8` and seven finite budgets |
| archive | 1 | Delft gates, signs and inferred control `ecb10d87737b4a57abda550a84f76716` |
| storage | 72 | Two directions, two pulse choices, transverse and longitudinal, three covariances and three grids |
| route | 64 | Eight signed couplings and eight matched seeds. Repeated predictions across arms are controls |
| comparison | 1 | `db266a49a45b43fdae9338950e81e2d4` checks the complete set of 145 physics inputs |
| suite | 1 | `73d0e0b5952f4d4ab682ffef3f9df823` |
| measurements | 2 | Both preparations on the unchanged register |
| register | 2 | Reference-passing components and replacements in both preparations |

The comparison verifies parent receipts, revision consistency and matching input hashes. Read `numerical_flags` and grid drift before scoring a physical difference. Check the regression stages separately. They do not enter the transfer model. A scheduler verdict of diagnostic indicates returned evidence. Physical comparisons can still fail.

## First returned readings

The [selected worker outputs](early.json) are a snapshot. The automatic reduction still has to check all refinements, seeds and covariance choices.

* **D1, full precision.** The lottery margins after shifting both scores down by two reported widths are +0.763, +0.642 and +0.567. The overlap and ideal matrix calculation give the same second-reader prediction. After calibration on the first reader, the prediction is 2.197 against Hu's 2.170 ± 0.020, then 2.118 and 2.113 against Schiavon's 2.096 and 2.064, each ± 0.003. Those last two discrepancies are shared. Check apparatus disturbance and calibration uncertainty before interpreting a model failure.
* **D1, delayed choice.** The fixed-record rule at the authors' estimated visibility gives 0.704 and 0.401 against 0.681 ± 0.034 and 0.421 ± 0.029. A late outcome can sort already recorded endpoints. This reproduces the selected fidelities without requiring an early message.
* **Brain, three nodes.** At 15 ns conditional the two-link product gives X = 0.743, Y = 0.743 and Z = 0.881. The archive gives 0.752 ± 0.017, 0.653 ± 0.019 and 0.701 ± 0.019. Calibrating one common extra loss on Z gives X = 0.628 and Y = 0.628. The remaining X error is −0.124. This is a failure of a simplified channel with one shared loss. Check the physical mapping of memory and communication axes, gate sequence and preparation errors before fitting separate axis losses. Repeated samples in the synthetic shortcut test cannot repair that calibration.

## Collection

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 57791d936ee0428185717657c6f601f8
python3 -S -m rip_queue.client status db266a49a45b43fdae9338950e81e2d4
python3 -S -m rip_queue.client fetch db266a49a45b43fdae9338950e81e2d4
python3 -S -m rip_queue.client studies 57791d936ee0428185717657c6f601f8 --fetch
~~~

Fetch completed evidence into `build/brain-compute/results`. Read `files["comparison.json"].data` in the verified report. Preserve the signed differences and both sets of visibility assumptions if the simple quantum calculation also misses. Use the existing ID for collection. The pinned submission key was `dec21-link-transfer-links-eb8054748303e8618ae169edf141f427380285a6`.
