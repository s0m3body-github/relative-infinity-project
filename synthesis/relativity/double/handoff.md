# Scheduler handoff for 17 December 2026

Brain returned and both studies completed through the [shared scheduler](https://scheduler.invalid/#studies). Each graph has 108 stellar models and one evaluation, pinned to `f46215435772218672545d70e44a5b0c2a8d4047`. All 218 receipts, parent links, job grids and content digests verified. Both reductions reproduced the [local calculations](README.md#reproduction) within the replay tolerances.

| Study | ID | Brain | D1 | D2 |
|---|---|---:|---:|---:|
| [Orbit](study.py) | [c774c3bf456249e1bcc1d9d39c43d533](https://scheduler.invalid/?study=c774c3bf456249e1bcc1d9d39c43d533#studies) | 95 | 8 | 6 |
| [Transfer](transfer.py) | [86651afcef764b24b7dd121bb264b839](https://scheduler.invalid/?study=86651afcef764b24b7dd121bb264b839#studies) | 96 | 8 | 5 |

[Job records](studies.json) · [Server digests](digests.json) · [Local digests](local.json) · [Remaining transfer results](../transfer/completed.md) · [Comparable masses, joint contours and J1757](../action/README.md)

After reproducing the local files, collect by ID without launching new work.

~~~sh
python3 -S -m rip_queue.client studies
cp synthesis/relativity/double/{studies,digests}.json build/double-parity/
OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 build/lunar-rotation/env/bin/python -B -m synthesis.relativity.double.queue collect
~~~
