# Shared causal field studies on 18 December 2026

[Research conclusions](shared.md) · [Measured lithium comparison](beam.md) · [Scheduling guide](../../../../ansible/README.md)

Four studies total 973 jobs, including four automatic evaluations. Each numerical job runs the corresponding tests with assertions before computing its sample. The four pilots and five baseline checks below are separate. No pilot enters the statistics. All calculations and tests were dispatched via the shared scheduler. The numerical results are for the revisions shown here.

All four studies finished and were evaluated. The [integer replay](integer.md) includes the signed aperture biases, error definitions, selection of controls and zero-exchange counterexample. In `worst_by_resolution` the array axes are rule then precision. Within individual rows the last axis is wave parameter. The criterion for each signed aperture bias uses the absolute value of the mean when comparing configurations. The scalar-message experiment and the flux-message experiment use different stored quantities and apertures.

Each command block below first checks status, then retrieves the complete result with signed rows and parent hashes under `build/brain-compute/results`. Starting the pinned study again uses the existing request key by default. Keep the dashboard and API as the only dispatch route.

## capacity-overlap

[385 jobs](https://scheduler.invalid/?study=5a1077a6d9ca4774a19157dc4ebc83ab#studies) · [Study](../../../../rip_queue/studies/capacity-overlap.json) · [Tests](test_overlap.py) · [Selected results](data/overlap.json)

Pilot `b1cc2604a9844f878bd707fa1dd714ae` used this same revision.

```sh
python3 -S -m rip_queue.client studies 5a1077a6d9ca4774a19157dc4ebc83ab
python3 -S -m rip_queue.client fetch 7a3b222e87b74d858550d5ae151b1d37
python3 -S -m rip_queue.client start capacity-overlap --revision 3ea828aa725a5bd344e40a846b9d8af1eb830f68
```

## capacity-links

[193 jobs](https://scheduler.invalid/?study=5e4067a19b5d4a118947d67a8536c662#studies) · [Study](../../../../rip_queue/studies/capacity-links.json) · [Tests](test_links.py) · [Selected results](data/links.json)

Pilot `158e02f9bc614647beeefc5569291d90` used this same revision.

```sh
python3 -S -m rip_queue.client studies 5e4067a19b5d4a118947d67a8536c662
python3 -S -m rip_queue.client fetch 470669e676f54eb5ba675ead106e6ebc
python3 -S -m rip_queue.client start capacity-links --revision 80bf7735569b9aa34e0ce35961a87dda7eceb304
```

## capacity-drift

[10 jobs](https://scheduler.invalid/?study=9d70336dfc66406487b97ebe9acba261#studies) · [Study](../../../../rip_queue/studies/capacity-drift.json) · [Tests](test_drift.py) · [Selected results](data/drift.json)

Pilot `021365af531e4292b68aff4bdacb20bb` used this same revision.

```sh
python3 -S -m rip_queue.client studies 9d70336dfc66406487b97ebe9acba261
python3 -S -m rip_queue.client fetch 1c62042b1b0742158de9ead0a9e2ecf7
python3 -S -m rip_queue.client start capacity-drift --revision 20aec832eeb0a9a635fd5c3162deb7a8b4df9756
```

## capacity-integer

[385 jobs](https://scheduler.invalid/?study=718759b940414eeeb028b67b14529214#studies) · [Study](../../../../rip_queue/studies/capacity-integer.json) · [Tests](test_integer.py) · [Numerical maxima](data/integer.json)

Pilot `79d64c26b6eb43a192a86e5874c2b40e` used this same revision.

```sh
python3 -S -m rip_queue.client studies 718759b940414eeeb028b67b14529214
python3 -S -m rip_queue.client fetch a40167d12ffb483686f55ccdd42c4e2f
python3 -S -m rip_queue.client start capacity-integer --revision e3dacbb6f523613dc8388979fb3de87ae4bac336
```

## Check of the integer evaluation

One additional job on D1 checked the archived group extrema, replayed a 512 by 512 mesh and passed both [audit tests](test_integer_audit.py). It is outside the 973-job total. The [result extract](data/integer-audit.json) stores signed extrema with their standard errors, the inactive-branch bound and the example rows in the order unrounded, right first at 8 bits, right first at 24 bits and left first at 24 bits. The [audit](integer_audit.py) checks the identity of its parent evaluation and the coverage of all 384 numerical receipts.

```sh
python3 -S -m rip_queue.client fetch 06e84ff899d2496e8ce318b9cca69d88
python3 -S -m rip_queue.client submit capacity-integer-audit --revision 9a79c331d785bee7de184f5e1767ff2a7f8f0a92 --after a40167d12ffb483686f55ccdd42c4e2f
```

## Frozen baseline

At `20aec832eeb0a9a635fd5c3162deb7a8b4df9756`, full discovery `d8ba1702998f4cc9a51b33f5e1c23107` passed 968 simulator tests. The new research modules have their own tests. The 260 registered cases at this revision exclude the uncommitted lunar combined-rotation case. No simulator law was replaced by the alternatives.

| Preparation | Full measurement receipt | Parity receipt |
| --- | --- | --- |
| Ideal | `232881bd1bbe4ea395ab1d1c91416093` | `a5bdaee8ce23436a8710227c2b72e0b5` |
| Stage survival | `25c5e4ce3b3e4864be91b56e18335599` | `cfa7aae2c4d94db9b9f8eaeb17835e30` |

Each preparation scored 8,926 readings. At the original case criteria 131 pass both models, 33 pass only the reference, 13 pass only the candidate and 83 have gaps in both. The component audit retains 52 open targets in each preparation. A gap is a completed scientific comparison. The held-caesium source phase, Pound–Snider shift and fibre exchange bands remain joint passes. These receipts describe the existing simulator, separate from the conditional clock and scalar-field tests.
