# Two-clock evidence and replay

**25 December 2026 · [Findings](README.md) · [Experimental scope](../../../../simulator/programme.md) · [Physical inputs](inventory.json)**

The [initial protocol](https://github.com/s0m3body-github/relative-infinity-project/commit/ce2d0ff72ac9cca6a4132b32bfc4597a23d26bdc) was public before the new simulation. Its [push record](protocol-push.json) is separate from the [later count calculation](https://github.com/s0m3body-github/relative-infinity-project/commit/365f6f581b2c8c5c0c113dbe3474a3f06306399e) and [second push record](count-push.json). The latter uses known histories. All laboratory observations were already available. All calculations, tests and reductions ran through the shared scheduler on Brain, D1 and D2. Both calculations were produced in the same research collaboration.

## Public replay

From the repository root with Python 3.12 and the project's scientific dependencies installed, run the following command. The first job checks the numerical histories and the second checks reconstruction from the ordinal number of each return. The replay compares both sets of results, including the laboratory reductions, against their stored rows. The comparison is strict and can expose platform-dependent floating-point differences.

~~~sh
python3 -m synthesis.consolidation.world.relational.replay
~~~

The [original arithmetic and receipts](https://github.com/s0m3body-github/relative-infinity-project/tree/8a51564cffc479201e688d5146e8de6c631bfe16/synthesis/consolidation/world/relational) retain the scheduler's absolute paths in two source keys. The portable [reader](count.py) strips the worker prefix before verification. The [replay](replay-results.json) records the source digest change. All 11 exchange and 10 count rows were unchanged. The portable command reuses the full simulator check below and runs the focused tests again. The test counts overlap.

## Study ledger

The pins in this table identify the research repository. The public GitHub commits above identify the corresponding protocols and evidence.

| Study and returned evidence | Pinned revision | Study ID | Final job |
|---|---|---|---|
| [Both simulator preparations](register-results.json) · 6 jobs | `fdecfccea19ce8eba5f43d28c4040c556a0670a7` | `ded3c9dff8a64d4f867c7d04a0270520` | `a5c6445422b04b789121fd7e503e26e4` |
| [Finite exchange, orbit and two laboratory checks](exchange-results.json) · 12 jobs | `6198565333bf2b39dcead18ff7291b530a6bb0ab` | `880c123c672d4b32a390bdf58fb2290c` | `3c4482fcf21a410cbf420d6a1e8b7cbf` |
| [Exact contact clocks and assessment](count-results.json) · 11 jobs | `4d3a0cfa6a980c5a25c101f1b2a3c98a1cdc0106` | `71768edb6d1f46ebb45e7c187717e966` | `dde3dac4c6a14aff961a9549aa969805` |
| [Portable replay](replay-results.json) · single job | `1ac21685ec9ae676a12de4127eecb07dc6991f2f` | Single submission | `14250e3d6cae4e9b8903e80ab791cdb4` |

All packets were collected. The two measurement runs and both parity runs returned gaps under the original scoring. The 986 implementation tests passed. The review retained 52 unresolved targets in each preparation. A clean software regression means that the recorded discrepancies survived too.

## Collection and future changes

The following commands require the project's scheduler environment. The fetched summaries include the parent packet digests. Check the existing runs before submitting work. The three study definitions are [full register](../../../../rip_queue/studies/world-relational-register.json), [finite histories](../../../../rip_queue/studies/world-relational.json) and [count comparison](../../../../rip_queue/studies/world-count.json). The count study consumes the two saved summaries at its pin. Keep those inputs immutable when reviewing this version.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client fetch a5c6445422b04b789121fd7e503e26e4
python3 -S -m rip_queue.client fetch 3c4482fcf21a410cbf420d6a1e8b7cbf
python3 -S -m rip_queue.client fetch dde3dac4c6a14aff961a9549aa969805
python3 -S -m rip_queue.client fetch 14250e3d6cae4e9b8903e80ab791cdb4
~~~

For a changed law add its regression first. Keep both standard simulator measurement and parity stages and rerun the previous comparisons on the same inputs. Declare the new inventory and scope before crediting any generalization. Keep version-specific evidence and counterexamples.
