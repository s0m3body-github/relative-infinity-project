# Connection cost on Brain, D1 and D2

21 December 2026 · [Completed results](results.md) · [Protocol](README.md) · [Initial dependencies](initial-parents.json) · [Recovered dependencies](parents.json) · [Scheduler snapshot](node-status.csv) · [Archive and input conventions](../README.md#inputs)

## Completed review

The original 626 jobs include 623 completed entries, one failed reduction and two dependent comparisons that could not start. All underlying workers finished. The 470-entry study has 358 completed on Brain, 78 on D1 and 32 on D2. The 151-entry study has 144 on Brain and seven on D1. The [assignment record](node-status.csv) includes the five original supporting jobs and seven review entries. The scheduler sometimes retains an earlier test verdict after a later step fails. Check the final status, verified receipts and content.

The original reducer on Brain required exact equality of floating-point results from two equivalent conversions of the slot duration. The [new check](batch.py) compares every reported numerical field to 1e-12 absolute tolerance while preserving discrete decisions. On the [324 archived packets](retention.json) nine pairs differed numerically, with a maximum of 1.1102230246251565e-16 at the lower end of a survival interval. No decision changed. All runs used the original physics inputs. The measurement thresholds and experimental widths are unchanged.

| Successful review entry | Job | Revision prefix | Node |
|---|---|---|---|
| Regression checks, 7 passed | `6b3f761e36c64f1ca130a83011ff4b61` | `68dbb603db36` | D2 |
| Replacement retention panel | `ebc55eaea6f34409890cc1b03cb11bb1` | `68dbb603db36` | Brain |
| All three [pinned panels](panels.json) | `e905796872fb4ecfad5eafb5ffcb944e` | `6f0818f7e25c` | Brain |
| Seven detector checks and [joint results](joint.json) | `b8e92537d2bd4811972ed7b2c5ae6840` | `80e94280b325` | Brain |
| Three source checks and [25 diagnostic combinations](sources.json) | `888e4073b77a417bbc15bec5131faf34` | `2acbdca2c6bb` | Brain |

Two intermediate join attempts stopped at validation. `a5a70c75c92643de89a156317c194ac5` encountered a null prerequisite list on an independent test and `b2ac71f5b3e2473ab1a9d62c3522f945` compared a NumPy scalar type with the same value deserialized from JSON. The corrected manifest omits the optional field and the regression suite round-trips the live detector record. Preserve the failed rows for provenance. No science runs need repeating.

The [verified envelope digests](receipts.json) accompany the data fields from the fetched packets. The [detector grid](direction.json), [joint probe panel](records.json), [cadence panel](cadence.json) and [length sensitivity](length.json) are original completed controls. The additional 15 ns table and date list come from the same [Hermans et al. archive](https://doi.org/10.4121/16645969.v1), CC0. Strip instrument comments from the data and retain distinct YYYYMMDD dates from the file references in those comments separately. File dates give acquisition coverage only. No raw author paths are retained.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client fetch ebc55eaea6f34409890cc1b03cb11bb1
python3 -S -m rip_queue.client fetch e905796872fb4ecfad5eafb5ffcb944e
python3 -S -m rip_queue.client fetch b8e92537d2bd4811972ed7b2c5ae6840
python3 -S -m rip_queue.client fetch 888e4073b77a417bbc15bec5131faf34
~~~

The original study page still shows two failed entries. The replacements above are separate scheduler jobs. Both preparations retain 131 joint passes, 83 joint gaps, 33 reference-only and 13 candidate-only in 260 cases. All 968 simulator tests passed on the pinned base before the analysis repairs. The new receiver comparison is separate from those scores.

## Original submission

The two studies contain 621 entries including their analysis jobs. Five additional checks and reductions bring the total to 626. The controller prepared inputs and archived the returned evidence. All computation uses the shared scheduler. Closing the controller leaves the queue and analysis dependencies intact.

| Work | ID | Pinned private revision |
| --- | --- | --- |
| [Memory, cadence and joint records](https://scheduler.invalid/?study=2f44be13f1064776a1474b941298bcac#studies) · 470 | `2f44be13f1064776a1474b941298bcac` | `c37defaa5de075bd1d161e9ef0ee76831df5c0d9` |
| [Directional error and selection](https://scheduler.invalid/?study=167084553c0b45c7b0c1b46a22fc37aa#studies) · 151 | `167084553c0b45c7b0c1b46a22fc37aa` | `237c43ea6ac2e35ec4818d3f5f5e8737e62adeff` |
| Phase limits, five original checks | `27f243b6275441e4a57f6f3df9747b3a` | `4d4fd49ed711faccd630e2f55ed0aac77a162bbc` |
| Six memory and probe checks | `e14c8f5bf9254cd9889500bfc740ce69` | `300dbbf8b2b6a79555800a168263a0bb91bd2404` |
| Five calibrated detector checks | `19027beee205473a9e6497b1345ef31c` | `726831697aee67907c5785115f94ee2640941a37` |
| Combined receiver comparison and time-history tests | `9f2b4c209d3e4413a6c2a9268de8c4fb` | `c37be81f7ed14dad3ec098ffcff139baf595baa6` |
| Positive length sensitivity | `34550770c67c479abfcab503f30ead38` | `a552ea6e86886d4e4f767ce46e652a72db91a5a8` |

The first three checks completed successfully. D2 returned the phase limits and pilot `2c9ae622155a4df7b2777ca925ca36b8`. Brain and both satellites have returned memory results. See [the first packets](early.json). The 241-point primary is D2's `3494ff8d66c94482aa110f9fe5b34ccd`. The length check depends on that packet. The frozen detector check passes the common-circuit equality at the original settings. The scheduler snapshot is a partial assignment record. Unassigned jobs remain in the common queue while the optical calculations occupy the machines.

D1 returned [the 16 cadence comparisons](cadence.json) in job `7d1de8d1c67e4e6aaa962c29ad22aa71`. Brain's `fc6a951f8dbc4f739806580d3d37a13d` passed all 968 simulator tests. The ideal measurement replay `b3fe9fc2b34c43be900247607af8d5af` scored 8,926 observations across 260 cases with 131 joint passes, 83 joint gaps, 33 reference-only passes and 13 candidate-only passes. The priority replay `56a13404f559481fa4533d2a48ec062e` reports 55 open targets. These replays check the existing parallel research programme. The new connection hypotheses are evaluated separately.

## Original study IDs and collection history

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 2f44be13f1064776a1474b941298bcac
python3 -S -m rip_queue.client studies 167084553c0b45c7b0c1b46a22fc37aa
python3 -S -m rip_queue.client status 9f2b4c209d3e4413a6c2a9268de8c4fb
python3 -S -m rip_queue.client status 34550770c67c479abfcab503f30ead38
~~~

Use the replacement retention, comparison and joint IDs above. The other completed panels remain valid.

~~~sh
python3 -S -m rip_queue.client fetch 7d1de8d1c67e4e6aaa962c29ad22aa71
python3 -S -m rip_queue.client fetch 60ce5ed54918470c955efb2b467f3d88
python3 -S -m rip_queue.client fetch 26d11e4119af46f29df369f252b596f8
python3 -S -m rip_queue.client fetch 34550770c67c479abfcab503f30ead38
~~~

Read the evidence under `build/brain-compute/results`, in `files` under `panel.json`, `comparison.json` or `length.json`, then `data`. Inspect grid drift, centre misses and band misses separately. The final comparison also verifies the simulator suite and the priority and measurement replays in both preparations. Keep the 260-case baseline distinct from the 261-case publication. Check the older optical reduction `f635319511424fa3897e559f7177b51d` independently. No optical jobs were interrupted.
