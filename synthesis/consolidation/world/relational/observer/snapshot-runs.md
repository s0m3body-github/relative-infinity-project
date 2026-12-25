# Evidence for transient velocity records and physical memory

**Relative Infinity™ · 25 December 2026 · [Review packet](calibration/README.md) · [Snapshot analysis](calibration/snapshot.md) · [Physical recorder](snapshot-physical.md)**

The supplied computational review credits OpenAI ChatGPT. The results and arguments were available before the project checks. Martin Hajduch directs the programme. OpenAI Codex contributed analysis, implementation, the recorder design, simulations and writing. All numerical studies used the shared scheduler. New implementations and refinements provide internal checks. Independent human review is open.

## Public order

| Forecast and public revision | UTC on 25 December | Information available |
|---|---|---|
| [snapshot](snapshot-protocol.md) · [d40a08c](https://github.com/s0m3body-github/relative-infinity-project/commit/d40a08c7f9a043d01c707831f438303df440f779) | [21:54:00](snapshot-push.json) | Supplied answers known, before the project replay and comparator tests |
| [capture](capture-protocol.md) · [d85c8fc](https://github.com/s0m3body-github/relative-infinity-project/commit/d85c8fcfc46d5f6e614e007f00d7aceb828c6d08) | [21:57:22](capture-push.json) | Velocity certificates known, before physical recording |
| [transfer](transfer-protocol.md) · [78c269b](https://github.com/s0m3body-github/relative-infinity-project/commit/78c269b7788e772d12b2eaf0cfc354f4437aef61) | [22:02:04](transfer-push.json) | Failed loading known, before the corrected histories |
| [separation](separation-protocol.md) · [08c69d4](https://github.com/s0m3body-github/relative-infinity-project/commit/08c69d4c7f80c40d99d2ebdb7dab406aa72da2ad) | [22:07:47](separation-push.json) | Positions and ordinary delivery known, before earlier export |

## Mathematical checks

The [supplied script](snapshot_supplied.py) and [project implementation](snapshot.py) agree on the alphabet and survey results. The latter propagates all three Jacobi components at 120 decimal places with outward integer bounds. The [standalone check](calibration/check_snapshot.py) uses 16 setting subdivisions and tests all 496 instrument pairs. Its [log](observer-standalone.json) records the margins. The earlier 70 nominal and 36 manufacturing cases were replayed. Keep the full-history and time-asymptotic proofs separate from these finite checks.

At 10 and 12 the lower gaps within any one characterized bank exceed 0.24847 and 0.20245. For a common decoder without settings, even arbitrarily long histories can agree within error. At 14 and 20, ranks three apart have a separating gap above 0.8088, even with unknown settings. Along with the equal triple, this fixes the snapshot cost at three symbols. For the five device signs the lower gap of 0.20125664 before jitter loses at most 0.00112. The adverse 4 ppm survey permits distance below 0.19374.

## Retuning the regeneration comparator

The [earlier register](regeneration.md) had a comparison period of 13.5. Change only the ten STOP read coefficients to $3\pi/40$ at relative speed $3/2$, the base angle to $\pi/2-9.25\alpha$ and the matched threshold to $P_*=\cos^2(\alpha d_b)$ with $\alpha=\pi/20$ and $d_b=0.25-0.1\cos(10.41074^\circ)$. The matching masses become $8P_*/3$. These changed physical settings are supplied.

For one interrupted lane with correct sign and loss $e\in[0,1]$, a wrong row at Hamming distance $h=1,\ldots,9$ compares $2h\pm e+c_j$ with the lattice of period 20, where $0.15\le c_j\le0.35$. The entire interval $[1.15,19.35]$ remains at least 0.65 from that lattice. The true row compares $e+c_r$, which decreases toward its ideal value during regeneration. This excludes the earlier spurious launches in this preparation.

| Depth at offset 0.10 | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Original wrong answers | 1,389 | 181 | 1,488 | 181 | 181 | 181 | 181 | 8 | 0 |
| New wrong answers | 181 | 181 | 181 | 181 | 181 | 181 | 181 | 8 | 0 |

All 1,084,769 nominal gain and stop comparisons passed the complete-contact reduction. Nineteen local trajectories tested the ten supplies, matched scanner, relay and mechanical output at maximum steps 0.12 and 0.025. Neither level rejected a case. The tightest nominal branch was rank 127 at stop 108, with barrier ratio margin about $2.94\times10^{-9}$ and separation duration 14.272. Side checks use integer angle brackets alongside conservation and delivery at 115 and 130. These 19 integrations cover selected contacts. A full flight of all 353 scanners with the altered mechanism remains untested.

## Failed and corrected histories

The first [capture](observer-capture.json) put the writer at −14 at time −10. It reached the probes at +4, too late. All three full runs returned 00. There were 102 rejected cases despite sampled energy defects below $7\times10^{-13}$. The failed evidence remains unchanged.

The [correction](transfer-protocol.md) restores −4 and tests both port orders. One timing statement in that protocol needs correction. At −6 the writer is at the centre, so only half of the rotation has occurred. The complete contact ends at −5. The code checks the half rotation and full loading at −5, −4 and 0. The full-bank loading discrepancy was at most $5.71\times10^{-12}$.

| Recording condition | Rank 172 | Rank 173 | Rank 174 |
|---|---|---|---|
| Full bank or two selected probes at 10 | 11 | 01 | 00 |
| Opposite port convention | 00 | 10 | 11 |
| Coupling disabled | 11 | 11 | 11 |
| Centre 9 | 11 | 10 | 00 |
| Centre 11 | 11 | 01 | 00 |
| Centre 16 | 01 | 01 | 01 |
| Normal recording, export before pickup | 11 | 11 | 11 |

All 96 two-station sampling, cut and clock corners delivered the required answers. The corrected integrations used maximum steps 0.06 and 0.025. The minimum nominal or corner population margin was 0.005628. The full runs agreed with the two witness velocities within $5.42\times10^{-6}$. At 14 the largest spread across the three histories in any of the 352 velocities was below $2.14\times10^{-9}$. Maximum sampled energy, momentum and action defects were $1.97\times10^{-8}$, $1.14\times10^{-13}$ and $1.25\times10^{-11}$. Aligned reset discrepancies were below $1.8\times10^{-10}$. No refinement was rejected in this bank.

**An adverse phase violates restoration.** With either sign of 0.001 radians the two targets still answered correctly. At +0.001 for rank 173 the probe reset error reached 0.003214, clock drift 0.01562 and final velocity deviation 0.000292. These are disturbed cases, outside the aligned reset guarantee. Passing the answer criterion alone cannot certify reuse.

The [separation check](separation.py) integrates 24 histories with fixed segment edges and a shorter step during the recording window. It changes the clock origin by 19 together with the recording centre, keeping the physical recording time fixed and advancing the swap alone. Read the actual target velocities in `results.*.actual`. The field `word` is the proposed answer. Every velocity matched at both levels, with positive branch margin above 0.02323. The finer maximum discrepancy against the velocity certificates was $2.40\times10^{-10}$ or less. See the [paired differences and physical interpretation](snapshot-physical.md).

## Collection ledger

Research pins below refer to the scheduler repository. Public result files retain source digests and parent identifiers. Counts include dependent reviews on Brain, D1 and D2 in that order. The first and last columns distinguish the scientific packet from the scheduled reduction.

| Study and results | Study ID | Research pin | Jobs | Reduction |
|---|---|---|---|---|
| [snapshot](snapshot.py) · [evidence](observer-snapshot.json) | `6079ec06cbd44a5996aa42f49cb49b24` | `ec69d0f6e6c5e7d15cf0d4411fff5f6fd6f99254` | 12 / 73 / 77 | `432e797b5f7248bb88d75a2351a523c9` |
| [lattice](lattice.py) · [evidence](observer-lattice.json) | `dad7b20efb4641c4b72c6973b5f4c8ba` | `9aa1b938c9d8b352a7f1cd316b23bacfad476777` | 16 / 32 / 30 | `795d54dc53b34a7e8094e0427f32af5d` |
| [capture](capture.py) · [evidence](observer-capture.json) | `b6dbcca131f646c19085ef96f9a9360d` | `f3efe01bbe578ee11f5dc4983613849035b8612a` | 21 / 49 / 53 | `07f4d6e0c8bc46c9aa10d7558fc3f13e` |
| [transfer](transfer.py) · [evidence](observer-transfer.json) | `b6209a64e35a482e88a708a69e5c0842` | `7b4f153d907d32dbd12a636f255935deaa2f2313` | 31 / 47 / 48 | `113c5fa79409499484b2f350f5ac10c6` failed, see recovery below |
| [separation](separation.py) · [evidence](observer-separation.json) | `1f327c93f5164c00b572c52e12d6e99e` | `688170bd3c08535887fed4693e4e24a1977e70f8` | 6 / 12 / 8 | `b25ea58ccc5c45dca5ac01296526d1e7` |

The original transfer reduction indexed JSON time labels as integers. Its first recovery job `ab02a3958fff4985a9d733b3bbe0b623` at `842f4bbdcde2094a8c175596b144fc155937cbab` also failed on a path type. On D1, job `085c05cfaf214843ade741bb32bb9fa6` at `3b042bb8db3ada701d5c36223c1475fc6d6ab334` joined the original 125 receipts after [checking the issued source](transfer_review.py) against the [preserved version](transfer-issued.txt). No recorded trajectories changed. New runs use the corrected string keys.

The [standalone replay](standalone.py) ran on D2 as `8a793a083a0743c38876792c2522a5a5` at `400ea1d9ecfd82b1b6c7e8077152a8a65c3fee58`. The simulator suite ran on Brain as `6a33548a86a64d42abce04126b503d29` at the capture pin. All 1,015 tests passed without skips. The lattice study retained the two 265-case parity registers. Each has 134 joint passes, 34 project gaps where the reference passes, 13 converse cases and 84 joint gaps. The [microwave discrepancies](../reflector/microwave.md) remain open.

## Reproduction

The [paper and supplement](calibration/README.md) have a self-contained Python packet. For the scheduler use the names above prefixed with `observer-`. Collect by study ID and retrieve the repaired reduction separately. For example,

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 1f327c93f5164c00b572c52e12d6e99e --fetch
python3 -S -m rip_queue.client fetch 085c05cfaf214843ade741bb32bb9fa6
python3 -S -m rip_queue.client fetch 8a793a083a0743c38876792c2522a5a5
~~~

For a fresh scheduled transfer use the corrected implementation at the separation pin. Keep the original failed capture and the registered protocols with the replay.
