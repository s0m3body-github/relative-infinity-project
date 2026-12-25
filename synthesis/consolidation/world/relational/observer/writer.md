# What changes when prediction begins before the first write?

**Relative Infinity™ · 25 December 2026 · [Proofs](writer-math.md) · [Evidence and reproduction](writer-runs.md) · [Predictive states in the simulator](../../../../../simulator/predictive-states.md)**

**The same mechanical target can require three predictive states, arbitrarily many, or information absent from the input altogether.** The deciding questions are when the predictor starts, which operations are permitted and how it learns the strength of a write.

A writer crosses a stationary memory and rotates a pair of modes. A blank takes that memory away. Its encounter with another body leaves a displacement. Two probes use the displacement to transfer energy. The last collision either launches a target or lets the collector pass. The [previous apparatus](isolation.md) supplies all of these interactions.

The old [three-state predictor](finite-reader.md) starts after preparation. It knows the initial class and predicts arbitrary permitted reads and clears. Here the predictor begins with a known blank, hears one W per writer, then receives one request for the final launch bit. It has no free clock, label, count or advance notice of when the train stops. The physical apparatus sees only its local contacts. These are different prediction tasks.

## What a writing operation costs

At unit speed the compact contact has integrated profile one. For a real register the imaginary coherence vanishes, so the writer produces no mechanical impulse and its polarization is preserved. Its population difference $w$ rotates the real register by $\pi w/9$. With unit action and polarization $\gamma$, $w=\cos(2\gamma)$. After $n$ identical writes the storage angle is $20nw$ degrees modulo 360. At fixed gain prepare every writer identically. Longer trains require more space, time and carriers.

Use the stationary reference at 4°, matched phases, an empty auxiliary, exact alignment and probe speeds of magnitude $1/3$. The answer is one if the outgoing target speed exceeds $1/4$. The two ordinary outcomes are $1/3$ and zero. Exactly at the barrier maximum the limiting speed is $1/6$ and the strict test gives zero. No finite waiting-time guarantee is implied at that boundary.

| Fixed writing strength | Minimum states for arbitrary finite stop | Retained bits | Residue pairs separated in the numerical check |
|---|---:|---:|---:|
| 0 | 1 | 0 | 0 |
| 1 | 18 | 5 | 153 |
| 1/2 | 36 | 6 | 630 |
| 1/4 | 72 | 7 | 2,556 |
| 1/5 | 90 | 7 | 4,005 |
| 1/8 | 144 | 8 | 10,296 |
| 1/16 | 288 | 9 | 41,328 |

More generally, **if $w/18$ has reduced denominator $q$, exactly $q$ states are necessary and sufficient**. Position on a finite orbit supplies the upper bound. Any smaller period would put a nontrivial group of evenly spaced orientations into the zero-write launch class. At least one of them must put the collector ahead of the source and prevent launch. The [recorded continuations](observer-writer.json) give an explicit way to separate each pair of residues. Several residues can launch now and still require different predictions after later writes.

## A fixed irrational writer

Set $\gamma=22.5^\circ$, so $w=1/\sqrt2$. Each finite deadline admits a finite table. **No fixed finite table works for every deadline.** Every eventually periodic predictor revisits a state along an arithmetic progression. The corresponding physical orientations visit both an open launch region and an open no-launch region.

The [angular calculation](writer-math.md) goes further. The number of states grows as $\Theta(H)$ with the largest allowed stop $H$. Fixed-length state storage grows as $\log_2 H+O(1)$. Long plateaus are compatible with this growth.

| Maximum writes $H$ | Minimum states | Bits | States before loop | Loop length |
|---:|---:|---:|---:|---:|
| 16 | 3 | 2 | 2 | 1 |
| 32 | 26 | 5 | 1 | 25 |
| 64 | 26 | 5 | 1 | 25 |
| 128 | 77 | 7 | 26 | 51 |
| 256 | 77 | 7 | 26 | 51 |
| 512 | 280 | 9 | 0 | 280 |
| 1,024 | 280 | 9 | 0 | 280 |
| 2,048 | 1,757 | 11 | 1,146 | 611 |
| 4,096 | 3,184 | 12 | 1,453 | 1,731 |
| 8,192 | 3,184 | 12 | 1,453 | 1,731 |

The last table needs only to work through stop 8,192. Extending its loop indefinitely would eventually make it wrong. At stop 1,756 the collector action came within about $2.985\times10^{-6}$ of threshold. [Outward bounds](observer-writer-bounds.json) resolved that sign and every other tested sign. No finite experiment can establish exact irrationality or unlimited preparation accuracy.

## An unknown gain can defeat unlimited storage

At 108 nominal writes compare unit-action carriers at $w=1$ and $w=107/108$. The latter are tilted slightly, with identical total energy, momentum and arrival paths. The two trains rotate the register by six whole turns and by one full write less, respectively. A predictor hearing only W receives identical inputs. Opposing required answers make a guarantee impossible even if the full stream is stored.

| Train of 108 | First writer probe | Accumulated action | Collector action | Slow target |
|---|---|---:|---:|---|
| All 1 | Moves | 108 | 0.059442 | Moves |
| All 107/108 | Stays | 107 | 0.006996 | Stays |
| First 1, remaining 106/107 | Moves | 107 | 0.006996 | Stays |

One bit is necessary and sufficient for **the two constant alternatives**. The first contact rotates a probe by $\pi w/6$. A moving mass encounters its barrier at a speed chosen for the midpoint $215/216$. The probe moves for the higher gain. A disconnected probe stays still even on the unit train. The last row shows why the first contact alone cannot correct later drift.

### The first ambiguity already occurs at 36

Allow a constant unknown $w\in[0.99,1.01]$. This broader preparation permits action above one. At any given stop, the same interval of accumulated angles is accessible under separate per-writer errors. The joint set of responses across stops can differ.

All gains give the same answer at every stop through 35. At 36 writes the unit train launches, whereas $w=0.99$ leaves the target still. The latter case has displacement about 0.397275 and collector action about 0.0390224, below $1/24$. In the [continuum check](observer-writer-bounds.json), stops 36, 37, 54, 55, 71, 72, 73, 89, 90, 91, 107 and 108 allow opposite answers. Ambiguity at one stop defeats a guarantee through that deadline even though many later individual stops are predictable.

### How much calibration buys the entire horizon?

Supply one message about a constant gain **before the stopping count is known**. Two gains may share that message precisely when all allowed stops give the same response string. Now build a single predictor covering all such messages. Initialization is the only time the predictor gets the message. Thereafter every retained distinction counts.

| Horizon | Different messages | Bits to convey one message | Minimum online states | State bits | Direct packed table, bits |
|---:|---:|---:|---:|---:|---:|
| 35 | 1 | 0 | 18 | 5 | 113 |
| 36 | 2 | 1 | 38 | 6 | 278 |
| 54 | 4 | 2 | 93 | 7 | 772 |
| 108 | **15** | **4** | **400** | **9** | **4,135** |

The 400-state result includes the remembered effect of calibration. Adding four more persistent bits would double-count the message. The table size describes one implementation. The [minimum proof and compiler](../../../../../simulator/predictive-states.md) compare future demands through their common deadlines. A separate [check](observer-writer-check.json) gives 79,800 incompatible pairs among 400 required suffixes.

## Where the prediction resides physically

We tested two ways of providing access.

**A second physical register.** The same writers pass an upstream register 200 units before reaching the downstream register. Both have real modes with zero imaginary coherence during writing. Each has its own blank, reference, probes and target. On the 108-write schedule the upstream decision is stable at time 616. Downstream export first touches at 663. No time, expected action or stop label enters the dynamics. The upstream apparatus follows the actual accumulated action, even in the drift case. Disconnecting its writer contacts on the low-gain train produces a false launch. The apparatus implements the rotation transitions with continuous modes. It has richer inputs than a machine hearing W alone.

**Mechanical calibration followed by external inference.** Fourteen stationary probes sample a single writer. Each encounters a mass at a different calibrated velocity. The number of moving probes supplies a class index. For one interior representative of each of the 15 regions, both solvers recovered the intended index. With the writer contacts disconnected on the highest representative the bank returned the lowest class and the resulting predictor missed ten stops. The [velocity records and transition table](observer-writer-code.json) were frozen before the [separate terminal replay](observer-writer-check.json). All **1,635** combinations of 15 gains and 109 stops agreed with that replay.

The ideal gain partition covers a continuum. The physical bank tested 15 points, uses approximate cut settings and requires time for separation. Any positive bounded gain error admits inputs arbitrarily close to opposite sides of a true cut. The class theorem gives no uniform noisy acquisition guarantee there. The 9-bit machine runs externally. The six-body replays use exact-contact writer updates followed by joint terminal dynamics. The calibration bank and these replays are separate experiments. No autonomous conversion of the bank into nine digital storage bits is claimed.

[Transfers to Hidden Phase, Extended Clocks and relativistic scattering](writer-transfer.md) · [Microwave calibration comparison](writer-transfer.md#microwaves) · [Full accounting](writer-inventory.json)

Martin Hajduch proposed the preparation-inclusive task, the dyadic and irrational cases, the 108-write counterexample and the resource distinction. OpenAI Codex contributed the extensions, implementation and internal checks. These are classical model results for review. Independent verification, physical tolerances for long trains and experimental confirmation remain open.
