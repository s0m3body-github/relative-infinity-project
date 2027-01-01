# An index of indeterminacy in a system's own loops

30 December 2026 · [Interpretation it serves](../individual.md) · [Toy study](toy.py) · [Handoff](../../../../repo/continuity/frontier.md#an-index-calibrated-on-known-systems)

**Question.** How much quantum indeterminacy takes part in the computational loops of a system? Hajduch proposes this quantity as an index of consciousness. The physical quantity can be defined and computed. Its link to experience is his premise. Ordinary records cannot test that link, as the [individual study](../individual.md) shows.

## Anchors fixed by the author

Fix known points first. Fit the candidates. Then read what the fit says about systems nobody can vouch for.

**Freezing rule, 31 December 2026.** Anchors go into a dated file before any candidate is scored against them. A later change opens a new fit with a new name. Results keep the name of the fit they were scored against. The current file is [fit-3](anchors-fit-3.json). [Fit-2](anchors-fit-2.json) was closed on 31 December before any candidate was scored under it, when the author named the dimension the index tracks. On 30 December the anchors moved twice while candidates were being scored. Those moves and the studies scored under each set are in the file's history. Everything scored before the freeze is exploratory.

| Anchor in fit-3 | Required value | Source |
|---|---|---|
| Average healthy adult human, awake | 1. Sets the scale and is no maximum. | Author |
| Empty vacuum | 0 | Author |
| Deterministic processor | At most a small tolerance | Author |
| Dreamless sleep and general anaesthesia | Low, below every dreaming value | Author |
| Dream in which the person reports 'myself' | Above 0.5 | Author, 31 December 2026. Presence of a self in the experience is the dimension the index tracks. |
| Dream or sleep experience without a reported self | Not fixed | Read off after the fit |

**Derived before scoring.** Unconsciousness must lie below every dream with a self. That gives a ceiling of 0.5 of waking only with the added premise that some dreams with a self lie just above 0.5. Without it no ceiling follows, as a reviewer pointed out. The published complexity already gives 0.47, so this bound asks nothing new. The fit-2 bound of 0.1 was the only filter that excluded a form before scoring, and it is gone. A dream with a self must exceed 0.5 with the world path and the memory write closed. The exploratory toy reached that only at full core gain. The forms must carry more than half of the waking value on loops inside the brain.

**What can still distinguish the index.** With such dreams above 0.5, the index and the published complexity agree in order on every measurable state. The remaining difference is the size of the gap between dreams with and without a reported self, and between lucid and ordinary dreams. [Graded reports](reports.json)

Higher primates are the only systems the author accepts as known to be conscious. A language model with a quantum sampler, the cerebellum, a macaque and a single cell are read off after the fit.

**Ordered observations.** The published perturbational complexity gives a ladder across the same substrate (Casarotto 2016). Three rows have behavioural ground truth: anaesthesia and dreamless sleep at or below 0.31, minimally conscious patients at a median of 0.40, and wakefulness at 0.53. Two rows rest on a report given after awakening: ketamine 0.43 and REM sleep 0.48. Those two are retrospective estimates like the author's dreaming anchor, from more subjects. Serial awakenings separate moments with and without reported experience inside NREM and inside REM by posterior slow-wave power (Siclari 2017). Within a stage, moments with experience must rank above moments without, and the low anchor for dreamless sleep applies to moments without experience. Two-way communication inside verified REM sleep shows perception of new input, working memory, computation and volitional reply in lucid dreams, with correct answers on 29 occasions across 6 of 36 individuals in four laboratories (Konkoly 2021). That is the only dream evidence that is not retrospective. It requires lucid episodes to rank above ordinary dreaming. It does not grade ordinary dreams. The cerebellum holds most of the brain's neurons and people born without one are conscious. That argument is standard in the integrated information literature (Tononi; Koch and colleagues 2016), which we read in abstract only. [Brain states](calibration.json) · [Lesions](lesions.json) · [Dreaming](dreaming.json)

## What counts, as refined by the author

Indeterminacy alone earns nothing. Count the calculation loops that contain an open outcome, and let a longer loop count for more. The vacuum has very many very short loops and no value. A brain passes open outcomes through long molecular and neural chains and has a large value.

The author accepted anaesthesia and dreamless sleep as calibration points on 30 December 2026. His reading: the drug breaks the loops by ordinary chemistry and biology. The indeterminacy remains and has no feedback value without a loop.

**Published measurements for those points.** The cortical response to a magnetic pulse has complexity 0.55 ± 0.05 awake. It falls to 0.24 ± 0.02 in dreamless sleep and to 0.23 to 0.28 under propofol, xenon and midazolam. Awake, the response travels several centimetres and lasts over 300 ms. Unconscious, it stays local and short. Dreaming sleep (0.48) and ketamine (0.43) stay near the awake range although the person does not respond. Intermediate sedation gives 0.39. A person without a cerebellum, which holds 69 of 86 billion neurons, is conscious. [Values, quotes and sources](calibration.json)

These points constrained the form in fit-1: fall when long-range return is cut at unchanged local noise, stay high in dreaming and under ketamine, give the cerebellum little weight. The second was withdrawn when the author fixed dreaming. The complexity scale has no zero for an unconscious brain, so we use these points as ordered constraints and not as target numbers. The length-weighted study is [loops.py](loops.py).

## Candidates

Count as open only an outcome that no outside system could hold in advance. A stored tape or a seeded generator has none, even when its records are identical. Three factors then enter.

1. **Source.** Open outcomes that change the unit where they occur, per unit and step.
2. **Efficacy.** How far one flipped open outcome spreads after the first step, with everything else fixed.
3. **Return.** The probability that the flip later changes the unit where it arose, through a directed cycle.

A fourth factor asks whether the flip changes a coarse, lasting state. The toy study scores four products: source alone, source times efficacy, source times return, and source times return times lasting coarse change.

## Returns times kept content

A second candidate multiplies the late returns of a reversed open outcome by the bits of a cued pattern the network still holds. Networks mixing stored patterns with random links keep inputs or return open outcomes, and do both only on a [narrow ridge](edge_results.json) where more stored structure tolerates more noise. On a [ridge network](ridge_results.json) the product is zero for a deterministic network, for pure stored patterns, under a seizure drive and at quarter coupling. It is below 0.05 of waking for random links, which the return count alone places at or above waking. A dream, taken as the same network without outside input, reads 0.9 to 1.8 of waking. Half coupling collapses the product at two of three ridge points and leaves it unchanged at the low-noise point. Rank agreement with the tiered states is 0.63 to 0.68 against 0.49 to 0.56 for the return count.

The limits are plain. The [first state design](../../../repo/continuity/frontier.md) pinned the awake network with its input and was discarded. The product [grows weakly with size](capacity_results.json) on a grid too coarse to follow the ridge. A reversed outcome almost never decides which content the network later holds. [Published criticality measurements](criticality.json) support a boundary only loosely and disagree on the direction in which anaesthesia leaves it.

## An open outcome that decides content

The returns above never changed what a network held. Once each unit is [fatigued by its own output](steer.py), a held pattern gives way and the network chooses the next one. At stored share 0.3 and noise 1, reversing one noise sample changes which stored pattern the copy holds 1,023 steps later in 0.08 to 0.13 of trials. The reading is [zero](steer_results.json) without fatigue, without noise, under half and quarter coupling and under a seizure drive. This is the first reading here in which indeterminacy selects among contents the system itself stores. At low noise, half coupling raises it. The points were chosen after seeing the map and the size dependence is under test.

## Growth with size

Inside one network the reading above [does not grow with size](steer_size_results.json), and at fixed parameters it exists only near one size. A rule in which each unit adjusts its input gain from its own flip rate [holds the regime](steer_tune_results.json) from 128 to 2,048 units. When such self-tuned modules are [linked so that each pattern is associated with a different pattern in every other module](linked.py), one reversed outcome changes the pattern held in 0.1 modules of one and in 1.4 to 2.0 modules of sixteen. Without links only the origin module changes. Under half coupling, without noise and under a seizure drive the reading is [zero at every count](linked_results.json). A [repeat on three fresh seeds](linked_check_results.json) met its stated forecast: exponents 0.84 and 0.95 over 4 to 32 linked modules and −0.19 without links. Links that pair like with like grow as fast, so distinct content in the modules is not shown to matter. With gains tuned at each noise level, half coupling [removes the reading at every setting](linked_states_results.json), mild reductions do not lower it, and cutting the links between modules leaves only the origin module. With sixteen modules the reading [does not depend on module size from 128 to 512 units or on link density from a quarter of the pairs upward](linked_shape_results.json); it falls at 64 units, at a tenth of the pairs, and when the modules hold too many patterns to stay near one. [Published counts of linked brain modules](areas.json) are archived for a later placement. By module count alone the fly would rank above the mouse, which stands as an adverse point against counting modules without a measure of what each holds. Storing more patterns in larger modules [does not help](linked_load_results.json): at one pattern per 32 units the modules stop holding a pattern above 512 units. Growth [continues to 128 modules](linked_reach_results.json) and the change is collective: when the origin module changes its pattern about half of all linked modules change with it. Cutting a share of the modules leaves about the matching share of the reading, and nothing when the origin is among those cut.

## Wear and replay

[Sleep across species](sleep.json) does not support a strict need for sleep wherever content is kept: flies, migrating birds, elephants and marine mammals run on very little, some without rebound. In the model, [imprinting held states while awake](wake_results.json) removes the reading within a few hundred steps, gain tuning awake does not prevent it, rest does not restore it, and unlearning of visited states restores up to 0.7 of it only when the wear is light. A [replay test](replay.py) starts one network twice from the same complete state. Under a seeded supply [nothing differs](replay_results.json), in any process on like machines. One clock bit measured on the computing node at the first step changes the held pattern in 0.5 of eight modules; one such bit per step reaches the ceiling set by unrelated noise. A single open seed at the start reaches the same ceiling, so the reading has to be taken as a rate: what later open outcomes still decide once everything open so far is part of the state. A [dose series](replay_rate_results.json) follows a saturating law fixed by the one-bit reading and the ceiling; a seed drawn before the common state gives exactly zero; and with the modules disconnected the saturated reading keeps two thirds of its value while the reach of one bit falls to 0.07. The candidate index is therefore a product: the rate of open bits entering from outside the complete state, times the held content that one bit decides.

The network decides at a fixed tempo and decides more at once as it grows. Half of the held content is replaced within 8 steps at 8 to 64 modules, and one reversed unit decides about 0.41 of the modules at every size. Changes of pattern are not bunched at 8 modules, against the forecast, and become bunched in proportion to size. Because the dose law saturates, the supply of chance events is saturated in every brain unless the reach of one event in tissue is far smaller than in the model. [Study](tempo.py) · [Results](tempo_results.json) · [Published throughput and supply](throughput.json)

Reach alone does not see a loop. With modules wired as a closed ring or as an open line that differs in one link, one reversed unit decides as many modules in the line as in the ring at lag 4,095, against two forecasts. Separate loops of two hold the event at 0.55 to 0.70 modules whatever the size. [Study](loop.py) · [Results](loop_results.json)

Resetting the entry point of the event does see the loop. After the reset a line keeps 0.12 of 4.0 decided modules and a ring keeps all of them, at every ring length from 4 to 64. A line feeding a ring keeps the event in the ring. The second factor of the index is therefore the content that stays decided after the entry point is reset; it is zero for feed-forward wiring. [Study](back.py) · [Results](back_results.json) · [Random wiring, running](graph.py)

## Limits

**What the index adds to the published complexity.** The perturbational complexity index is published, clinically validated and needs no quantum indeterminacy. It satisfies every fit-1 constraint. Replacing open outcomes by a stored tape leaves every record unchanged and sets this index to zero. The two measures can therefore differ in only two places. One is a deterministic simulation of a brain, which scores high on complexity and zero here. No measurement decides that case. It is the premise of the index and not a result. The other is the author's dreaming anchor, which rests on one retrospective report. On every case with outside ground truth, this index has not yet been shown to predict anything the published complexity does not. Since fit-3 the statement is stronger. The published complexity puts dreaming at 0.91 of waking, which satisfies the anchor for a dream with a self. On the anchors as written, no measurable case remains where the two measures must differ. Changing the dreaming dimension from the author's first report to presence of a self cost the one measurable divergence. Where the exploratory forms still differ from the published complexity, in sedation and in a brain that cannot write memories, the index risks the clinically wrong answer. A divergence that counts for the index needs a case where it is right and the published complexity is wrong. We have no candidate. What the index offers beyond that measure is scope: it is defined for any physical system, including ones with no cortex to stimulate, once it agrees with that measure where both exist.

**What carries the measured differences.** The duration-weighted index is close to the fraction of flipped outcomes still returning after 64 steps times the duration-weighted returns of those that do. The product is not exact: returns between steps 5 and 64 that then vanish also count, as a reviewer showed on the self-loop control (no survivors, score 1.74). An outside reader pointed this out and we confirmed it on the archived graded states. The second factor orders the states almost alone. The first ranks sedation above waking at every core gain, by 1.17 to 1.51. Both factors are classical properties of the routing. The noise is fixed and identical in every state. Quantum indeterminacy enters only through the premise that the flipped outcome is open, which no measurement reaches. Every measured difference between states in these studies is produced by classical persistence of a record.

**Stated problems for the duration-weighted form with a memory store.** A waking network that cannot write its store scores 0.31 to 0.56, and people who cannot form memories are conscious. Synapse losses reported in early dementia give 0.14 to 0.29, and such patients are conscious. Fit-3 adds a third: a dream with a self must exceed 0.5 with the store and the world path closed, and the form reaches that only at full core gain. These count against the form, not as caveats. A form must carry most of the waking value on loops inside the brain. The octopus vertical lobe is wired forward with feedback cycles below chance (Bidel 2023), so a loop index must give that learning circuit little weight. That is a prediction the index could get wrong.

**Free gain.** Under fit-2 the dreaming range and the derived bound left core gains of about 0.47 to 0.55, as the same reader computed from our table. Under fit-3 a dream with a self above 0.5 needs a gain near 0.9 or more, and deep anaesthesia stays below 0.5 at every gain tested. Sedation at half coupling rises with gain as well, from 0.06 to 0.41 between gains 0.45 and 0.8, and our tiers place it below a dream. The gain is one free dial constrained from both sides, and the window may be empty. The rank-order study covers gains 0.6 to 1.2.

**Weather.** A chaotic medium such as weather returns its own disturbances and may score above zero. Fit-2 leaves this undecided before scoring. No candidate is selected or rejected on its weather score in this fit, and every candidate must report it. The author's decision, 31 December 2026: set weather aside. It is not the focus. He expects almost 0 and does not fix it.

Under purely unitary dynamics the source term needs a stated rule for what makes an outcome open. Keep that rule symbolic.

## Dreaming against the published complexity

The author's dreaming range of 0.1 to 0.6 only partly agrees with the perturbational complexity index, which gives REM sleep 0.48 against 0.53 awake. The index therefore cannot be a function of that measure alone. REM sleep moved from the high group of ordered constraints to the author's range. Candidates must now separate waking from dreaming with intact cortical loops in both. Two physical differences are open hypotheses: the loop through action, world and sensation is cut in a dream, and loops that close through stored memory over long times are absent. Both count length in duration as well as in steps.

## The supply never sleeps

The author's rule, 30 December 2026: whatever is attributed to quantum indeterminacy, it does not need to sleep. The supply of open outcomes is fixed by the material. Waking, dreaming, sleep, anaesthesia and lesions change only the routing. No candidate may explain a state by changing the noise. Every toy study holds the noise strength fixed.

## Which loops win

The author's question, 30 December 2026: a dream cannot be observed from outside, so is the value set by which neural loops win? Hypothesis to test: the value at a moment is carried by the longest loops then closed, and it varies within one state. Report the distribution over moments as well as the mean. Observable grades of dreaming exist: reports on awakening, eye signals from lucid dreamers, posterior slow-wave power and 40 Hz power. [Archived physiology](dreaming.json)

## Order across known states

The author asked on 31 December 2026 for a higher order and no exact fit, since the reports can be wrong. Candidates are scored by rank agreement with ordered tiers of known states, and reversed pairs stay listed as open items. In the first such study the duration-weighted index agrees with the tiers at 0.71 over twelve states. An evoked-complexity reading of the same network agrees at 0.32. On the ten states with clinical or reported ground truth both agree at about 0.6. The index leads only on a network without noise and on self-loops, which are zero by the author's premise. [Study](ranking.py) · [Results](ranking_results.json)

## Open challenges from outside review, 31 December 2026

**Length weighting has not earned its place.** A plain count of returns after 64 steps orders the ten measurable states exactly as the duration-weighted index does at every gain. The author's thesis that longer loops count more is untested. It needs two systems with equal numbers of returns and different return times.

**The index is not a function of the observable law.** Two units that are each replaced by a fresh random bit, and two units that each take the other's last value through a fresh random mask, have identical transition probabilities. The first scores 0 and the second 65,274. The index depends on how the noise is coupled to the state, which no observation of the states alone reveals. This is the known dependence of damage spreading on the realisation. In the second system one recorded parity bit lets an observer recover the initial state, and in the first it does not. The reviewer proposes three separate quantities: how much indeterminacy enters, how much stays dynamically consequential, and how much the system itself can record and use. The third links this index to the [emerging-self work](../../README.md).

**Identical states in different tiers.** The lucid-dream and paralysed states of the ranking study have identical parameters and sit in different tiers. They must be scored once.

## Other wiring plans

Read off ten caricature wiring plans, the duration-weighted return per open outcome is 0.97 to 1.2 of the modular recurrent plan for a chain, a layer loop and random networks of 64 and 302 units, 0.8 to 0.9 for a lattice, 0.5 to 0.7 for a ring and 0.03 for a forward-only plan. It separates return from no return and little else. A stack whose only noise sits in its last layer, fed back to the first, scores 1.6 to 1.8 per open outcome with about an eighth as many open outcomes. Coarser descriptions leave the ratios unchanged. The low-coupling collapse used for anaesthesia requires noise in most units. With noise in few units it does not occur. [Study](zoo.py) · [Results](zoo_results.json) · [Gain window](window_results.json) · [Randomness across substrates](substrates.json)

## Definitions against systems

Eleven candidate definitions were read off nineteen systems. Three paired-copy definitions (duration-weighted returns, late-return count, mean return time) order the tiered rows at 0.84 and are indistinguishable from each other. Pulse complexity orders the clinical rows at 0.75 and fails on the noiseless row. A record definition, in which a linear reader of the output units guesses one earlier open outcome from a single copy, returned chance in every system and is not yet a usable definition. [Study](matrix.py) · [Results](matrix_results.json) · [Wiring across species](wiring.json) · [Species map](species.py)

## First placement of species

On the current index a nervous system is placed by its recurrent share. Without the loop through body and world the index is 0 below 5% recurrence, 0.5 at 25% and 0.8 from 50%. Worm, adult fly, mouse and macaque read 0.8. The octopus vertical lobe and cerebellar cortex read 0 and depend on the outside loop. The index per open outcome does not separate a worm from a primate. [Placement](placement.json) · [Map](species_results.json)
