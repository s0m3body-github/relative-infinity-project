# The Vanishing Signal

*What must an observer remember when the evidence disappears?*

[![A wave of light passes in front of distant galaxies. Fine lines trace a woman's profile on the right.](cover.png)](The-Vanishing-Signal.pdf)

**Relative Infinity™** · 31 December 2026 · [Illustrated PDF](The-Vanishing-Signal.pdf) · [Try it offline](https://github.com/s0m3body-github/relative-infinity-project/releases/download/v2026.12.31/Keep-the-Signal.html) · [Evidence and code](record.md) · [All downloads](https://github.com/s0m3body-github/relative-infinity-project/releases/tag/v2026.12.31)

You get one photograph of a panel of 352 speedometers. Behind the panel, 352 collisions begin at the same instant. Somewhere in those moving needles is the setting of a machine. You will need it later to predict which of two targets should move.

Would you take the picture while the needles are swinging, or wait for them to settle?

**Take it while they are moving.** On the instrument we studied, a picture at time 10 distinguishes every one of 353 settings, even with a little error in every dial. At time 14, three settings give exactly the same picture. One calls for both targets to move. Another calls for the second alone. The third calls for neither.

[**Try the blind prediction**](https://github.com/s0m3body-github/relative-infinity-project/releases/download/v2026.12.31/Keep-the-Signal.html) · Download the single HTML file and open it in a browser. Move the clock to 14. Make a prediction, then play again with the earlier reading saved. The two dials on screen are enough for the three trials in the game.

## Watch the middle trial

Each station in this classical model has a moving driver and a resting probe of equal mass. A single pass of a writer prepares all the stations with the same sample of the machine's setting, its *gain*. Each station has its own threshold. The driver can pass through the encounter and leave the probe at rest, or bounce back relative to the probe and hand over its velocity.

Near the threshold, the encounter can take a long time. Even two probes that end up moving at the same speed can get there at different times.

![At probe 173 the three velocities climb to the same value. At probe 174 the three fall to zero. The readings are distinct at time 10 and coincide by 14.](velocities.svg)

Follow **B**, the blue diamond, across the two plots. At time 10 it is already close to C on the left and close to A on the right. To distinguish it from both neighbours, look at the two probes together.

| Trial | Gain | Probe 173 at 10 | Probe 174 at 10 | Probe 173 at 14 | Probe 174 at 14 |
|:--|--:|--:|--:|--:|--:|
| A | 972/973 | 0.413531 | 0.000000 | 0.815739 | 0.000000 |
| B | 990/991 | 0.767018 | 0.052749 | 0.815739 | 0.000000 |
| C | 1008/1009 | 0.815739 | 0.390894 | 0.815739 | 0.000000 |

Give every velocity reading an independent error of up to 0.1 in either direction. A gap larger than 0.2 keeps two readings apart even if both errors work against us. At 10, probe 173 separates A from B. Probe 174 separates B from C. The [full calculation](../../../synthesis/consolidation/world/relational/observer/calibration/snapshot.md) allows the sample itself to vary and checks every neighbouring pair in the catalogue. At 12 the smallest guaranteed gap on this instrument still exceeds 0.20245.

By 14 all three trials have finished **every** encounter on the same side of each station's threshold. The exit rule fixes the final velocity. That is why the equality holds across all 352 dials, down to the last digit, even with perfect instruments.

## What a second photograph would show

Now point the camera at the track.

![At time 14 the positions of probe 173 in A, B and C are 5.75968, 7.17767 and 7.38894. Probe 174 is at 3.02771, 3.25021 and 4.31111.](positions.svg)

Look at probe 174. It is at rest in all three trials. In C it has travelled more than a unit farther than in A. The area under its velocity curve up to time 14 is larger. A ruler could tell these histories apart.

Our observer was given a panel of velocity readings. A ruler changes the experiment. So does a camera with room for an earlier photograph.

## Why remembering one bit falls short

Imagine a small pointer inside the machine. Every time we press **WRITE**, it turns through an angle set by the gain. At **STOP**, a narrow arc on the dial decides whether to launch a target. A tiny difference in the turn per press can matter after a thousand presses.

We chose two questions. Would the target launch if we stopped after 1,262 writes? What if we stopped after 1,280 instead? These are two possible stopping points for the same preparation. The number of writes and the time on the collision clock are separate quantities.

| Trial | Stop at 1,262 | Stop at 1,280 | Answer to keep available |
|:--|:--|:--|:--|
| A | Move | Move | **11** |
| B | Stay | Move | **01** |
| C | Stay | Stay | **00** |

At 14 the panel is identical in A, B and C. A memory with two states has to put two trials in the same state. Ask the question on which those two trials disagree. The observer sees the same panel, recalls the same memory and hears the same question. One answer must be wrong.

**Three distinguishable memory states suffice, even for the full catalogue.** At 10, find the setting's rank in the ordered list. Save just the remainder after division by three. For A, B and C, the ranks 172, 173 and 174 give the marks 1, 2 and 0. At 14 any two ranks with the same remainder are at least three places apart. Somewhere on the panel their readings still differ by more than 0.8. The late photograph and that one remainder identify the setting together.

Three possible marks take two fixed-length bits. This is the cost of bridging the gap between photographs. A machine that must also track every subsequent write and answer at any stop up to 3,072 has a [much larger memory problem](record.md#which-memory-are-we-counting).

## Can a piece of the machine remember?

So far we have given the observer a photograph and let it reason. In the [second experiment](../../../synthesis/consolidation/world/relational/observer/snapshot-physical.md), we gave two probes a way to leave a mark and sent a courier to collect it. The courier is another moving body in the simulation. It has no access to the trial name.

![Two local records form around time 10. Early export at 14 to 16 precedes collection. Ordinary export at 33 to 35 follows collection. Targets are read at 56 and 64.](timing.svg)

Each probe records whether its average velocity during a short interval around 10 is below a fixed cut. A low reading calls for the corresponding target to move. The courier arrives after 16, by which time the velocity clue has vanished. It can still collect the two marks, carry them down the track and change how two targets respond to approaching drivers.

Then we changed just the timing of two local exchanges. Each exchange moves the recorded state into a spare carrier and puts a fresh state in its place. The fresh states both signal “move”. What happens if the records leave **before** the courier arrives?

![After pickup the targets give 11, 01 and 00 for trials A, B and C. With export before pickup every trial gives 11.](targets.svg)

The courier delivers the same instruction three times. Trial A still succeeds. B and C fail. The old marks travel away intact, beyond this courier's reach. The probe positions still differ across the trials. Within each trial, switching the exchange time changed the checked positions by less than 0.00000000102 model units in the finer simulation.

There is a useful distinction here. A record can still exist in the world and already be unavailable to the body that needs it.

## Where the apparatus failed

Our first writer arrived after the collisions had begun. Neither target moved in any of the three full trials. Moving the writer closer let it finish preparing the probes before contact. In another test we changed a starting phase by just 0.001 radians. The targets gave the right answers, yet the probes failed to return to their ready states. A machine that works once can still fail the test for reuse.

The [evidence ledger](record.md) keeps both failures alongside the corrected runs. The 711 moving bodies in the full simulation answer two questions for three histories. Building a physical decoder for the entire catalogue is a larger task. The result here concerns one classical model, its specified sensors and its permitted contacts. The experiment has yet to be built in a laboratory.

The positions still distinguish the three histories. Neither experiment shows that information has disappeared from the complete physical state.

In [Extended Clocks](../../../cosmology/emergent/extended-clocks/README.md) we asked what two clocks could agree on while their motion differed. Here the clock tells us *when* to look. What can we predict if the evidence reaches us only after the needles settle?

**It depends on what else we let the observer touch, and what it kept.**

---

[**Read the evidence and reproduce the figures**](record.md) · [Mathematical paper](../../../synthesis/consolidation/world/relational/observer/calibration/waiting.pdf) · [Supplement](../../../synthesis/consolidation/world/relational/observer/calibration/snapshot.pdf) · [Questions for independent review](../../../synthesis/consolidation/world/relational/observer/calibration/review.md) · [Project home](../../../README.md)

### How we worked with AI

Martin Hajduch founded Relative Infinity, set the research objectives, manufacturing challenge and resource comparisons, and directed the cover design. The supplied technical note and Python check credit OpenAI ChatGPT. Their answers were available before the project replay. OpenAI Codex contributed mathematical development, apparatus design, software, simulations, analysis, illustrations, writing and typesetting. The cover was created with OpenAI image generation under Hajduch’s direction. The [review record](../../../synthesis/consolidation/world/relational/observer/snapshot-runs.md) distinguishes supplied results, project checks and subsequent tests. Independent specialist review remains open.
