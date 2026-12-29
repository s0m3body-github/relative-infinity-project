# When is the original worth keeping alive?

[Emerging self](../README.md) · [One lifetime](../lifetime/README.md) · [How it learns](math.md) · [Calibration](learning.md) · [Who delivers](delivery.md) · [Evidence and reproduction](runs.md) · [Assumptions](inventory.json)

A controller has one job. Deliver a correct answer about its wiring, either personally or through a successor. A correct answer earns one point. Survival earns nothing. Before acquiring evidence it chooses who will deliver. A successor takes over after the original stops operating. The transfer carries a classical answer. The experiment assumes no duplication of an [experiencing subject](../aspect/individual.md).

**A reason to protect the original can appear and disappear with the same objective.** It depends on the reserves at birth, who must pay for learning, and whether the record can travel. All calculations here use a finite classical model.

## Three different switches

The task asks for the original wiring with probability $7/8$, otherwise an independent fair bit. A copy passes the actual record with probability b and substitutes a fair bit otherwise. The raw fraction of matching bits is $(1+b)/2$. The successor reaches the task for certain.

| Experiment | Lower b | Higher b | Tie |
|---|---|---|---:|
| Test compulsory at (3,8), original arrives with probability 3/4 after first survival | Original delivers | Transfer the record | 83/196 |
| Test optional, same conditions | Skip test, send an uninformed successor | Test and send | 48/49 |
| Test optional at (5,8), original needs one further reserve round | Pay to keep the original functioning | Transfer the record | 166/343 |

The first result reproduces the contributed forecast. The second exposes the importance of paying for knowledge. The third replaces a fixed arrival probability with actions inside the same [reserve dynamics](../lifetime/math.md). With this change, the original still loses at (3,8). Two additional starting energy units let it earn $307/512$ per birth at (5,8), beating every successor strategy below the third threshold. [Derivations and comparison across all 64 starts](delivery.md)

**What it protects is visible in a conflict.** Lock the answer before the last round. On returns with energy four and no movement, spending two units to steer the next pulse lowers survival from $7/8$ to $121/144$. Yet it raises correct delivery from $847/1152$ to $1801/2304$. Steering uses the locked estimate, so bodies carrying the right answer are more likely to make it. Scrambling just the actuator's copy hurts performance even though the recorded answer never changes.

The first check wrongly expected identical scores under the two wirings. We preserved that [failed prediction](issued/carry.json). The same mean concealed scores of 1263 and 1193 over 2048. A single change of command, using an already available report to orient the answer, gives 1228 over 2048 for **each** wiring. It requires no outside random seed.

## How did the individual know?

- **Causal history.** A device that keeps its initial bit and a device that writes one have identical joint laws on the declared records. Disturb only the signal entering the write after command. The first retains $15/16$ identification among survivors. The second falls to $1/2$. Both survive at $1/2$. [Exact distinction](math.md)
- **Uncertain future.** An independent deadline with non-increasing arrival masses cannot justify testing first for survival alone at (3,8). Ask for a wiring-dependent answer at an unknown one of two returns and one fresh movement bit can change the best initial action. At relevance $7/8$, testing with that bit, skipping, and testing without it score 115229, 114992 and 114914 over 262144. The randomized writer in the first experiment ties the last strategy. Which bit is written matters.
- **Calibration during life.** One pair of reference tasks can change the diagnostic choice. By contrast a learner facing a perfect or useless copy channel can need six successive matches before buying knowledge is worthwhile. The learned policy loses at every intermediate copy rate we withheld. [Costs and adverse transfers](learning.md)

## Interpretation and next test

Hajduch asks which physical structures must persist for the same individual to continue acting. Here its body can stop while an external purpose survives. The criterion, successor, inference machinery and access to a protected bit are supplied. A random tape prepared in advance can reproduce these histories. There is no test here of subjective continuity, native indeterminacy, a preference for existence or the origin of goals.

Three useful comparisons are [Turner et al. on option preservation in decision processes](https://proceedings.neurips.cc/paper_files/paper/2021/hash/c26820b8a4c1b3c2aa868d6d57e14a79-Abstract.html), [Valentin, Dickinson and O'Doherty on outcome devaluation](https://pmc.ncbi.nlm.nih.gov/articles/PMC6672546/) and [Frangakis and Rubin on comparing groups selected after an intervention](https://pmc.ncbi.nlm.nih.gov/articles/PMC4137767/). The present calculation uses its own explicit objective, resource costs and paired histories. It makes no biological or priority claim.

The [next experiment](../continuity/README.md) gives the successor its own vulnerable body. It tests a shared initial energy allocation and a common deadline. A [third final strategy](../continuity/replacement.md) improves both outcomes over waiting on the first-miss branch and sharpens the tradeoff between survival and correct delivery.
