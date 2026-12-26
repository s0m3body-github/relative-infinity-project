# Hajduch’s universe — Particle Love

[Follow-up checks](../../repo/publication/evidence/README.md#two-checks-on-the-highlighted-studies) · A second implementation repeats the comparison with 4,194,304 new simulated pairs and refits the six ion comparisons.

*How much independence can two particles retain and still behave as one?*

[![Two dancers in separate pools of light, one in orange and one in turquoise, reaching across a starry space](dancers.png)](Hajduch-Particle-Love.pdf)

[Illustrated PDF](Hajduch-Particle-Love.pdf) · [Methods and sources](methods.md) · [Replay the study](methods.md#reproduction)

**Can two particles dance together simply because they hear the same music?**

Two dancers learn the same two songs. They rehearse together. Then they go to separate rooms, each with a copy of both recordings.

If they agreed yesterday to dance to the first song, we know how they stay in step today.

Now let one dancer choose the song at the last possible moment. How does the other know which one to play?

## What remains after two particles part?

In Hajduch’s universe, physical events happen whether anyone watches or not. An observer gets a record of some of those events. Could two different accounts of what happened give the observer the same answer?

We gave each end of a simulated particle pair the same two randomly chosen directions in three dimensions. Imagine an arrow painted on each detector. If the chosen direction makes an angle of less than 90° with that arrow, the detector records a plus. An angle greater than 90° gives a minus.

In one version, both detectors always use the first direction. They share a history. In another, one detector picks the direction that comes closest to pointing straight along its arrow or straight against it. Both detectors use that choice.

We can turn a dial between the two versions. At zero, the pair always follows the earlier agreement. At one, it always uses the choice made at measurement. Halfway, a coin toss decides which rule applies on each trial. Even at zero, the two detectors have something in common.

## How far can we turn the dial down?

We compared the model with [three series of measurements on trapped ions at NIST](https://arxiv.org/pdf/1612.01618#page=4). The experimenters varied the number of detector settings and counted how often the two answers broke a specified pattern. We used one dial setting for all three series and allowed each series its own contrast calibration.

**For two directions in three dimensions, the best fit to all the readings put the dial at one.** We tried three assumptions about how errors in neighbouring readings might be related. All three favoured the same endpoint. Nearby values have similar costs, even when the overall agreement is poor. The dial sets the probability of using one particular selection rule. [Chained Bell bounds](methods.md#how-much-of-the-behaviour-could-be-local) ask a broader question. How much of the observed pattern could any local explanation reproduce?

![With all 33 readings, the three best fits sit at one. With only 12 short-chain readings, two sit at one and one at 0.9875.](fits.svg)

*Only the last tenth of the dial is shown. Each line marks settings close to the best fit under one error assumption. With the strongest error correlation the overall fit is poor. [See the six comparisons](methods.md#what-the-dial-means).*

We also used only the shorter chains for calibration. With independent errors, our predictions for the longer chains matched those of the standard quantum calculation. Both accounts inherit a difficulty. In one series, the readings at 11 and 14 settings demand incompatible contrasts if we insist on staying within twice each plotted error. We kept both readings.

## What the observer misses

We replayed the same 2,097,152 simulated pairs with the detector axes 45° apart. First we let one end choose the direction. Then we let the other choose.

The average correlations were **0.7078** and **0.7077**. The paired difference was smaller than its simulation uncertainty. Yet **28.56% of the pairs changed at least one recorded answer**. The estimated standard error is **0.031 percentage points**. A [fresh run with 40 million pairs](methods.md#the-paired-replay) gave **28.543%** with a standard error of **0.007 percentage points**.

![With A choosing, the illustrated pair gives two plus signs. With B choosing, it gives two minus signs. Each contributes plus one to the mean product.](replay.svg)

*The bright arrow marks the selected direction. In this example the first candidate points along A and the second points directly opposite B. Two pluses and two minuses give the same product. The numbers below the example summarize the whole simulation.*

That comparison is possible because we can replay the hidden inputs in a computer. Each actual pair of particles leaves us only one set of answers. Swapping the chooser changes a rule of the simulation. It says nothing about which detector acts first in nature.

## Who picks the song?

The [choice method of Degorre, Laplante and Roland](https://arxiv.org/pdf/quant-ph/0507120#page=5) gives us a way to simulate the quantum correlation. One bit is enough to tell the second detector which direction won. The NIST ions were measured sequentially. In a separate [Delft experiment](https://arxiv.org/pdf/1508.05949#page=3), the timing and separation leave too little time for an ordinary signal carrying that choice to reach the other detector.

That is where the question for Hajduch’s universe begins.

*The dancers already know both songs. What, if anything, lets them share a choice they hadn’t made when they parted?*

[Study design and assumptions](methods.md) · [33 ion readings](tan-figure3.csv) · [Archived fits](results.json) · [Updated errors](pair-errors.json) · [Fixed-law comparison](methods.md#one-fixed-law-on-the-longer-chains) · [Project home](../../README.md)
