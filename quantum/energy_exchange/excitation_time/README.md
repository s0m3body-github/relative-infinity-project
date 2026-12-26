# Hajduch’s universe · Where does the minus sign come from?

**If a clock counts physical changes, how can an experiment measure a negative time?**

[Three-page note (PDF)](Hajduch-forward-change.pdf) · [Methods and reproduction](methods.md) · [Signed results](results.json) · [Project overview](../../../README.md)

![An amber light pulse and a turquoise probe meet in a cloud of rubidium atoms. Light leaving the cloud reaches receivers on opposite sides.](rubidium.png)

*An amber pulse enters from the left. A steady turquoise probe passes through the same atoms from the right. One detector records whether the signal gets through. The other tracks the phase of the probe. The colours and scale are illustrative.*

In a [2026 experiment by Daniela Angulo and colleagues](https://journals.aps.org/prl/abstract/10.1103/gjfq-k9dv), the answer for one pulse was **−0.82 ± 0.31** times the average excitation time measured without selecting a detector outcome. What, if anything, ran backwards?

Hajduch proposes that physical changes happen whether anyone watches or not. A clock is a physical system too. It lets us compare one sequence of changes with another. To put that idea to work, we have to explain both what happens in the cloud and what the instruments record.

## The objective model

In our model the incoming light exchanges energy with one small region after another. Each region can hold an excitation and emit light again. The emitted wave retains a phase, so the influence of an earlier exchange can persist in the physical state of the region. The simulation advances one step at a time. It never uses a future detector click to decide what an atom does.

At every step, the amount of excitation stored in each region is zero or positive. Simply averaging those amounts over any collection of runs could never produce the minus sign.

## The observation model

The researchers compared the probe’s phase on trials with a transmitted signal click and trials without one. Integrating the difference and applying the calibration gives a **weak value** of excitation time. Dividing by the average excitation time across all trials gives the ratio reported here.

Light that passes directly through the cloud and light that the atoms emit into the same outgoing beam can partly cancel. Imagine two arrows representing those waves. One points right by two units, the other left by one. Their sum points right by one. Turn the leftward arrow slightly counterclockwise. Its tip moves down, so the sum turns clockwise.

![Two wave amplitudes partly cancel. Turning the smaller leftward arrow counterclockwise turns their sum clockwise.](phasor.svg)

*The arrows show phase. The small rotation is exaggerated so its direction is visible.*

That change of sign is the key. A detector can register a negative response while every physical exchange proceeds forward.

For the 36 ns pulse, our simulated meter gives **+20.18 ns** when we pool all exits. Reading just the transmitted output gives **−16.92 ns**. Both numbers come from the same calculation. They describe the response of an ideal weak meter. The experimenters measured optical phases.

## Does the calculation match the experiment?

We used one exchange rule and a 26 ns atomic lifetime for all seven settings. The pulse width and optical depth, a measure of how strongly the cloud attenuates light, come from the experiment. The numbers below are ratios to the unselected reading in the same window. We digitized the measurements and the published theory from [Figures 2 and 3](https://arxiv.org/pdf/2409.03680#page=4).

| Pulse width | Optical depth | Measured ratio | Forward model | Published theory |
|---:|---:|---:|---:|---:|
| 10 ns | 2.2 | −0.114 ± 0.308 | +0.139 | +0.139 |
| 10 ns | 4.0 | +0.539 ± 0.279 | +0.453 | +0.449 |
| 18 ns | 2.1 | −0.112 ± 0.307 | −0.168 | −0.165 |
| 18 ns | 3.9 | +0.293 ± 0.147 | +0.236 | +0.220 |
| **27 ns** | **1.8** | **−1.141 ± 0.222** | **−0.687** | **−0.680** |
| 27 ns | 4.1 | −0.419 ± 0.278 | −0.100 | −0.112 |
| 36 ns | 3.1 | −0.820 ± 0.306 | −0.838 | −0.829 |

Both calculations land within two reported statistical errors in six settings. Both underestimate the magnitude at 27 ns and optical depth 1.8. The forward model misses by 2.05 errors and the published calculation by 2.08. The comparison uses the experiment’s integration windows and is retrospective.

![For the 36 ns pulse the calculated response selected by transmission dips below zero while the unselected curve stays positive.](trace.svg)

*The dots show the measured phase difference with statistical errors. The solid line is the simulated response for transmission. The dashed line includes all exits. Shading marks the integration window.*

The longest pulse deserves a closer look. Integrating the plotted samples ourselves gives −0.951. We kept the authors’ −0.820 for scoring. The original time bins and their uncertainties would help resolve the difference. A [control in which the signal bypassed the cloud](https://arxiv.org/pdf/2409.03680#page=13) gave +0.43 ± 0.23 under different conditions. We made no background adjustment.

## What this tells us about Hajduch’s thesis

The exercise gives a concrete example of one forward physical history and a signed observation. The calculation uses [established quantum interference and weak measurement theory](https://arxiv.org/abs/2310.00432). The agreement is compatible with Hajduch’s interpretation. It cannot establish that space has a finite capacity for change or settle whether time is a fundamental dimension.

## Repeat the comparison

Run this from the repository root with Python 3.12, NumPy and SciPy installed.

```sh
python3 -m quantum.energy_exchange.excitation_time.replay
```

The command runs seven physics checks, prints both signed errors for each setting and regenerates the data and figure under `build/excitation-time/`. A successful replay includes the shared miss. [Methods, inputs and controls](methods.md) · [Forward calculation](meter.py) · [Can reversing an atom's motion undo the walk?](../caesium_return/README.md)
