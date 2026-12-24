# How much can the surroundings remember at reversal?

18 December 2026 · [Original walk and apparatus](https://arxiv.org/pdf/0907.1565) · [Measured bins](../../../../foundations/local_dynamics/motion_phase/data/karski.csv) · [Signed results and integer paths](data/turn-record.json)

**Preserve the forward successes first.** Suppose a region can retain a record of the atom's position at the turn. It can change the relative phase between sites while leaving the position distribution and local spin measurements intact. This is a useful candidate because the [previous calibration](precision-and-return.md) sacrificed forward readings that the original local walk and the ideal reference both reproduced.

This diagnostic starts from their common balanced walk. It introduces no changes to any forward pulse, the spin, the transport or the detector. It keeps both successful outer reversal bins at ±6 and all 19 successful forward readings at the retrospective two-error threshold. The registered central comparison remains unchanged. The ideal reference also misses the centre and site +5. This exercise asks whether a repair can be made without losing any successes.

## A central fit and a failure five sites out

Use six ideal forward steps U and the exact six inverse steps. At the turn let an interaction assign a normalized environment state e(x) to each occupied site x. At each site both spins receive the same environment state. A position-dependent phase is a special case. On the way back the environment no longer interacts with the atom. Detection sums both spin probabilities at each site and traces out the environment.

With identical records the centre probability is 1. Mutually orthogonal records give 0.37890625. A mixture with 93.17% fully distinguishable records reproduces 0.421319 at the centre by construction. The centre includes the experimental background. This fit cannot estimate the probability of a physical interaction independently. The conditional prediction misses sites −5, −4, −1, +3, +4 and +5 at twice each digitized statistical error.

The outer constraint is independent of the mixture. The [path calculation](turn_record.py) applies the forward and reverse balanced matrices with integer real and imaginary parts, keeping the seven turnaround sites separate. The common probability denominator is 8192 from twelve rotations and the initial spin preparation. At site +5 only two intermediate sites contribute. Their unscaled two-spin vectors are v and −v, with squared norm 4. Thus the spin-summed probability is

```
P(+5) = 4 ||e(x) − e(y)||² / 8192 ≤ 16 / 8192 = 0.001953125.
```

The measured value 0.012637 ± 0.004767 has a two-error lower edge of 0.003103. The opposite site has the same model ceiling but a wider allowed region reaching below that ceiling. The comparison uses the digitized statistical bars alone. Background, position assignment and the covariance of bins need independent constraints. This bound applies only to a site record made once between ideal walks, with no change to the subsequent propagation or readout. It does not exclude motion coupled to spin, a field acting during multiple steps or a record that interacts again.

## What to test before introducing a new physical rule

[Karski et al.](https://arxiv.org/pdf/0907.1565#page=2) omitted the spin echo and added 400 µs of waiting in the randomized control. Their [supplement](https://arxiv.org/pdf/0907.1565#page=6) describes the coherent 3π/2 microwave rotation and its echo component. The [current three-parameter implementation](tagloss.py) imposes one effective rotation bias for the coherent and randomized sequences. Model each pulse by its duration, phase and drive with a shared fractional calibration error. A common absolute offset to the effective mixing angle needs separate justification. Keep the two preparation histories distinct.

Reconsidering only the randomized control cannot solve the previous grid conflict. In the [full grid](data/preserve-walk.json), 3f at site 0 and 3e at site +1 already exclude a central recovery together in all four inverse conventions. These are spin measurements outside the calibration. Next compare a phase accumulated during transport, spin-dependent vibration and a separately constrained position response. Track the atom and the motional state across both legs. Apply the detector once at the end. [Related neutral-atom decoherence analysis](https://arxiv.org/abs/1409.6145)

## Reproduction

Brain D1 completed `walk-turn-record` as `2c480046e6d7448abdc154799d416f30` at `eeddea1612df06f7111ab9d69e49a8487e8a268a`. All three [tests](test_turn_record.py) passed, including agreement with the independent density matrix, exact echo and the extremal opposite-phase pair. This is a standalone diagnostic. No physical law or registered verdict changed.

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client fetch 2c480046e6d7448abdc154799d416f30
python3 -S -m rip_queue.client submit walk-turn-record --revision eeddea1612df06f7111ab9d69e49a8487e8a268a
```
