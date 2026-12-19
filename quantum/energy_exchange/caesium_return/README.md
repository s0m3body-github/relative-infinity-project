# Can reversing an atom's motion undo the walk?

A caesium atom in an optical lattice can move in different directions depending on its spin. A microwave pulse mixes the spin states. [Karski and colleagues](https://arxiv.org/abs/0907.1565) applied six steps and then tried to undo them. How much could an imprint left by the outward journey change the return?

We can answer a narrower question exactly. Allow each route to acquire any phase while keeping the spin splittings balanced. Could phase alone put enough probability **five sites to the right** of the starting point?

## Count the routes

[Karski’s thesis, equations 6.22–6.24](https://quantum-technologies.iap.uni-bonn.de/assets/pdf/thesis/phd/michal-karski-phdthesis.pdf#page=206) specifies a full 3π/2 microwave rotation with reversed phase and a reversal of the direction of motion. The relative phase accumulated in each shift can keep advancing. The final rotation has no effect on a detector that sums over spin.

1. The last outward shift and first return shift share a spin because there is no intervening microwave rotation. Those two displacements cancel.
2. All ten remaining half-site steps must point right for the atom to arrive at +5. The spin at the turn can take either value. This leaves **two routes out of 2,048**.
3. Each route has amplitude magnitude $1/\sqrt{2048}$. Even with perfect constructive interference the probability cannot exceed $(2/\sqrt{2048})^2=1/512$.

| Site +5 | Probability |
|---|---:|
| Upper bound for the ideal sequence | 0.001953125 |
| Lower edge at twice the reported statistical error | 0.003103 |
| Measured | 0.012637 ± 0.004767 |
| Thermal calculation drawn in the thesis | 0.010395 |

The bound falls 2.24 statistical errors below this measured bin. It assumes exact half-site shifts with no spin changes during a shift, the specified equal splitting, exact position detection and no selective losses. This is a retrospective, single-bin diagnostic. Position errors, changes in the splitting magnitudes and selection of surviving atoms could invalidate its assumptions. The result leaves the underlying experiment intact.

## Why keep the plotted curve?

The dashed thermal curve in [Figure 6.6](https://quantum-technologies.iap.uni-bonn.de/assets/pdf/thesis/phd/michal-karski-phdthesis.pdf#page=207) lies within twice the digitized statistical errors at all thirteen return sites, yet exceeds the ideal bound at +5. Our implementation of the stated ideal sequence cannot reproduce that curve by changing phases alone. Reconstructing the additional assumptions behind the plot remains an open question. The thesis and paper report the same experiment. We count it once.

## Check the calculation

From the repository root with Python 3.12 and its standard library, run

```sh
python3 -S -m quantum.energy_exchange.caesium_return.paths
python3 -S -m unittest quantum.energy_exchange.caesium_return.test_paths
```

The [program](paths.py) enumerates routes, compares both published curves with each observation and prints the signed errors as prediction minus observation divided by the statistical error. The [tests](test_paths.py) check perfect return at zero phase and saturation of the bound at a relative phase of π/2 per shift.

[Return probabilities](return.csv) come from [Figure 4B](https://arxiv.org/pdf/0907.1565#page=4). The two lines of [curve coordinates](curves.txt) are the solid and dashed polylines from the thesis PDF, page 207. The ordinate maps 5721.015625 to zero and 7528.476562 to 0.5. We retain the paper's statistical bars for both comparisons. The check is separate from the [measurement register](../../../simulator/measurement-results.md) and tests the ideal phase-only model.

[Back to the rubidium experiment](../excitation_time/README.md) · [Research notebook](../../../repo/publication/README.md)
