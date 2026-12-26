# How many particles does Hidden Phase need?

[Finite proofs and numerical targets](finite.md) · [The deadline law](horizon.md) · [Clock rates and gravitational matching](consistency.md) · [Evidence and reproduction](runs.md) · [Inventory](inventory.json)

**Two bits describe the required answers in each of these four tasks. The particle costs differ.** This is a calculation about producing a set of mean readings under standard quantum theory. It is separate from the cost of predicting those readings when an encoder knows the preparation.

| Phases in units of $\pi/16$ | Predictive labels | Fixed-length bits | Minimum particles for the right side | Minimum particles for both sides |
|---|---:|---:|---:|---:|
| 13, 14, 15 | 3 | 2 | **16** | **33** |
| 13, 13.5, 14, 14.5, 15 | 4 | 2 | **17** | **34** |

The target is the fraction of classical wave charge inside each of four windows at time 600, plus their reflections in the two-sided task. The source supplies only $N$ bosons in one orbital. Allow an arbitrary quantum measurement that produces one normalized position distribution per preparation. Require every mean to agree within 0.01. The table gives exact minima for the archived fourth-order decimal targets at 60 and 90 points per unit, even requiring a common apparatus for both meshes. **Continuum error remains uncertified.**

### Why another side matters

In [Hidden Phase](../../../repo/publication/drafts/hidden-phase/paper.md) the disjoint packets carry a phase that cannot be read from intensity at preparation. After nonlinear evolution that phase affects the speed of a departing pulse. For this symmetric experiment an informed predictor can copy a right-hand reading to answer a left-hand question. Physical position probabilities on the two sides draw from one unit of probability. The extra constraint excludes all sources with fewer than 33 particles in the three-phase task.

The supplied three-phase result reproduced on both original fine tables. **The original measurements failed on finer grids.** New measurements at the original particle counts work across all six fine and intermediate grids examined together. Adding the two phases reserved for testing defeats every possible measurement at those counts. The two most similar rows can still share a predictive label. [The proof](finite.md) explains the distinction between losing one apparatus and excluding a whole class.

If the receiver can use only a fixed mode rotation, a count and randomization, the three-phase right side costs 33 particles. On both sides two different settings require 48 and 47. A passive measurement of the normalized one-particle signal fails for every source size. These instruments require different hardware. Counts of source particles leave that hardware unpriced.

## What changes with the deadline?

For a fixed one-orbital source, distinguishability bounds the number of predictive labels for **all** its future bounded means by $O(\sqrt N)$. The classical array requires at least linearly many labels in $T$ under the original paper's hypotheses. Thus matching it throughout the phase interval costs at least order $T^2$ particles.

[Our proposed extension](horizon.md) fixes the initial intensity and allows a fraction $\kappa$ outside that orbital, with a specific two-mode phase encoding. On suitable fixed intervals the source cost then scales as

$$
\Theta\!\left(\min\{T^2,T/\sqrt\kappa\}\right).
$$

Exact orbital preparation forces quadratic growth. Any fixed positive allowance permits linear growth asymptotically. The upper construction estimates the phase and uses an unrestricted classical solver. Global uniformity on the entire phase interval and a local conservative implementation remain open. No experiment here measures physical computational capacity.

## Two checks on the founding thesis

* [Clock competition](consistency.md#can-a-common-computational-limit-affect-a-clock-ratio) rules out a distribution-dependent common canonical multiplier on a regular connected energy patch. Changing all local rates together preserves internal clock ratios.
* [Composite sources](consistency.md#what-must-a-reduced-body-retain) require one common normalized charge vector for a universal reciprocal massless residue. Binding's coefficient is identifiable in a two-parameter model. More general microscopic variations survive this check.

## Research register

| Aim | Current evidence | Next challenge |
|---|---|---|
| Reproduction | Supplied particle counts, label caps and numerical runs checked through independent implementations | Rigorous bounds on continuum window means |
| Proposed theoretical contribution | Five-phase and restricted receiver minima, conditional coherence versus deadline law, limits of source matching | Independent mathematics and prior-art review |
| Distinctive fundamental prediction | None established | Derive a measurable clock or force difference before examining new data |

The [local receiver experiment](receiver/README.md) fixes a number-conserving Hamiltonian before varying phase at time 600. All four earlier receivers failed on some new inputs. Two revised collective designs passed all sixteen withheld midpoints. The exact product-source minima on the resulting 33 numerical preparations are 19 and 36, with twelve predictive labels in either task. The [return experiment](receiver/return.md) charges for the retained outcome and asks how much of the original coherent signal survives. Continuous phase, different deadlines and a closed material support remain open.
