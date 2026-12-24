# Can a reversible event still give a wrong reading?

**Yes.** All three reversible updates recovered the quantized input exactly in every trial. One of them also preserved flux and superposition exactly at the finest spacing and coarsest precision. It had stopped exchanging anything between the rays. A receiver then read nearly one where the unrounded model predicted a value near zero.

This is a numerical test of [the local exchange](shared.md) in one spatial dimension. Its reference is the same network with unrounded signals. The results constrain a proposed implementation of Hajduch’s theory. They provide no measurement of the precision of physical space.

[Experiment](integer.py) · [Study results](data/integer.json) · [Independent check](integer_audit.py) · [Audit results](data/integer-audit.json) · [Node receipts](shared-runs.md)

## A false success with a direct explanation

The two crossing signals $R,L$ represent flux amplitudes. Define $t=m\sqrt{\Delta u\Delta v}/4$ and $S=2t/(1+t^2)$. The right-first sequence adds the rounded value of $tL$ to $R$, subtracts the rounded value of $SR$ from $L$, then repeats the first operation. Each addition depends only on the other channel. Reversing the sequence and signs therefore restores the original values in exact grid arithmetic. It can do so even when the exchange is inaccurate. The left-first rule interchanges the order of the two channels with the appropriate signs. The alternating rule changes that order by diagonal.

The table shows an independently jittered 512 by 512 mesh, source displacement 5/16 and wave parameter 2.4048255577, averaged across 256 geometries. The receiver covers the final 1/16 of the outgoing edge. The two sources have opposite signs. The two squared readings use identical fields.

| Rule | Mean signed field | Average then square | Square then average |
| --- | ---: | ---: | ---: |
| Unrounded | 0.00953022 | 0.0000908251 | 0.0001219704 |
| Right first, 8 fractional bits | 0.99960631 | 0.99923247 | 0.99985981 |
| Right first, 24 fractional bits | 0.00953028 | 0.0000908262 | 0.0001219679 |
| Left first, 24 fractional bits | 0.00953012 | 0.0000908231 | 0.0001219689 |

For the 8-bit case the mean power bias is +0.999738 ± 0.000556, with a Monte Carlo standard error. The input travels unchanged along each ray. Combining or separating the preparations, checking the inverse, and summing outgoing flux all miss this failure.

**Why every crossing is inactive in that branch.** Set $\delta=2^{-8}$. The largest possible interval in either direction is $h=1.75/512$, including the layout with twice as many intervals on one axis. The ramp has magnitude at most one and slope at most 16. The incident quantized amplitudes thus satisfy $|R|\le\sqrt h+\delta/2$, $|L|\le32\sqrt h/m+\delta/2$. These bounds cover both single sources and their difference. Using $0<m\le4$ gives

$$
|tL|\le8h^{3/2}+h\delta/2\le0.001606,\qquad
|SR|\le 2h(\sqrt h+\delta/2)\le0.000414.
$$

Both values are below half a step, 0.001953125. The first addition is zero, the middle subtraction is zero and the last addition is zero. By induction the incoming bounds hold at the next crossing. This argument covers all tested 512 layouts, offsets and modes for the 8-bit right-first rule. The [audit test](test_integer_audit.py) also replayed a concrete mesh and compared every outgoing message to its own initial message, then verified nonzero exchange at 24 bits. The bound is sufficient only. It does not classify the behavior of every other resolution.

## Forward accuracy and the cost of refinement

The 384 simulation jobs cover four resolutions, three layouts, four offsets and eight shards of 32 geometries. Each uses three modes, both sources separately and together, and six fractional precisions. Mesh draws are paired across offsets and across rules. For each draw take the largest squared outgoing discrepancy over preparations, divided for each preparation by its unrounded incoming squared norm. Average it over geometries, take the largest of the resulting means over modes, offsets and layouts at that resolution, then take the square root. This is the worst **group RMS** relative to the incident signal. It is neither the maximum individual error nor an experimental residual.

| Rule at 512 nominal intervals | 12 bits | 16 bits | 20 bits | 24 bits | Exact recovery of stored input |
| --- | ---: | ---: | ---: | ---: | --- |
| Direct rounded rotation | 96.68% | 6.61% | 0.152% | 0.00484% | No |
| Right first | 135.56% | 12.83% | 0.399% | 0.01078% | Yes |
| Left first | 141.02% | 7.01% | 0.156% | 0.00531% | Yes |
| Alternating | 117.25% | 8.12% | 0.227% | 0.00674% | Yes |

At 24 bits, the direct rounded rotation has the smallest worst group RMS at each resolution. Its largest group mean **squared** relative rewind error at 512 is $5.29\,10^{-12}$. Left first is the strongest reversible version for forward accuracy at 128, 256 and 512 intervals. The right-first version is slightly better at 64. The asymmetric source profiles make the order matter. This comparison cannot select a universal direction of nature.

For left first at 16 bits the worst group RMS increases from 0.135% at 64 intervals through 0.438% and 1.89% to 7.01% at 512. The reference itself changes with spacing. Refining reduces the integration error in the earlier unrounded test, while the interaction increments here shrink relative to the fixed rounding step. For these bounded ramps a typical incoming amplitude scales as the square root of the spacing and the mixing coefficient scales linearly. Keeping the same ratio of one increment to a rounding step therefore costs roughly three additional fractional bits per fourfold spatial refinement. This scaling addresses local resolution only. It supplies no bound on accumulated error.

### Flux, superposition and the receiver

At 512 intervals and 24 bits the largest mean absolute relative flux drift for left first was $3.94\,10^{-7}$, compared with $2.82\,10^{-7}$ for direct rounding. The largest mean normalized squared superposition error was $3.39\,10^{-10}$ versus $2.21\,10^{-10}$. For left first the largest absolute mean biases in the two readouts had signed values of $(-1.43\pm0.53)10^{-8}$ for averaging before squaring and $(-1.54\pm0.72)10^{-8}$ for averaging after squaring. For direct rounding these were $(-1.36\pm0.63)10^{-8}$ and $(-2.05\pm0.71)10^{-8}$. Locations of extrema can differ. These are Monte Carlo errors at selected extrema, without a multiple-comparison correction. The rankings of the small detector biases are inconclusive.

## A constraint on future rules

Assume a crossing acts on two equal-spaced real amplitudes, maps their entire integer lattice to itself, is additive on all inputs and exactly preserves $R^2+L^2$. Measure amplitudes in grid units. Each unit vector must map to an integer vector of squared length one. Their sum has squared length two, so their images are perpendicular. Additivity now fixes the map on every lattice point as a signed permutation. It can swap channels or change a sign. It cannot provide a continuously adjustable partial mixing angle.

This obstruction requires all of those assumptions. It leaves room for other state spaces, hidden local variables, or superposition and norm conservation that hold only in the observable limit. Reversibility alone is much weaker. Digital precision in the tests applies to transmitted amplitudes. Coefficients and mesh locations still use floating-point values, and no universal finite register range is derived.

**Decision.** Preserve direct rounding as the forward control, left first as the reversible control and the fully inactive case as a mandatory failure. Next test an explicitly bounded local record of discarded increments. Count its bits in the same budget as the two messages. Exchange the source roles and demand both signed outgoing readings, flux accounting including the record, and a reversible replay. A smaller error bought with uncounted storage would not resolve the capacity question.
