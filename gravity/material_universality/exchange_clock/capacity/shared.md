# Can two sources share a finite causal field?

**18 December 2026.** A fixed set of incoming contacts preserves superposition, but finding those contacts can still require inspecting every causal predecessor. On a network of intersecting light rays a cell can instead pass the wave using only three neighboring values. In exact arithmetic the local rule also conserves a quadratic flux. Rounding can completely suppress the wave dynamics even while two opposite contributions appear to cancel perfectly.

[Two-source simulations](overlap.py) · [Local exchange](links.py) · [Lithium data and moving clocks](beam.md) · [Integer replay](integer.py) · [Run IDs](shared-runs.md)

## Two impulses and two readings

Use the [previous 1+1 dimensional scalar response](diamond.md) with $u=t+x$, $v=t-x$ and $c=\hbar=1$. The computational domain is a marked unit square in the two null coordinates. Sources A and B start at $(0,d)$ and $(d,0)$ with $d$ equal to 0, 2/16, 5/16 or 8/16. Their signed difference should cancel at $(1,1)$ for a reflection-symmetric continuum. A finite receiver also reads nine points with $t$ equal to 12/16, 13/16 or 14/16 and $x$ equal to −1/16, 0 or 1/16. Probes do not feed back into the field. The receiver either averages amplitudes before squaring or averages the squared amplitudes. Both use the same event records. These windows are fixed numerical probes, with no claimed calibration to a laboratory instrument.

Three wave parameters are shared with the single-source experiment, 1, 2.4048255577 and 3.8317059702. Keeping the parameter fixed means the middle one is a single-source Bessel zero at $(1,1)$ only for $d=0$ in the impulse problem. For $d>0$ the two-source difference still vanishes there. The second probe of the same field can have positive mean power even in the exact continuum.

### What changes when a source turns on?

[The shared-field study](overlap.py) uses 3,072 Poisson realizations at each of four expected event counts from 64 to 1,024, each separation and each capacity of 4, 16 or 64. Geometry is paired across budget and source variations. Within each trial the random marks on candidate links are the same in all source preparations. The candidate rules are

* all earlier events inside the cone,
* a uniform sample without replacement, weighted by the population per retained event,
* one representative per occupied equal rectangle in normalized null coordinates, weighted by its population,
* the same stratification after excluding candidates outside the active source cones.

If the number of eligible events is within the cap, take them all. The first three rules use the same linear map for A, B and their signed pair. The fourth adapts its choices to the enabled sources. Each of its three trials still has the correct conditional mean by the argument in the [single-source study](diamond.md). The actual signed trial can differ from subtracting the two isolated trials at the same events. The stored quantity called bright_square is the square of the sum of the isolated results, with no additional joint positive-source trial. For the adaptive rule its interpretation is limited accordingly.

Work records include the number of earlier candidates within cones, actual retained contributions, maximum outgoing reuse and number of population counters for the fixed stratified rule. This is a lower accounting of work. Even candidate enumeration and delivery costs must ultimately be paid. A shift in coordinates $u\mapsto e^y u$, $v\mapsto e^{-y}v$ preserves every selected normalized cell with the marked origin and the apparatus transformed together. [Checks on one predecessor, coincident sources, linearity and boosts](test_overlap.py)

### The cost of the smaller residual

At 1,024 expected events, 16 inputs, separation 5/16 and wave parameter 2.4048255577, the [paired results](data/overlap.json) are

| Selection | Mean square at cancellation | Mean square of the superposition error | Square after averaging | Average after squaring |
| --- | ---: | ---: | ---: | ---: |
| Full | 0.000323 | < 10⁻²⁹ | 0.000322 | 0.001514 |
| Uniform | 0.048663 | < 10⁻²⁹ | 0.003071 | 0.025634 |
| Fixed strata | 0.012219 | < 10⁻²⁹ | 0.001049 | 0.008099 |
| Active sources only | 0.008905 | 0.007572 | 0.000815 | 0.006010 |

The superposition error is the signed-pair response minus the difference of the two isolated responses on the same realization. The active rule improves cancellation, but this error has mean square 0.007572 ± 0.000184 (Monte Carlo standard error). A single-source mean could miss it. The fixed rule retained a mean of 15,462 contributions out of 268,655 candidates over a realization including the probes. The average maximum number of outgoing uses of any one event was 197. A cap of 16 on incoming amplitudes is a poor description of the whole physical cost. For an objective field with linear propagation, prefer source-independent contacts and test them against the local alternative.

## An update with three local messages

Put independent sets of null rays through the domain. The fields on the incoming boundaries are now finite ramps, giving controllable flux. Set $w=1/16$ and $r(z)=\min(1,\max(0,(z-d)/w))$. Prescribe $F(0,v)=r(v)$ for A, $F(u,0)=r(u)$ for B and zero on each opposite input boundary. For the opposite-sign pair reverse the sign of B. These are averages of steps emitted over an interval of width $w$. The reference for A at the probes is

$$F_A(u,v)=\frac1w\int_d^{d+w}J_0(m\sqrt{u(v-s)})\,ds.$$

Exchange $u,v$ for B. All probes are beyond the end of both source windows. The solver compares 16 and 32 point Gaussian quadrature for this reference. The ramps have a different source profile from the impulse study, so the two sets of numerical errors cannot be compared directly.

Within a cell define $t=m\sqrt{\Delta u\Delta v}/4$ and $C=(1-t^2)/(1+t^2)$. Integrate $\partial_u\partial_vF=-m^2 F/4$ using the four-corner average. Rearrangement gives

$$F_{11}=C(F_{10}+F_{01})-F_{00}.$$

There are at most three incoming values and three downstream uses. A diagonal comes from a timelike predecessor. A network using only null transfers could relay it through an intermediate neighbor. No past search or source partition enters this update. Each rectangular cell and its spacings are supplied. A boost of the complete preparation preserves its area. The mesh remains additional structure and this passive symmetry cannot imply an unchanged dispersion for a beam moving through the same mesh. See [the distinct three-speed test](beam.md) and [Arrighi, Facchini and Forets on discrete Lorentz covariance](https://arxiv.org/abs/1404.4499).

### Independent flux check

A second implementation can carry just two real numbers at an intersection. On a vertical edge let $R$ be its endpoint average times $\sqrt{\Delta v}$. On a horizontal edge let $L$ be the right minus left endpoint value times $2/(m\sqrt{\Delta u})$. The two differences across the cell obey

$$R'-R=t(L'+L),\qquad L'-L=-t(R'+R).$$

The first follows by expressing both horizontal differences, the second by the update. Solving gives the rotation with rows $(C,S)$ and $(-S,C)$, $S=2t/(1+t^2)$. Thus $R^2+L^2$ is conserved at each intersection. Internal edge contributions cancel in the global flux balance. The independent [tests](test_links.py) compare outgoing edges, reversal of the source labels by reflection, passive boosts and refinement. This quadratic identity alone supplies no Born rule. The metric, wave parameter, input source and ray arrangement are independent assumptions.

### A failure that a cancellation test misses

The 192 numerical jobs cover four resolutions from 32 to 256, four offsets, and three layouts. The layouts pair the same jitter on both axes, use independent jitter, or double the number of $u$ intervals with independent jitter. Each setup contains 256 randomized meshes. Multiples of 1/16 remain fixed, while other nodes move by up to 3/8 of one nominal interval. Regular controls are deterministic repetitions. Each setup runs floating-point transport and rounds the scalar messages at each update to 12, 18 and 24 fractional bits with saturation at ±4.

For independent jitter at $d=5/16$, $m=2.4048255577$, the signed mean one-source errors at $(1,1)$ are

| Intervals per axis | Unrounded | 12 bits | 18 bits | 24 bits |
| ---: | ---: | ---: | ---: | ---: |
| 32 | +0.00003542 | −0.00007527 | +0.00003588 | +0.00003540 |
| 128 | +0.00000239 | +0.446217 | −0.00000394 | +0.00000240 |
| 256 | +0.00000061 | +0.745996 | +0.00010720 | +0.00000071 |

The 12-bit result on the finest of these meshes is **1 in every realization** against a target near 0.2540044. At the same time its mean squared signed-pair output is exactly zero. Even the aperture power has collapsed to zero against 0.00145418 in the unrounded update. There is no saturation in this example. When the interaction correction $(1-C)(F_{10}+F_{01})$ is smaller than half a quantization step throughout, the rounded update can keep propagating the uncoupled boundary solution. Refining a mesh at fixed precision makes $1-C$ smaller. By contrast the unrounded mean absolute relative flux error in the example is below $10^{-14}$. [Selected numerical results](data/links.json)

## Reversibility and the failure mechanism

The [completed replay and independent check](integer.md) give an exact bound on when rounding suppresses every exchange. All three rounded shear sequences recovered the quantized input in every trial. Their forward errors vary greatly with resolution and precision.

The [integer study](integer.py) carries the two flux signals directly. Incoming flux amplitudes are rounded on a binary grid. Compare a rounded rotation with three rounded shears, starting on either channel or alternating by diagonal. For the right-first version use $R\leftarrow R+[tL]$, $L\leftarrow L-[SR]$, $R\leftarrow R+[tL]$ with brackets denoting rounding to the chosen spacing. Without rounding the product is the same rotation. Negating the multipliers in the symmetric sequence inverts every rounded shear on the discrete values as long as arithmetic stays in range.

A successful inverse is only one requirement. Check worst preparation error in both outgoing signals relative to the input norm, relative flux drift for the signed pair, failure of superposition and the two readouts over the final 1/16 of the $u=1$ edge. The edge aperture here differs from the earlier nine scalar probes. Keep all six fractional precisions and the direct rounding control. These are discrete message values in floating-point arithmetic, with no hardware claim of finite coefficient generation, fixed register range or finite geometry storage.
