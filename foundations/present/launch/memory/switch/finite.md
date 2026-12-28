# Let the moving store determine the crossing time

[First design](protocol.md) · [Trajectories](crossing.json) · [Correction](scale-plan.md) · [Timing checks](length.json)

## Local dynamics

Start at the receiver's [physical release](../law.md). Everything up to that event is the same. Keep its outgoing field and both switch accounts separate. The sixteen real coordinates are $x=(\nu_1q_1,p_1,\ldots,\nu_8q_8,p_8)$, $\nu_j=j/4$. The new contact begins at $s=0$ at the same local trigger. A generalized mass $M$ has momentum $P>0$, kinetic energy $E_0=10^{-5}$, position $s$, and a track of length $\ell$. Put $u=s/\ell$. For $K(u)=I-g(u)W/2048$ with the [existing fit](../work.md),

$$
H=\frac{P^2}{2M}+\frac{x^TK(u)x}{2},\qquad
\dot s=\frac{P}{M},\quad
\dot P=-\frac{x^TK'(u)x}{2\ell},\quad
\dot x=J_\nu K(u)x .
$$

Here $J_\nu$ has diagonal blocks with first row $(0,\nu_j)$ and second row $(-\nu_j,0)$. The skew symmetry eliminates any net power from the free oscillator evolution. Whatever energy the gradient delivers to the mass is debited from the oscillators. Each profile is static and constant beyond the ends. The ramps leave $K(1)$ changed. The excursion goes back to $K(0)=I$.

This is an internal mechanical degree of freedom at a stationary receiver, with a clamped track. Its support, start latch, calibration and output meter remain apparatus. It is a nonrelativistic model of a local controller. In particular the shortest nominal transit on the chosen fixed track would give speed above one if its displacement were interpreted as a literal translation in the field chart. The equal-time scaling below permits smaller strokes and speeds with different inertia. The experiment cannot test relativistic transport of the controller.

## What determines the reading?

Write $E=P^2/(2M)$ and let $T=\ell\sqrt{M/(2E_0)}$ be the empty travel time. On the forward branch,

$$
\frac{dE}{du}=-\frac12 x^T K' x,\qquad
\frac{dt}{du}=T\sqrt{E_0/E},\qquad
\frac{dx}{du}=\frac{dt}{du}J_\nu Kx .
$$

For fixed incident energy, the track length and mass enter only through $T$. The [two solvers](crossing.py) integrate in position with fourth-order Runge–Kutta, and independently in time using the 3/8 rule on position and momentum. Both treat a lost forward crossing as a failure. One integrates the force for work. The other reads final kinetic energy. The time integration shortens its last steps to reach the exit within $2\times10^{-14}$ of the length. Its step count is external bookkeeping. The physical reader receives only the kinetic change rounded to $10^{-10}$. Positive means fresh and negative means older. Zero is unresolved.

All primary comparisons below are on the same 128 already known releases. Entries are correct counts. Keep the [instantaneous target](../work.md) in view.

| Empty time | Two blocks, cubic | Full, cubic | Full, quintic | Full, temporary |
|---|---:|---:|---:|---:|
| Sudden ramp | 110 | 127 | 127 | — |
| 1/256 | 111 | 127 | 127 | 45 |
| 1/16 | **114** | **128** | **128** | 64 |
| 1/4 | 112 | 119 | 119 | 64 |
| 1/2 | 80 | 83 | 84 | 64 |
| 1 | 66 | 70 | 68 | 65 |
| 2 | 63 | 67 | 67 | 64 |
| 4 | 70 | 66 | 68 | 63 |
| 8 | 69 | 65 | 68 | 70 |
| 16 | 62 | 52 | 56 | 70 |

The 112 threshold for the original two-block switch was reached at selected speeds. Those choices came from a sweep. The first three forecasts for the full cubic ramp held. Suppressing reaction gave no kinetic answer on any input, even while the apparent energy change in the springs reached 698.38 meter units at $T=1$. Pooling the original switch credit with the kinetic change at that time gave 77 correct for the full cubic ramp. The extra energy is a different physical record.

For a mode-energy-only matrix, the two coordinates within each mode receive the same multiplier. Their squared norm is conserved throughout. Hence the final work depends only on the two endpoint values of $g$. Every ramp reproduced 78 correct and one unresolved. Every temporary excursion gave 128 unresolved. The position-only temporary excursion at $T=1$ gave 74 correct and 54 wrong. Position alone can affect the answer even with the original stiffness restored.

## An error hidden by a conserved quantity

The first equal-time control quadrupled the mass and doubled the length. This multiplied $T$ by four. A test on conserved mode energies could not detect that mistake. Six families flagged the discrepancy. The extra control had no influence on the trajectories scored in the table.

The [replacement test](test_crossing.py) checks duration as well as work on a position-dependent spring. We halved the length at four times the original mass. The matched pair agreed exactly on both outputs, as did the old erroneous choice against its own four-unit reference. The [first run](crossing.json) retains all six flags. The [issued sources](../../../../../simulator/lab/issued/present-crossing.v1.zip) and [corrected reduction](length.json) keep both results reproducible.

## The disappearing success

Only 15, 16 and 17 out of the 48 sampled numerators $k$ at $T=k/256$ gave 128 correct on the original mesh. This says nothing about times between samples. At $T=1/16$ the weakest fresh signal came from $L=53.1875$, $a=+0.075$.

| Inverse pitch | 16 | 32 | 48 | 64 | 80 | 96 | 128 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Signed work in meter units | +44.455 | +10.739 | +9.147 | +1.987 | +3.061 | **−0.637** | **−1.894** |

A correct fresh reading needs more than +0.5. At the two finest pitches the store gives the opposite answer. The trajectory checks agreed within 0.000016 meter units on the first sweep. The input field and its discrete release event remain mesh dependent. Resolving the track more accurately cannot certify the field.

## A finite spring sequence

In the [next experiment](return-plan.md) the contact coupled positions alone through four consecutive lobes $[4r(1-r)]^4$, each with local coordinate $r$ from zero to one. Each section has its own symmetric stiffness perturbation. For calibration we formed the freely rotating position products, integrated them against the local profile derivative, then applied the fixed ridge fit jointly across sections. The [implementation](temporary.py) uses 32-point Gauss quadrature and checks the same matrices with 48 points. This changes the fit as well as the apparatus.

On [128 new flights](return.json), the full short ramp and the instantaneous full matrix both got 128. The short two-block ramp got 111 with two unresolved. Four temporary sections gave 94 correct, five unresolved, below 112. Reversing their order gave 66 correct. A driver held at prescribed speed would exchange slightly different work, by up to 0.058 meter units, without changing these decisions. The first variation itself got only 95 correct. This led to the [inverse construction](synthesis.md) using the known rotation frequencies.
