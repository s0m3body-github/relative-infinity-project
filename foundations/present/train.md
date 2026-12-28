# Can three clocks always agree and still send different numbers?

**Yes.** Give the simulator unrestricted read access to a complete state at a common present. Set all three displays to zero at emission on the chosen slice. They can agree at every instant and send different numbers because the detectors sample them at different instants.

[Offline controls](train.html) · [Worldlines and inspector](../../simulator/present/train.py) · [Forecast](protocol.md) · [Numerical record](train.json) · [Moving laboratory](access.md)

## Remove acceleration first

Take the platform P as the proposed state of rest. Use its clock to label slices by $t$. Work in flat empty space. The final proper length is $L=299.792458$ m, so $D=L/c=1$ µs. Set $c=1$ in the calculation. Write $\beta=v/c=0.6$, $f=\sqrt{1-\beta^2}=0.8$. Supply the material rate $d\tau/dt=f$, platform length $fD$ and light speed one in P. These are assumptions in this experiment. [A second model](field.md) investigates the first two.

Set the coasting worldlines to $x_s(t)=\beta t+s fD/2$ for rear, centre and front $s=-1,0,+1$. Give all three clocks the same internal state at $t=0$. The central flash travels on $x=\pm t$. The hits and immediate optical returns follow by intersection.

$$
t_s=\frac{fD}{2(1-s\beta)},\qquad
t_{\rm echo}=t_s+\frac{fD}{2(1+s\beta)}=\frac Df,\qquad
\tau(t_s)=\frac D2(1+s\beta).
$$

| Event | P time in µs | All three displays now | Actual memory at the centre |
|---|---:|---:|---|
| Flash | 0 | 0 | No arrivals |
| Rear hit | 0.25 | 0.20 | No arrivals |
| Front hit | 1.00 | 0.80 | No arrivals |
| Two optical returns | 1.25 | 1.00 | Two reflections |
| Two data arrivals | 1.5625 | 1.25 | Rear 0.20 and front 0.80 |

The inspector sees the positions, displays, latches, stored numbers, packets in flight and centre memory. It can read the solution without adding a channel. Each wall samples at the hit, finishes writing 0.125 µs of its own time later and waits another 0.125 µs before sending. Immediate reflections travel separately. A wall with total delay $\delta_s$ delivers its data at centre reading $D+\delta_s$. Varying either delay can reverse arrival order while both records survive unchanged. The stamp is a sample of the clock's accumulated state. A detector that instead timestamps at the end of writing has a different calibration.

In final train coordinates $(T,X)$, the hits occur at $(D/2,\pm D/2)$. Their invariant squared separation is $-D^2$. A chart in which the train moves at signed speed $w$ assigns the event time $(T+wX)/\sqrt{1-w^2}$. Its front-minus-rear coordinate difference is $wD/\sqrt{1-w^2}$. Changing charts leaves every stored number intact. [Einstein’s 1905 discussion, §2](https://theory.tifr.res.in/~amol/ed18/lecnotes/On_the_Electrodynamics_of_Moving_Bodies.html) already treats clocks synchronized according to a stationary frame.

## Put the journeys back

Mount each ideal clock on a separately programmed carrier and let it coast with the wall before the flash. Ignore docking transients, stress and back reaction. This construction specifies the old readings without synchronizing them at docking.

In a launch chart with final signed speed $b$ let $\eta=\operatorname{atanh}b$. A constant proper acceleration over a clock duration $k$ changes its coordinates by

$$
\Delta t=k\frac{\sinh\eta}{\eta},\qquad
\Delta x=k\frac{\cosh\eta-1}{\eta}.
$$

Use the continuous limits at rest. Choose centre boost end $T=-C$ with $C=2D$, centre duration $k=4$ µs in the example and initially synchronized displays. The programmed motion starts at the end point minus this displacement.

**Matched histories.** All clocks in a given triple share the same $v(t)$ and environments at the same launch times. Hence the integrals of their rates are equal throughout that chart. End the boosts at common launch time $-C/\sqrt{1-b^2}$. On the final train this occurs at $T_e=-C-bX$. The impact reading is $k+C+D/2+bX$. In their launch frame the initial and final separations are both $D\sqrt{1-b^2}$. Their final proper separation has grown to $D$. A connected train would have to stretch. This is the [Bell spaceship distinction](https://arxiv.org/abs/1808.03989).

Use $b=+\beta$ for A and $b=-\beta$ for B. The launch platform for B moves at $2\beta/(1+\beta^2)=15/17$ in P. Its carriers decelerate into the same coasting worldlines. A and B have opposite signs of their stored differences.

**Fixed proper separation.** Give the rigid wall at $X$ duration $k+\eta X$ and proper acceleration $\eta/(k+\eta X)$. Require $k+\eta X>0$. The common rapidity makes the boost end simultaneous in the final chart. Subtracting the integrated displacements above yields simultaneous starts in P with spacing $D$. The impact reading is $k+\eta X+C+D/2$. This is the integrated acceleration effect in [Ben-Ya’acov’s treatment of rigid motion](https://arxiv.org/pdf/1907.05975#page=6).

**Reset.** A separate copy of A receives a pulse emitted at $T=-1.25D$. The centre sends its own reading plus the calibrated flight time $D/2$. Both displays take this value on receipt at $T=-0.75D$. This operation changes a physical memory. The original copies retain their readings.

| Preparation | Rear at impact | Front at impact | Difference at the impacts | Difference at equal P times after preparation |
|---|---:|---:|---:|---:|
| Initialized in P | 0.2 | 0.8 | +0.6 | 0 |
| A | 6.2 | 6.8 | +0.6 | 0 |
| B | 6.8 | 6.2 | −0.6 | −1.2 |
| Rigid | 6.153426 | 6.846574 | +0.693147 | +0.093147 |
| Reset in train | 6.5 | 6.5 | 0 | −0.6 |

All entries are in microseconds. With coasting displays $T+p(X)$, simultaneous inspection in a chart of speed $w$ gives $\Delta p-wD$. At the impacts it gives $\Delta p$. This accounts for both columns including the sign of the rigid correction.

## What survives arbitrarily gentle acceleration?

At fixed final velocity the excess on a common P slice is

$$
\Delta\tau_P=\frac Lc(\operatorname{atanh}\beta-\beta).
$$

Reducing the acceleration reduces the fractional difference in rates and increases the duration. For rear accelerations of 1, 0.01 and 0.0001 standard gravities the rear clock runs for about 0.67146, 67.146 and 6714.62 Julian years. Each leaves **93.14718 ns** at $\beta=0.6$. The small-speed leading term is $D\beta^3/3$. The code retains the duration difference separately to avoid subtracting two multi-year floating-point readings to nanosecond precision. The long-duration rows evaluate this cancellation analytically. A separate quadrature integrates all three boost programmes in launch time over 32 signed speed and length cases. The largest scaled discrepancy was $1.89\times10^{-14}$ in those trials.

## A comparison using only pairs at the same event

On each wall compare its two co-located displays. The centre can also compute the same double difference from the four messages.

$$
(A_F-B_F)-(A_R-B_R)=2\beta D=1.2\ {\rm \mu s}.
$$

Any constant zero shared by the two clocks of A cancels, as does a separate zero shared by B. If each stamp has bounded error $\epsilon$, the worst error is $4\epsilon$ before velocity, length and preparation errors. This comparison can test the history law. Selecting a unique objective order from it would require an additional physical principle.
