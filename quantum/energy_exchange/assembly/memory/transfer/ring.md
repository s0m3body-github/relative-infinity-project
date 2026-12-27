# Can repeated meetings replace a prepared partner?

[Study](README.md) · [Plan](return-plan.md) · [All orders](ring.json) · [Selected orbit](handoff-plan.md) · [Sensitivity results](handoff.json) · [Which particles matter?](dependence.md)

## A receiver with no knowledge of the route

Four identical spin systems follow straight trajectories modulo a unit circumference. Use the same [local crossing law](gate.md) every time two meet. A period is one time unit, called a lap in the code. A particle of integer speed $v$ actually makes $v$ circuits per period. Path 0 starts at the origin. Its spin is independently maximally mixed. The other three have fair X signs with product $(-1)^H$. Only one joint Pauli term, initially $IXXX$, distinguishes the two values of H. Conditional on H, the state is $(I+(-1)^H IXXX)/16$ with the first I in the sum denoting the full identity.

The three positions are independent uniform on the circle. Sort them from the origin. Assign speeds from each row below to these four positions in all 24 permutations with equal weights. A detector at the origin engages **once** at a predetermined integer time. Only system 0 is there. Use the same local X copy as on the line. Rates for different times refer to separate trials. The observer never sees the collision sequence.

For a fixed geometry the ordered contact product $U$ repeats each period. Its signed Pauli action is a permutation of the 510 nonconstant signed words. Iterate until the initial word returns. At a boundary the new body has a readable bit exactly for $+XIII$ or $-XIII$, with the second requiring sign reversal. At every other word its X reading is fair. Timing chosen using the full geometry is a different resource from a fixed clock.

| Speeds | Ever on 0 between contacts | Ever on 0 at a boundary | On an original body at a boundary and later on 0 | Best fixed read in periods 1–64 |
|---|---:|---:|---:|---:|
| 1,2,3,4 | 77/432 | 0 | 0 | 1/2 |
| 1,2,3,5 | 23/64 | 53/576 | 13/864 | 589/1152 at 1 |
| 1,2,4,5 | 91/192 | 59/864 | 11/2592 | 73/144 at 17, inverted |

The first three columns are fractions of preparations with the stated possibility. The last is a probability of a correct answer including guesses. At each time average the signed bias $+1,-1,0$ across **all** launches. Choose one sign convention across the ensemble and take $(1+|\mathrm{bias}|)/2$. The best time was selected on these data. A detector given the initial speed of 0 can do better in some rows. On the first row every integer read fails even with that knowledge.

The third column of fractions allows revisiting the same body in a later cycle. Another criterion requires an X record on one original immediately before the first crossing involving 0, and later on 0 at a period boundary. Its fractions are 0, 19/1728 and 0 respectively. The [complete results](ring.json) keep both definitions. A different experiment starts a whole unknown spin on one original with three mixed spectators. Requiring simultaneous transfer of its X and Z operators to 0 at some boundary, with axes and signs correctable using the trajectory, gives fractions 25/108, 85/432 and 157/1296. These do not imply that one fixed calibration reads every preparation.

## Why integration is finite

Write $x_i$ for the starting positions. A pair meets when $(v_i-v_j)t=x_j-x_i$ modulo 1. Changing the order of two meetings on disjoint pairs does not change $U$. An order change at a shared spin requires a triple. For $i<j<k$, put $a=v_i-v_j$, $b=v_j-v_k$, $d=\gcd(|a|,|b|)$. The triple condition is

$$[b(x_j-x_i)-a(x_k-x_j)]/d\in\mathbb Z.$$

Necessity follows by eliminating time. Sufficiency follows because integer multiples of $a,b$ generate $d\mathbb Z$. The resulting meeting time is defined modulo a divisor of a period. Crossing a period endpoint instead requires coincident starts. These hyperplanes cut the simplex of the four gaps, including the wraparound gap, into finitely many cells. The relative order of contacts at **every** spin is fixed on each open cell. The full product is therefore fixed since disjoint gates commute.

[Exact integration](ring.py) uses the [same rational volumes](geometry.md) as the line, checking both daughter volumes at every split. There were respectively 304, 352 and 648 cells over the 24 assignments. All volumes sum to one per assignment. Every interior orbit was replayed by integer translation on a grid resolving all pair times. The longest signed parity periods found were 7, 12 and 15. Full spin matrices and every classical input of the selected examples check the operator propagation. After complete X dephasing at each contact the initial distinguishing term is killed on the first contact. The two-bit classical rule retains a second coordinate and reproduces the unsigned support. Phase interventions require separate checks.

## A selected example with no initial receiver correlation

Take speeds $(1,2,3,5)$ and gaps $(5,17,3,3)/28$ including the final wrap. This was selected **after** the survey. The repeat unit consists of 13 contacts, in one allowed ordering

$$03,\ 13,\ 02,\ 03,\ 12,\ 13,\ 23,\ 03,\ 02,\ 13,\ 03,\ 01,\ 23.$$

The signed word begins at $IXXX$ and ends the tenth period at $IXII$. The whole state then factors into a known X sign on body 1 and three maximally mixed spins. Period 11 gives $XIII$ and period 12 returns to $IXXX$. No body was replaced, measured or reset during that run. Reversing the sign on 1 after period 10 reversed the detector at 11. Replacing that spin by a blank mixed one gave chance. An unread X copy preserved the bit.

In fact the full period operator sends $X_1\to X_0$ and $Z_1\to Z_0$ with positive signs. Since conjugation respects multiplication, it also sends $Y_1\to Y_0$. This is an operator identity. The receiver inherits the complete reduced spin and its correlations with an isolated reference. In [direct matrix tests](handoff.json) a Bell pair shared between a reference and 1 was recovered between the reference and 0 with overlap 1 for both independent mixed spectators and spectators with a three-way correlation. The residual correlation of the output pair with the rest was below $3.1\times10^{-16}$ in norm. An unread X copy of the output kept only 1/2 Bell overlap, a flip gave zero and replacement gave 1/4. The extra meetings remove the special entangled pair required for the [single triangle channel](gate.md). These are different contact histories.

## Tolerances

Hold path 0 fixed. For independent position errors on the other three, the distance to each wall in maximum norm is its linear form's distance to the nearest integer divided by the sum of absolute coefficients on those three coordinates. Include coincident starts. The minimum for this example is $1/56$ of the circumference, on the plane with normal $(0,2,-3,1)$. A strict inequality matters. At the radius one tested position corner gives a simultaneous event. At 1.01 times the radius one of eight gives a fair bit instead of the correct sign.

Through period 12 a sufficient condition for fixed order is

$$\max_i |\delta x_i|+12\max_i|\delta v_i|<1/56.$$

Indeed at each time the displacement can be treated as an effective launch error with the original integer speeds. A homotopy from zero error cannot encounter a triple, a collision at an integer endpoint or a reversal of speed rank under this bound. The local order is preserved even if the motion later loses periodicity. The detector remains at the fixed origin. The [independent rational crossing calculation](handoff.py) checked all eight position, eight velocity and 64 combined corners at each tested scale. Half and 99% of the bound always preserved the result. Outside the bound it need not fail immediately.

Changing the gates is more serious. A common +0.01 radian error in both angles at every crossing gave 0.982670 for the period-11 parity read, falling to 0.549883 at +0.1. A single +0.1 rotation error at any one of the 156 contacts gave scores from 0.995017 to 1, including contacts after the read. The [noise calculation](dependence.md) gives a separate exact sensitivity to independent phase errors.
