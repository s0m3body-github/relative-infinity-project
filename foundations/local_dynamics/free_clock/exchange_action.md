# Which material clock and curvature action survive the loaded-region test?

The empty preparation sets the clock reading to 2.8722813233. Add a body of mass length 0.04 while holding the outer rods fixed. A candidate that puts the sine of each rotation and the hyperbolic sine of each boost in the action fails this test. On the four-cell solution connected to the calibration, the body can have mass length at most **0.003410**. A small control mass of 0.001 does have a clock reading, 2.86919838. The missing reading at 0.04 is a consequence of the field equations. Refining a root finder cannot supply it. [Finite mass certificate](mass_bound.py) · [Clock and cut calculations](action.py)

## One experiment and one action

Use the four-simplices, tips and four ring vertices of the existing clock experiment. The squared tip-to-ring lengths are 1 and the squared ring lengths are 8. They specify the outer boundary in light-time units. A dilute clock rides the timelike central edge. Calibrate its count per unit proper duration to one. In the loaded preparation a co-moving body has independently specified mass length $\mu=Gm/c^2$. The clock and the body traverse the same endpoints. The empty reading fixes the vacuum coefficient $\Lambda$. The eight-cell experiment bisects the central edge and frees the four new radial lengths. [Original protocol, two legacy laws and their controls](field.md)

Specify a local material exchange. A reversible pair of internal states has Hamiltonian $E X$ in its rest system. Each contact applies $\exp(-i E\,\Delta\tau X/\hbar)$. Prepare the positive-energy eigenstate for the massive source. Multiplying its successive amplitudes gives the action $-E\sum\Delta\tau$. A dilute clock prepared in a superposition counts the relative phase between the two energy levels, with angular frequency $2E/\hbar$. The choice $E=mc^2$ for the source fixes its weight and its inertial coefficient together. The use of the same geometrical interval for transport through a varying three-dimensional field is a physical assumption. The earlier stream derivation establishes a static radial branch. The material construction alone leaves the vacuum action undetermined. [Exchange derivation and its domain](../../../gravity/material_universality/exchange_clock/derivation.md)

Here is a specific choice for the remaining law, with unit coefficient on the added terms and no fit to the loaded clock. In geometrical units multiply the physical action by $8\pi G$. Write $S_R$ for the oriented Lorentzian Regge action including its fixed-outer-boundary term. For interior timelike and spacelike triangles add respectively $A_t(\sin\delta-\delta)$ and $A_s(\sinh\beta-\beta)$. The complete action is

$$
S=S_R-\Lambda V-8\pi\mu\sum_j\sqrt{-q_j}
 +\sum_t A_t(\sin\delta_t-\delta_t)
 +\sum_s A_s(\sinh\beta_s-\beta_s).
$$

The reference with both added terms set to zero has the same material exchange. The Schläfli identity removes angle derivatives from the first variation of $S_R$ at fixed outer geometry. On the symmetric eight-cell patch each half-edge has squared interval $a$, and each new radial edge has squared interval $x$. With $i=a,x$ the two independent equations are

$$
0=8\{\sin\delta\,\partial_i A_t + A_t(\cos\delta-1)\partial_i\delta\}
 +6\{\sinh\beta\,\partial_i A_s + A_s(\cosh\beta-1)\partial_i\beta\}
 -\Lambda\partial_i V+\mathbf{1}_{i=a}\,8\pi\mu/\sqrt{-a}.
$$

The radial equation has zero direct material term because changing $x$ at fixed $a$ preserves the source's proper duration. The angle derivatives in braces restore equality of mixed derivatives. Dropping them recovers the earlier force prescription whose squared curl is exactly $30211571712/1457933305169$. The explicit areas, deficits, boost and volume are given with their causal branch in the earlier two-variable calculation. [Geometry and curl](field.md#which-curvature-responses-can-come-from-one-action)

## Why the four-cell reading disappears

Let $t=-q$, $s=1+t/4$, $z=(s-4)/(2s-4)$, $y=\sqrt{1-z^2}$ and $c=4z^3-3z$. On $8\le t\le10$ put

$$
U={(1+t/2)y(1-4z^2)\over\sqrt{ts}},\qquad
J={6\sqrt{ts}(1-c)\over(2s-4)^2y},\qquad
H={3t/2-5\over3\sqrt{t(3s-8)}}.
$$

The full four-cell variation is $R=-U+J+\Lambda H+4\pi\mu/\sqrt t$. Calibration at $t_0=33/4$ gives $\Lambda=(U_0-J_0)/H_0=0.0689841731$. Consequently the mass a given geometry can support is $(U-J-\Lambda H)\sqrt t/(4\pi)$. Split $[8,10]$ into 512 closed rational intervals. On each, $z,y,\sqrt{ts}$ and $\sqrt{t(3s-8)}$ increase and $c$ decreases. Enclose each positive factor at its endpoints, round square roots outward with integer square roots and use $\pi>333/106$. Every interval has mass at most $341/100000$. At both endpoints $R(t,0)>0$, and $R$ increases strictly with mass there. A continuous branch starting at the calibration cannot leave the certified interval while adding positive mass. These facts exclude the requested reading even if disconnected stationary points exist elsewhere. The certificate uses its own algebraic expression and shares no numerical differentiation with the edge solver. [512-interval proof](mass_bound.py)

| Calibrated to the same empty clock | Loaded clock, four cells | Loaded clock, eight cells |
| --- | ---: | ---: |
| Original Hajduch area-force prescription | 2.91457768 | 2.89409580 |
| Signed-angle action with the same massive source | 2.91280637 | 2.89265603 |
| Unit sine and hyperbolic-sine action | Excluded on the calibrated branch | No empty calibration at the prescribed reading on the regular chart |

The original four-to-eight change is 0.02048188, about 11.6 times the four-cell separation from the signed-angle reference. The original sine-force clock still lacks an all-subdivision accuracy bound. For the signed-angle reference, later work proves a bound as the central time edge is subdivided with the angular sectors fixed. [Boundary action and all-finer bound](blocking/README.md) A separate exact all-finer bound now exists for a first-order, smooth-source echo. [Earlier matched and held-coefficient runs](field.md#what-changes-when-the-region-is-divided) · [Weak echo and its error bound](../../../gravity/spatial_cell_test/refinement/README.md)

## The uncut eight-cell region also fails before loading

Fix the measured empty reading, so $a=-33/16$, and leave both $x$ and $\Lambda$ free. Throughout the regular boost chart $x>8/3$, set $D=(a+x-1)/2$, $s=x-D^2/a$, $K=3D^2-a(3x-8)$ and $H=2(3x-8)[D^2-a(x-2)]$. The volume is $4\sqrt K/3$. A variation in direction $(da,dx)=(K_x,-K_a)$ keeps this volume constant, so its gravitational equation cannot be adjusted by choosing $\Lambda$.

The signed sine and cosine of the timelike deficit are algebraic in $z=(s-4)/(2s-4)$ and $y=\sqrt{1-z^2}$. The boost has $\beta=-4\operatorname{asinh}(2D/\sqrt H)$ and $H+4D^2=2(x-2)K$. These identities remove the radicals from the projected force divided by $\sqrt K$. Multiplying by the positive factor $(2s-4)^4 H^3$ gives a polynomial of degree at most 16. The exact coefficient calculation recovers degree 16. Its Sturm sequence has three sign changes at both $x=8/3$ from the right and at positive infinity. There is **no real calibration root anywhere on this chart**, for any volume coefficient. This gives an eight-cell obstruction independent of the four-cell mass bound, and an explanation for a failed Newton search. [Polynomial and rational root count](radial_bound.py)

## A second test at a matching boundary

Consider closing each half-region with a boundary action depending only on its area and its own exterior turn. If the two turns are $u,v$, agreement with the uncut interior term for independently variable turns requires $b_1(u)+b_2(v)=f(u+v)$ up to an area-dependent constant. A mixed derivative forces $f''=0$. For area one, choose $\sin u=3/5$, $\cos u=4/5$. Two identical turns give $2\sin u-\sin(2u)=6/25$. For a boost choose $e^u=5/4$. The corresponding $\sinh(2u)-2\sinh u$ is $9/800$. The defects vary with area and turn, so they also affect variations. A joint interface variable carrying both turns could change the conclusion. [Exact witnesses](action.py)

As a numerical cut test, retain the original outer boundary rule and assign each exposed midpoint triangle half the boost before evaluating its boundary correction. The term $6 A_s(\sinh\beta-\beta)$ becomes $6 A_s(2\sinh(\beta/2)-\beta)$. Following the positive-$\Lambda$ branch by forty mass increments gives an eight-cell reading of 3.01749355. A negative-$\Lambda$ branch fits the same empty count and gives 2.93459031. The largest equation residual is below $5\times10^{-14}$. Both numbers belong to this specified cut prescription. The four-cell bound already rules out the original unit-coefficient trial on the required preparation.

## What survives in the laboratory

About a flat background the new additions start at cubic order in the metric perturbation. Their second variation vanishes exactly. The weak field operator, including the stationary response to ordinary material energy, therefore agrees with the signed-angle reference at leading order. Both give the same weak tungsten and rubidium phase at fixed apparatus and independently measured $G$. A new cloud-width calculation accounts for about one quarter of the earlier nominal residual. An independent force integral checks it. An apparatus-level comparison cannot select these particular cubic terms at the calculated order. [Phase, uncertainties and missing apparatus inputs](../../../gravity/tungsten_phase/clouds.md)

To reproduce the counterexample from the project root, run `python3 -S -m foundations.local_dynamics.free_clock.action` and `python3 -S -m unittest simulator.test_clock_action`.
