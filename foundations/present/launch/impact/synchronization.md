# Can separate clocks acquire the same impact reading?

[Five preparations](follow.md) · [Carrier histories](carrier.json) · [Signal exchange](coupling.py) · [All records](coupling.json)

A coherent body's phase varies across space. Three independent clocks transported in parallel can instead begin and remain equal at equal launch-chart times. A third possibility is that the clocks exchange information in transit. We measured which of these histories can produce agreeing impact readings.

## Distinguish the apparatus

In **A** the edges are two contours of [one evolving field](flash.md). A virtual flash starts at their simultaneous midpoint. Across 21 emissions after a gradual launch the RMS gap is about $8\times10^{-7}$ rad on the fourth-order calculation. Locating the midpoint uses exterior inspection.

In **B through E** we use a reduced apparatus. Reproduce the same one-sided drive on three translated copies. Use the independent field solution at pitch 1/16 to prescribe the common path $X(t)$ and free phase $a(t)$, the means of the two contour positions and unwrapped phases. The three locations are $X(t)-l,X(t),X(t)+l$ with $l=2.328$, near half the moving width for the long drive. Their distances are fixed in the launch chart. In A the edges can change separation. All displays start at zero. Each has its own accumulating phase state and can receive signals. The carrier histories are shared inputs to the model. The coupling changes the displays and has no mechanical backreaction. This test assumes free copies, signal ports, oscillators and switching. It does not derive the coupling from the two-field action.

The control has $K=0$. Otherwise, for each active input at receiving oscillator $i$, obtain the retarded phase of its neighbour $j$ by ordinary propagation. Use the mean over incoming ports,

$$
\dot\theta_i(t)=\dot a(t)+
\frac{K}{N_i}\sum_{j\to i}\sin\!\left[\theta_j(t_{ji})-\theta_i(t)\right].
$$

An oscillator without an incoming port follows its free rate. The signal moves at unit speed. To implement transport along direction $\sigma=\pm1$ the simulator solves

$$
t_{ji}-\sigma X(t_{ji})=t-\sigma X(t)-l .
$$

The local law sees the delivered phase, with no speed label, direction-dependent correction or instruction to reset. All input samples precede the update. The coupling rate is per launch-chart time. The common switch is prescribed externally. Choosing this rate and scheduling switches across the apparatus are additional assumptions.

Compare signals from centre to ends with reciprocal nearest-neighbour links. At each test flash, the end stores its own phase on arrival, including the integer cycle count. Each end sends that record back to the centre at unit speed. The comparison becomes possible at the later return. The [implementation](coupling.py) also computes simultaneous offsets by inspection for diagnosis. One of the reciprocal trials with emission at 624 gave stamps 562.701563 and 568.984748 rad, received at 629.2299164 and 629.2299161. The difference in the stored readings survives the near coincidence of the arrivals.

## A phase match can hide a whole cycle

The rows use $D=448$ and a phase integration step of 1/32. The two sets of 21 flashes start at $D+84$ and $D+176$. Coupling during launch operates from 20 to $D+48$. Post-launch coupling begins at $D+48$. Each entry is an RMS front-minus-rear phase difference at the two impact events, in radians.

| State | $K$ and active interval | Centre sends, early | Centre sends, late | Reciprocal, late | Reciprocal, late modulo $2\pi$ |
|---|---|---:|---:|---:|---:|
| B | Independent | 1.49820 | 1.49820 | 1.49820 | 1.49820 |
| C | 0.01 during | 0.16555 | 0.16555 | 4.40713 | 1.87606 |
| D | 0.15 during | 0.00003992 | 0.00004039 | 6.12710 | 0.15609 |
| E | 0.15 after | 0.03212 | 0.000000886 | 6.283185404 | 0.000000396 |
| Continuous | 0.15 from 20 | 0.00000240 | 0.000000856 | 6.283186175 | 0.000001194 |

In B all three displays agree on each simultaneous inspection. The impacts sample different times. In D the centre-driven clocks largely **retain** the acquired offset after disconnection. In E the phase gap shrinks as messages arrive. With feedback from both ends, E locks nearly one full turn apart. A detector reading only phase modulo $2\pi$ would miss the difference. Coupling strength alone says little without the connections, delay and history.

The absolute RMS after a short push in E is 0.001924 rad for one-way communication and 6.28555 rad for reciprocal communication. The 10% arm changes and signed reversals are retained. The maximum difference between late signed means on changing the oscillator step from 1/16 to 1/32 was $1.61\times 10^{-5}$ rad across the tested forward drives. Reversing the motion reversed the signed mean to stored precision. Phase integration refinement reuses the same carrier sampled every 1/16. It cannot certify sub-microradian precision for an independently built clock.

## Why synchronization is possible and why the ambiguity persists

With uniform translation, constant free rate and the centre sending, propagation to either end has a constant delay $d_i$. Write $\delta_i=\theta_i(t)-\theta_C(t-d_i)$. While the link is active,

$$
\dot\delta_i=-K\sin\delta_i,\qquad
\tan\frac{\delta_i(t)}2=\tan\frac{\delta_i(t_0)}2\,e^{-K(t-t_0)}
$$

within a single basin. At the two impacts the two received centre phases are equal because they were sent at the same event. Each end approaches that transmitted phase modulo a turn. In the exact steady control both delays can be written down without giving them to the receiving law. This argument assumes a constant free rate. It does not solve the accelerated reciprocal system.

There is a stronger limitation for either graph. Adding an integer number of turns to any oscillator's entire initial history changes no sine term. With the corresponding shift to its transmitted phase history the derivatives are identical. A purely periodic coupling cannot distinguish those preparations. In E, starting the front display one turn higher added another turn to the final difference, with essentially the same wrapped residual. Recording and transferring cycle counts, or introducing a distinguishable epoch marker, is an additional physical resource.

The simulations provide a way to acquire an offset dynamically under a particular communication rule. They leave the existence of an objective present undecided.
