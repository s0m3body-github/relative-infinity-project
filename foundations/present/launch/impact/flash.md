# When do the edges of a moving clock agree?

[Contributed flash replay](check.json) · [Independent evolution](refine.json) · [Crossed speeds](speed-plan.md) · [Signed records](speed.json) · [Separate clocks](synchronization.md)

The original [train](../../train.md) has three independently prepared clocks. A single bound field provides a different experiment. Its two edges carry the phase of one oscillator. We can follow how a spatial phase difference develops when radiation pushes it from rest.

## Return to the flash

Use the original rotating beam from the left with incident energy 0.2, coupling 10, shape 0.4 and light and matter speeds equal to one. At each integer time $D+84$ through $D+104$ locate the two intensity-0.1 crossings. Emit rays from the simultaneous midpoint. Follow each to its first contact with a moving edge and sample that edge's phase at contact. Use continuous phase histories with the initial relative branch fixed. These 21 flashes share one trajectory. Finding the midpoint requires simulator access.

| Pulse length | Fitted speed | Mean front delay minus rear delay | Mean simultaneous offset, rad | RMS phase gap at contact, rad |
|---:|---:|---:|---:|---:|
| 56 | 0.33172635 | 1.64130724 | −1.43563960 | 0.00317929 |
| 448 | 0.33126600 | 1.73200413 | −1.49777987 | 0.000000797 |

These are fresh runs of the supplied fourth-order method at pitch 1/48 with cubic interpolation. At 1/32 changing only the interpolation on length 448 changes the RMS from $3.08945\times10^{-5}$ to $8.00764\times10^{-7}$. The independent [Runge–Kutta calculation](refine.cpp) at 1/48 gives 0.00317928 and $7.96060\times10^{-7}$ with cubic interpolation. A small nonzero number is sensitive to numerical method. The numerical agreement gives no proof of exact cancellation for a driven field.

## Change the signal without changing the clock

Let the material speed in the [field equation](../../field.md) be $u$. A steady moving profile of speed $v$ and phase rate $\Omega$ along either edge has phase $\nu t-kx+\theta_0$. The imaginary part of the wave equation requires $u^2 k=v\nu$, so $k=\Omega v/(u^2-v^2)$. The simultaneous front-minus-rear phase offset is $-kW$ for width $W$.

Now use rays of speed $s$ in the launch chart, with $|v|<\min(u,s)$. For a flash from the midpoint the two delays are $W/[2(s-v)]$ and $W/[2(s+v)]$. Hence the signed phase difference at the hits is

$$
G=\Omega vW\left(\frac{1}{s^2-v^2}-\frac{1}{u^2-v^2}\right).
$$

For a nonzero speed, width and rate and a known phase branch, the two edges agree exactly when **the probe and material speeds match**. At rest every such probe gives zero. If the measured gap belongs to a steady travelling profile, inversion gives

$$
u^2=v^2+\left(\frac{1}{s^2-v^2}-\frac{G}{\Omega vW}\right)^{-1}.
$$

The inversion loses sensitivity near rest and can be biased by a changing profile. A reading modulo a turn leaves additional possibilities. The equality is a statement about one material solution and one propagation law in a specified chart.

We [crossed both speeds](speed_study.py) on the original two-layer rule. Each flight gets two virtual signal types. The slower ray is a test probe with a prescribed speed. Changing $u$ also changes the initial rest profile and final velocity. No impact phase enters the evolution. Estimate $W,v,\Omega$ over the last 32 time units and use the mean of the 21 impact differences in the inversion.

| $u$ | $s$ | Signed mean gap at 1/32 | Signed mean gap at 1/64 | Inferred $u$ at 1/64 |
|---:|---:|---:|---:|---:|
| 1 | 1 | −0.000550 | −0.000138 | 0.999959 |
| 1 | 0.9 | +0.405503 | +0.406166 | 0.999959 |
| 0.9 | 1 | −0.317020 | −0.316780 | 0.899963 |
| 0.9 | 0.9 | −0.000559 | −0.000140 | 0.899963 |

All four length-448 combinations met the [registered criteria](speed-plan.md) on both grids. The matched RMS gaps at 1/64 are 0.0001573 and 0.0001582. This two-layer calculation has appreciably larger numerical errors than the fourth-order calculation above. The short launch at $u=s=1$ gives RMS 0.003303 and inferred speed 0.998989 at 1/64. A clock can carry the required phase gradient with the wrong speed for optical cancellation.

## Watch the gradient form

The following are individual flashes in the length-448 drive at pitch 1/64 with $u=s=1$. At time 20 the leading edge of the incident envelope reaches the original centre. The times here are sample epochs, not equal amounts of momentum delivered.

| Emission | Delay gap | Simultaneous phase gap | Phase gap at the hits |
|---:|---:|---:|---:|
| 20 | ≈0 | ≈0 | ≈0 |
| 132 | 0.017655 | −0.015045 | −0.001506 |
| 188 | 0.249255 | −0.220554 | −0.010131 |
| 244 | 0.849126 | −0.755962 | −0.013917 |
| 300 | 1.393840 | −1.221378 | −0.007502 |
| 356 | 1.654120 | −1.433864 | −0.001941 |
| 468 | 1.731473 | −1.497437 | −0.000216 |

The two contributions grow together. While the clock deforms they compensate imperfectly. The short pulse has signed hit differences of −0.09265 at time 41 and +0.07569 at time 69. A late agreement can conceal much larger earlier differences. The [full history samples](speed.json) keep both signs.

The experiment selects the characteristic speed already present in the continuum kinetic law. It leaves open why different forms of matter and light should share one speed. Neither impact order nor a phase match identifies an objective present.
