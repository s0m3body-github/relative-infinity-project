# Can an observer diagnose a changed clock?

[Original radar](radar.py) · [Failure and recovery protocol](shape-plan.md) · [Second receiver](shape.py) · [Results](shape.json)

## What enters the instrument

Two fixed test stations at $x=\pm192$ in the nominated rest chart emit tagged rays, one per tick. The two stations use the same calibration. At the initial time the line is already filled with probes. Emission tags can precede the start of the collision. A ray compares local intensity to a threshold fixed in advance. It remembers the previous occupancy bit and releases a separate return when that bit changes. Only crossings inside the stations enter the record. The probe can carry an amplitude and a phase reference. Return propagation and collection are ideal and do not load the body.

For station label $s=\pm1$, emission reading $e$ and reception reading $r$, the assigned event has

$$
t=(r+e)/2,\qquad x=s[192-(r-e)/2].
$$

The bit identifies the first or second edge of a connected body. At each station regress each edge position and unwrapped phase against $t$ in a declared window. The average of the four slopes gives velocity and frequency respectively. The difference of mean edge positions at the window centre gives width. The inference uses no boost label, core centre, pulse energy or integrated matter charge. It costs clocks, tag storage, a local phase reference, ordinary propagation and the ability to combine the returned records. The regression and the count of missed records are exterior analysis. A physical computing device performing that analysis remains to be constructed.

A track needs at least eight returns, no repeated tag within that edge record and no time gap exceeding one. A missing or ambiguous track is not evidence that the object disintegrated. A phase excursion exceeding half a turn between samples would introduce a cycle ambiguity. The two original windows are 88–120 and 136–168. The late window for a longer pulse is $D+80$ through $D+112$.

## The detector error

A sharp slab with exact rate 0.7 exposed a defect. The first detector read the current site even on leaving the slab, where the amplitude was zero. Its numerical angle routine returned zero for both exit tracks. The mean of the four rates was **0.35**. The first study's [failed assertion](launch.json) and the [original test](https://github.com/s0m3body-github/relative-infinity-project/blob/38f0659de3790fdb6cb6da5f95b790ff5d35557b/foundations/present/launch/test_launch.py) preserve that result. The current regression checks the old failure explicitly and requires 0.7 on the new instrument.

The new probe retains one previous complex sample in addition to the bit. From the two intensities it estimates the fraction $b$ of the step back to the crossing by linear interpolation. It interpolates the complex field there before extracting phase. The packet leaves the actual sampled cell. Reconstruct the earlier point on its ray by using $r-2bh$ in the equations above while retaining $e$. This is a correction to the inferred coordinates. Physical reception still occurs at $r$. The old and revised estimates are kept separately. A zero of the interpolated complex amplitude would still require an explicit loss-of-phase rule.

## Two widths determine a reference clock

If the remnant belongs to the [solitary family](../field.md), write $a$ for its rest parameter and $b=\sqrt{u^2-v^2}$ for its spatial scale. The full width at a fixed absolute intensity $r$ is

$$
W_r=\frac{b}{a} S_r(a),\qquad S_r(a)=
\operatorname{acosh}\left(\frac{2a^2/r-1}{\sqrt{1-4a^2}}\right).
$$

For levels $0<r_l<r_h<1/2$ below the peak, $S_h/S_l$ increases strictly with $a$ on $\sqrt{r_h-r_h^2}<a<1/2$. Indeed $0<S_h<S_l$, and

$$
S'_r(a)=\frac{2(1-2a^2-r)}{(1-4a^2)\sqrt{a^2-r+r^2}},
\qquad
\partial_r S'_r(a)=\frac{1-r}{(a^2-r+r^2)^{3/2}}>0 .
$$

Thus $S'_h>S'_l>0$, which fixes the sign of the ratio derivative. Bisection determines $a$ uniquely from $W_h/W_l$. Then $b=aW_l/S_l$, $u=\sqrt{b^2+v^2}$ and the predicted rate is $\sqrt{1-a^2}\,b/u$. The radius-dependent charge diagnostic in the [energy account](interaction.md) is unnecessary for this estimate.

Install the low and high detectors at one quarter and one half the **initial** peak, and reserve three eighths for the width check. Only the two edge geometries and their radar drift enter the prediction. The old rate data were already known when this test was designed. The intermediate contour is a new check on the assumed profile. Uniqueness inside this family need not imply well-conditioned recovery or identify an arbitrary time-dependent field.

| Input speed of matter waves | Inferred speed | Third width error | Rate error |
|---|---:|---:|---:|
| 1 | 1.014937 | −0.0487% | −0.3243% |
| 0.9 | 0.911150 | −0.0394% | −0.2787% |

These are measured minus predicted divided by predicted for the width and rate at pitch 1/32, length 56, $a_{\rm initial}=0.4$, energy 0.2 and $g=10$. The inferred speed above one is a mismatch of the profile model. The numerical stencil passes no information farther than one site per tick. Both primary trials pass the predeclared absolute 0.02 speed and relative 1% width and 0.5% rate screens. Only 115 of the 144 late combinations supplied a two-contour fit. The shorter matched pulse at $D=24$ gives an inferred 0.942 and a rate error near +0.98%. The method has a limited domain.

Knowing a body's velocity is insufficient to identify its clock. A calibrated history or enough independent information about its current state can improve the prediction.
