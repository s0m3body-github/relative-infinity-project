# Can an internal laboratory find absolute rest?

[Protocol](access-plan.md) · [Executable comparison](../../simulator/present/access.py) · [Results](access.json)

Set light speed to one. In the proposed rest chart P move a whole laboratory at speed $b$. Inside it run the train at speed $r$ relative to the lab. Compare the same physical experiment performed at different laboratory velocities. This differs from plotting one history in several charts.

## Build the chart from measurements

In the matched continuum [material model](field.md) take a unit rest ruler and a clock with unit rest rate. In P the moving ruler length and clock rate are $f_b=\sqrt{1-b^2}$. The outbound and return leg times for one ruler are $f_b/(1-b)$ and $f_b/(1+b)$. The local clock counts two units on the round trip. Set each distant clock to the midpoint of the sender's departure and return readings at reflection. The correction to displays initially equal in P is half the return minus outbound count, or $-b$ per ruler. Hence the numerical labels made by the laboratory are

$$
X_b=\frac{x-bt}{f_b},\qquad T_b=f_b t-bX_b .
$$

This is the Lorentz chart. A ruler, a material phase, vacuum signals, a way to compare distant readings, a calibration and a synchronization procedure have all entered the result. It uses no signal that tells the laboratory its value of $b$. Unit optical round trips follow for each inertial laboratory built this way.

For a train with worldline $x=wt$ solve $X_b/T_b=r$. Then

$$
w=\frac{b+r}{1+br}.
$$

With train length one its wall paths in P are $x=wt+s f_w/2$. Consider two ways of setting their displays.

1. **Portable.** At local coincidences with the lab's bank of synchronized clocks reading zero, set the passing displays to zero. This condition occurs at $t_{0,s}=bs f_w/[2(1-bw)]$. At the light hits $t_s=f_w/[2(1-sw)]$, the stamps are $f_w(t_s-t_{0,s})=(1+sr)/2$.
2. **Privileged.** Set all the train displays to zero at $t=0$ in P. Their hit stamps are $(1+sw)/2$. An external simulator can prepare this for free. An internal device capable of doing so for arbitrary motion would already have access to the structure under investigation.

At $r=0.6$ the portable stamps remain 0.20 and 0.80 µs. At $b=0.6$ the privileged stamps become 0.058824 and 0.941176 µs. A train stationary in its own laboratory gives zero portable difference and a privileged difference of $b$. Across **1,221** combinations the largest discrepancy from the analytic chart, hits, returns and reset identities was below $2.89\times10^{-15}$ in the chosen units.

A real device may have an unknown relative offset $d$. It then gives difference $r+d$ in a portable preparation. Offsets $\pm(w-r)/2$ reproduce the entire privileged pair. If a privileged reset has been independently demonstrated and the error bounded, the experiment could estimate $w$ and then $b=(w-r)/(1-wr)$. Using the readings themselves to certify that reset would be circular. A reference such as a radiation bath can identify motion relative to the bath without establishing an absolute present.

## What would keep the frame hidden in every experiment?

A sufficient condition is a symmetry of the **whole** experimental family. Suppose a boost maps allowed initial states, fields, clocks, apparatus, reference systems and subsequent interventions bijectively to allowed counterparts. Suppose the dynamics commute with this transformation and each corresponding physical readout has the same value or joint probability law. Induction over successive physical interventions then gives identical transcripts, even if a controller chooses the next action from the last record. An inspector can still label the preferred slicing. An internal observer with exactly these capabilities cannot infer it.

This criterion demands more than any finite boost sweep. A noncovariant initial reservoir, a shared deadline, a lattice or a privileged reset can break one of its premises. Demonstrating it for all matter, radiation, gravity and measurement remains open. The stronger alternative would explain why those premises follow from a simpler microscopic interaction.

## A check against a real clock

Reuse [Botermann et al., Table I](https://arxiv.org/pdf/1409.7951#page=4) through the [existing ion reduction](../../simulator/candidates/README.md#how-tightly-does-one-actual-clock-constrain-the-model). Assume for this screen that the laboratory is at rest in P, vacuum light obeys the stated longitudinal law and both lithium transitions share the continuum rate $f_u=\sqrt{1-v^2/u^2}$. At the central laser-selected beam velocity the predicted normalized geometric mean minus one is

$$
m(u)=\sqrt{\frac{1-v^2/u^2}{1-v^2}}-1 .
$$

The four frequencies and independent error propagation give $v=0.3383772221$ and measured $m=(1.474485\pm2.300313)$ parts per billion. The two-width criterion retains the original error treatment. The matched law and the SR reference each give zero, a signed residual of −1.474485 ppb. The $u=0.9$ law gives −15,282,100.53 ppb, a signed residual of −15,282,102.00 ppb. Inverting the two endpoints by $u=v/\sqrt{1-(1+m)^2(1-v^2)}$ gives

$$
0.9999999758234\ \lesssim u \lesssim\ 1.0000000469830.
$$

This is a conditional sensitivity interval at the central velocity. The implemented stencil allows $u\le1$. The upper endpoint shows the continuation of the rate law only. The comparison supplies no lithium model, independent determination of a rest frame, universal speed bound or credit for a new measured case. A different laboratory motion or transition-dependent coupling requires redoing the reduction.
