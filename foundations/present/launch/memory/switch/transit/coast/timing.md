# Let the approach set the contact time

[Question](protocol.md) · [Approach](approach.py) · [Two solvers](passage.py) · [Guide](../internal.md) · [Decision](../veto/decision.md)

At the local split the spring banks begin free rotation and the carriers begin their approaches. A carrier enters its [existing mechanical contact](../derivation.md#reading-transverse-momentum) when it reaches the mouth of the track. Time here is the evolution coordinate of the stationary apparatus in the classical simulation. A carrier has nominal speed $v_0$, actual forward speed magnitude $uv_0$ and arm mass $M$. The contact has length $\ell=v_0T$, where $T=8\pi$ is the slowest memory period. The desired offsets are $\pm h$ with $h=1/16$.

## How travel sets a phase

Straight approaches of length $v_0(T\pm h)$ take $(T\pm h)/u$. The phase error contains the full period multiplied by the speed error to first order. The receiver has no independent velocity reading.

On a return track start at $s=0$ with velocity $-uv_0$ and take $V=M\omega^2 s^2/2$ for $s<0$. Until the first return,
$$
s(t)=-\frac{uv_0}{\omega}\sin(\omega t),\qquad
\dot s(t)=-uv_0\cos(\omega t).
$$
The entry event is the next zero, with positive velocity $uv_0$, at $\pi/\omega$. The path stores all the incoming longitudinal kinetic energy at its turn and returns it. The support takes the opposite impulse to the mass's change $2Muv_0$. An anchored track with negligible recoil is an assumption. Its maximum penetration is $uv_0/\omega$. A fast enough launch will exceed a finite track. There is no claim of unbounded physical acceptance.

In [the trial](coast_study.py) each arm has half the signal energy and half the kinetic reserve. The shape record lists energy in $10^{-10}$ units, support impulse multiplied by $v_0$ in the same units, and maximum spatial extent including any tail in units of $\ell$. A free relative transverse velocity $rv_0$ continues throughout the wait $w$, yielding initial relative displacement $rw/T$ in track lengths. Holding this displacement at zero despite a nonzero launch error would supply a reset.

For independent returns choose $\omega_\pm=\pi/(T\pm h)$. A common fractional frequency error $\epsilon$ changes the delays to $(T\pm h)/(1+\epsilon)$. Clock calibration now matters directly. An alternative uses $\omega_-$ in both arms and a straight tail $2hv_0$ in the second. Its timing error at exact frequency is
$$
\delta w_+=2h(1/u-1).
$$
Only the short distance contributes a speed error. This arrangement still requires the matched return scale. All three designs can suffer from the duration and reaction of the subsequent contact.

### Is a quadratic potential necessary?

Restrict attention to one conservative, continuous, strictly increasing return potential as a function of penetration $z=-s\ge0$, with $V(0)=0$ and an absolutely continuous inverse on every compact subinterval of $[0,E_*)$. Assume the round-trip time from the mouth is the same $\tau$ for every launch energy $0<E<E_*$, including energies arbitrarily close to zero. Write $z(U)$ for the inverse of $V$. Conservation of energy gives
$$
t(E)=\sqrt{2M}\int_0^E\frac{z'(U)}{\sqrt{E-U}}\,dU.
$$
Integrate again against $(W-E)^{-1/2}$ from zero to $W<E_*$. Exchanging the nonnegative integrals leaves the inner integral
$$
\int_U^W \frac{dE}{\sqrt{(E-U)(W-E)}}=\pi
$$
by $E=U+(W-U)\sin^2\alpha$. Hence $\pi\sqrt{2M}\,z(W)=2\tau\sqrt W$. Inverting recovers $V(z)=M(\pi/\tau)^2z^2/2$ on the visited range. This is the one-sided Abel inversion. It uses an absolutely continuous inverse and constant time over a full energy interval from rest. Three tested speeds, a narrow interval away from zero or an apparatus with internal dynamics do not imply this uniqueness.

## Halving the common wait

For free coordinates $x=(Q_1,p_1,\ldots,Q_8,p_8)$ the $j$th pair rotates at $j/4$. Let $P$ multiply that pair by $(-1)^j$, and let $U$ act by the same signs on just the eight positions. Then $R(T/2)=P$. Arriving half a period sooner changes the memory state by $P$ at either of the two entry phases.

For the short return reverse the odd attachments, replacing the position coupling $D(s)$ by $UD(s)U$. Under $Q\mapsto UQ$ both $Q^TDQ$ and $Q^TD'Q$ are preserved. The transformed spring equations keep the same relation at every step. The two mechanical forces therefore agree **including reaction**. The calibrated contact synthesis is linear by spring blocks and respects these signs. The numerical trial builds the new contact from $PAP$ and compares the physical outputs. The proof requires the same incident positions and momenta at the interaction. Relative transverse drift, frequency error or a change to the contact can spoil this equality.

For a fixed diagonal sign on each position to undo a time change $\Delta$ for *every* incident state, the first position must not mix in its unknown momentum. Thus $\sin(\Delta/4)=0$. The shortest positive choice is $4\pi=T/2$, and the higher pairs all permit it. This minimality applies to restoring the position trajectory with diagonal signs. Other transformations and agreement on a finite sample are separate questions.

### What can still be distinguished?

The exit register stores the two integer marks and fires after both arrivals. Reversing the delivery order while leaving the marks fixed cannot change its final sign. The waiting register, unused motion, spring states, supports, timing and outgoing field remain available for other future interactions.

At a fixed delay $T/8$ after each exit, a new position reference to the first spring sees opposite displacements, unless they vanish. A common time comparison is different. If the short bank runs freely for the extra half-period, $P^2=I$ restores the same free state. The paired reference columns test these predictions. These are inspection values for a possible later intervention. They do not enter the decision and include no cost model for an extra probe. Arrival records can distinguish the runs even when the freely advanced banks agree.

## Timing contacts and delays

At first order in contact strength the target is $q=x^TAx/2$ for free spring state $x$ at nominal speed. With $\dot x=Jx$, the opposing shaped contacts read $q\pm h\dot q$ after orientation. Presenting the two phases $-h,+h$ cancels the first timing error in these two respective readings. Swapping the phases doubles it. Two plain contacts at those phases instead measure $q(-h),q(h)$, agreeing with the two shaped predictions up to order $h^2$ after exchanging labels. The actual register is discontinuous at meter boundaries. Small errors on paper can change individual decisions.

The [second study](synthesis.md) asks how much apparatus is required to match the first variation exactly.
