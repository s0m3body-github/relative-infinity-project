# Why a history can distinguish closer pulses

**Follow-up.** The [oriented comparison](coefficient.md) now gives separation 0.67. This earlier note keeps the successive bounds and their assumptions for comparison.

[Revised Section 9](../hidden-phase/paper.md#9-a-lower-coefficient-on-the-entire-phase-interval) · [Check the inequalities](contrast.py) · [Original Section 9](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.22/foundations/hidden_phase/paper.md#9-a-lower-coefficient-on-the-entire-phase-interval)

**The factor of eight follows from the observation time.** Hajduch suggested choosing an earlier time when one pulse centre is nine units ahead of an installed site. Taking that idea to the aperture edge gives a factor of **24** over the original lower coefficient. We have three sufficient separations. None is claimed optimal.

| Available readings | Near centre distance | Minimum far distance | Separation used | Guaranteed difference after both errors |
|---|---:|---:|---:|---:|
| One late snapshot | ≤ 6 | 42 | 48 | > 0.247 |
| Full history, Hajduch’s construction | 9 | 15 | 6 | > 0.1065 |
| Full history, aperture edge | 12 | 14 | 2 | > 0.029 |

Differences are fractions of the original total charge 2.4. The incompatibility threshold is 0.02. The coefficient multiplies the number of **labels** per unit deadline. It does not multiply the number of bits.

## What makes the time adjustment legal?

At the reference time $t=(T-12)/1.11$, put a lattice of spacing $(D+\delta)/t$ on the normalized trial centres $U_m(t)$ of Section 9. Here $D$ is the proposed separation, $\delta>0$ is fixed, and we keep a finite number $m$ of the closed sets from Section 7. Averaging the lattice origin gives at least $t|U_m(t)|/(D+\delta)$ points. Pick one witness for each. This lattice selects preparations. The actual detectors stay at $12k$.

Consider any two chosen points. **Order them by trial position at time $t$.** The one on the left need not have the smaller velocity. Write the two trial tracks as $us+p$ and $u's+p'$. At $t$ their gap is $G\ge D+\delta$. To put the first one $r$ units ahead of a site, use

$$
X=12\left\lfloor\frac{ut+p-r}{12}\right\rfloor,\qquad
\tau=\frac{ut+p-r-X}{u},\qquad s=t-\tau.
$$

The remainder in the numerator lies in $[0,12)$, so $0\le\tau<300$. For $P=\max_{i\le m}|p_i|$, the gap at $s$ is bounded below by

$$
G(1-\tau/t)+(p'-p)\tau/t
\ge (D+\delta)(1-300/t)-600P/t .
$$

For $t\ge 300(D+\delta+2P)/\delta$ this is at least $D$. The compact speed interval lies strictly inside the cone. Since $X=us+p-r$, eventually $0.04s\le X\le0.11s$ uniformly over the finite cover. Also $s$ exceeds every selected onset, and $s+|X|+12\le 1.11t+12=T$.

The observations compared for a pair use one common site and time. Different pairs may use different records. All these records were already required of the decoder. If two lattice points represented the same phase, the test would separate a reading from itself. The separation therefore proves that all selected labels are different.

## Bounds independent of the pulse parameters

Use the even profile in Section 7. Set $c=\tan(a/2)$ and $k=\gamma\sin a$. For $0\le r\le 12$ the fraction is

$$
W(r)=\frac53\left[
\arctan(c\tanh(k(12+r)))+
\arctan(c\tanh(k(12-r)))\right].
$$

Both terms increase with $c,k$. Substitute $a=0.19$ and $\gamma=1$ for lower bounds. For $d\ge 12+L$ the difference of the two arctangents is at most the difference of their arguments. Hence

$$
W(d)\le\frac53\tan(a/2)(1-\tanh(L\sin a)).
$$

For $L=3$, bound the tangent by its value at $0.30/2$ and the sine from below at $0.19$. For $L=2$, retain the same angle in both factors. Their product has logarithmic derivative

$$
\frac1{\sin a}-2\cos a\ (1+\tanh(2\sin a))
\ge \frac1a-2(1+2a)>0 .
$$

The last expression decreases and is still positive at $a=0.30$. Substituting that endpoint bounds the far fraction by 0.119. The near fraction at the edge exceeds 0.158. Subtracting $2\eta=0.010$ leaves more than 0.029. The [exact rational test](contrast.py) uses one-sided Taylor bounds for sine, cosine and arctangent, and a positive partial sum for the exponential in the hyperbolic tangent. No field simulation enters these inequalities.

For fixed $m,\delta$, first take the lower limit as $T$ tends to infinity. Translation continuity gives the measure of the union of the first $m$ speed images. Next take $m$ to infinity. Finally send $\delta$ to zero. With $V=b(I)$ this gives

$$
\liminf_{T\to\infty}\frac{N^*_{\mathrm{array}}(I,T)}{T}
\ \ge\ \frac{|V|}{2(1.11)} .
$$

The argument assumes all allowed observation times. On a sparse prescribed schedule the required earlier reading may be absent. The snapshot proof survives. The matching upper bound over the full interval remains open.
