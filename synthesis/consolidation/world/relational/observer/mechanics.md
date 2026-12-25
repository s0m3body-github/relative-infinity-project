# What survives a reflection?

**[Physical observer](README.md) · [Initial forecast and correction](protocol.md) · [Recoil model](../../../../../simulator/physical_memory.py) · [Earlier wave law](../reflector/mechanics.md)**

Use $c=1$, positive initial rest mass $M$, one incident direction, no support and no incoming environment after launch. A prime denotes the proper time of the face. The comparisons use $M=1$, $K=0.01$. All numbers below are in model units.

## A class of readers loses the signal

Suppose the reader starts in the same state in both trials, with $\dot z=F(z,U)$. On the reachable set let $F$ have Lipschitz bounds $L$ in state and $B$ in excitation, uniform in wave coupling $g$. Subtract the empty experiment and integrate the differential inequality for the difference. With $U$ here denoting the excitation difference,

$$
\|\delta z(T)\|\le B\int_0^T e^{L(T-u)}|U(u)|\,du
\le B\frac{e^{LT}-1}{L}\|U\|_\infty.
$$

At $L=0$ the last factor before the norm is $BT$. Thus a fixed finite horizon and $U=O(g^{-1})$ give $O(g^{-1})$ state separation. For a state read with adversarial norm error $\varepsilon>0$, overlapping balls preclude guaranteed discrimination. A further fixed Lipschitz readout preserves the scaling. A discontinuous ideal decoder, gain growing with $g$, another input or growing storage time requires its own argument. If the readout changes the excitation, the excitation estimate needs a new proof.

### The excitation estimate survives this reciprocal reader

Here is a sufficient condition derived for the loaded model. Write $h=e^\eta$, $A=f/h$, $b=\exp(-\beta z)$, $g=\lambda^2/2$, $Q=\lambda q/2$ and $D=\lambda bp/2$ for the emitted derivative. The oscillator stores $U=b(|q|^2+|p|^2)/2$. The reader has energy $(z'^2+\omega^2z^2)/2$ and obeys $z''+\omega^2z=\beta U$. Its work $\beta z'U$ cancels the $b'/b$ contribution to $U'$.

At fixed input energy $K$, the total lab energy bounds the reader energy by $K$ because all other internal and kinetic energies are nonnegative, the apparatus already had its blank rest mass, and escaping radiation carries positive energy. Thus for fixed $\omega>0$, $b$ lies in a fixed positive interval $[b_-,b_+]$ and $|b'/b|\le|\beta|\sqrt{2K}$. The face has strictly positive bare mass $1-m$, so its rapidity is bounded. A bounded lab drive gives bounded $A$.

From the actual equations,

$$
Q'=D,\qquad D'=-gb(D+A)+(b'/b)D-b^2Q.
$$

Starting at rest, $|Q|\le T\|D\|_\infty$. Integrate the second equation with damping factor $\exp[-g\int_u^t b(v)\,dv]$. The integral of that kernel times $gb(u)$ is at most one. Hence

$$
\|D\|_\infty\le\|A\|_\infty+
\frac{\|b'/b\|_\infty+Tb_+^2}{gb_-}\|D\|_\infty.
$$

For sufficiently large $g$, $\|D\|_\infty\le2\|A\|_\infty$. Consequently $U=(b|Q|^2+|D|^2/b)/g=O(g^{-1})$. The reader itself is a forced harmonic oscillator and $\sqrt{z'^2+\omega^2z^2}\le|\beta|T\|U\|_\infty$. These are asymptotic bounds for smooth solutions at fixed inputs. The constants can be very loose.

With a uniformly Lipschitz incident derivative initially zero, apply the same damping estimate to $D+A$. Then $D=-A+O(g^{-1})$. The wave force $-2\operatorname{Re}(D^*A)$ tends to $2|A|^2$. A proof mass can therefore receive a finite mechanical drive while the excitation reader fades. Further cancellations depend on the input history.

| Write coupling $g$ | Excitation amplitude alone | Mechanical amplitude alone relative to ideal |
|---:|---:|---:|
| 16 | 0.001240786 | 1.00942 |
| 64 | 0.000310257 | 1.00950 |
| 256 | 0.000077564 | 1.00951 |

These are separate single-pulse preparations, at the same incident energy. Mechanical amplitude is the square root of twice the relative mode energy per proof mass. See the [complete reciprocal calculation](observer-loaded.json), including both readers operating together. Three couplings alone could not prove an asymptotic law.

## Equal recoil can conceal a history

In the ideal mirror limit $h'=ha$, $ds/d\tau=1/h$ and $|f|^2=Mh^2a/2$. Integrating the incident energy gives $\int |f|^2ds=M(h_f-1)/2$. Thus $h_f=1+2K/M$, and equal rapidity steps require $h_1=\sqrt{h_f}$. The split $K_1=K/(1+\sqrt{h_f})$, $K_2=K-K_1$ gives 0.004975246918104 and 0.005024753081896. Both increments are 0.00990131364809.

The first registration mistakenly halved the rapidity twice. The six ratios survived that scaling, the absolute energy test [failed](initial-passive.json). The original split proposed by the project lead was correct. The [corrected calculation](observer-passive.json) preceded the loaded trials.

For an initially quiet unloaded mode put $v=x'+i\omega x$. Since $v'=i\omega v-a$, at a common late proper time

$$
v(T)=-e^{i\omega T}\int_0^T a(t)e^{-i\omega t}\,dt.
$$

Compare $2a_0(t)$ with $a_0(t)+a_0(t-d)$. If the single response is nonzero, $v_B/v_A=(1+e^{-i\omega d})/2$ and $E_B/E_A=\cos^2(\omega d/2)$. This holds for finite pulses. At half a period the second pulse cancels the record. At a full period both histories produce the same mechanical state. Equality of recoil alone never guaranteed equality of position or of the outgoing radiation.

| Separation in proper time | 64 | 96 | 128 | 192 | 288 | 384 |
|---|---:|---:|---:|---:|---:|---:|
| Ideal ratio | .75 | .50 | .25 | 0 | .50 | 1 |
| Integrated unloaded ratio | .75 | .50 | .25 | 1.56 × 10⁻²⁵ | .50 | 1 |

A separate Fourier integral and the state checks gave a largest normalized discrepancy of $1.60\times10^{-10}$ or less. The incident waveform for the finite mirror is prepared in advance. The actual trajectory determines its own proper time.

## A material load shifts the cancellation

In the lumped reciprocal model the proof mass has rapidity $\xi$, extension $x$ and mass $m$. The face carries the spring potential. Its opposite force and the bead equations in the [protocol](protocol.md) transfer four-momentum. In the face frame the bead's momentum change is $m\cosh(\xi-\eta)\xi'=-m\omega^2x$. Its energy change in that instantaneous inertial frame is $-m\omega^2xx'$, cancelling the spring's increment. This model idealizes stress propagation.

Linearizing about small motion gives $x''=-\omega^2x-\eta'$ and $(1-m)\eta'=F+m\omega^2x$. Thus

$$
x''+\frac{\omega^2}{1-m}x=-\frac{F}{1-m}.
$$

After seeing the finite-load failure we [registered](loaded-forecast.md) a shorter half-period $192\sqrt{1-m}$. At $m=0.01$ the [results](observer-shift.json) were

| $g$ | Original half-period ratio | Shifted half-period ratio | Original full-period state gap | Shifted full-period gap |
|---:|---:|---:|---:|---:|
| 64 | 6.1662 × 10⁻⁵ | 3.2885 × 10⁻⁹ | 0.00030507 | 0.00000800 |
| 256 | 6.1678 × 10⁻⁵ | 3.2291 × 10⁻⁹ | 0.00030507 | 0.00000800 |

These are finite residuals. The delay specifies the design clock. Pulse distortion, recoil and the change to actual proper time remain. A second integration used proper time and recovered face momentum by subtraction. Six comparisons differed by at most $8.59\times10^{-10}$ in the normalized state and $1.29\times10^{-10}$ in the lab energy comparison. Both implementations came from this collaboration.

The missing and extra lobes at $g=64$ left nearly equal mechanical energies per mass (0.00004930 and 0.00004926) despite different incident energies. A scalar memory energy is a poor general counter. Their full states remain in the archive.

## The cost of retained energy

Let the returning and transmitted lab energies be $R,W$, and the change in invariant mass of the **whole** apparatus be $\Delta$. Sum the four-momenta, including relative motion, before computing invariant mass. For a freely moving apparatus initially at rest, all escaping waves collinear, no other channels and $M+2K-2W>0$,

$$
(M+\Delta)^2=(M-2R)(M+2K-2W).
$$

For $K>0$ set $R_0=MK/(M+2K)$. Subtraction gives the exact identity

$$
\frac{R_0-R}{R_0}
=\frac{\Delta}{K}\left(1+\frac{\Delta}{2M}\right)
+\frac{W(M+\Delta)^2}{MK(M+2K-2W)}.
$$

Dropping the nonnegative second term gives the proposed bound. At $g=256$ with both readers and one pulse, $\Delta=1.9586603\times10^{-6}$, the floor was 0.0001958662 and the actual fractional loss 0.0001962407. Across the completed loaded study the maximum normalized energy, momentum and identity errors were $1.67\times10^{-10}$, $1.25\times10^{-10}$ and $1.64\times10^{-10}$. No resolved shortfall occurred. A record can instead occupy degenerate states. This inequality prices added rest energy only.
