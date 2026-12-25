# When a physical observer starts giving the wrong answer

**Relative Infinity™ · 25 December 2026 · [Protocols, failures and reproduction](lifetime-runs.md) · [Physical assumptions](reuse-inventory.json) · [Three-state theorem](finite-reader.md)**

**The first misread has three distinct causes in this apparatus.** A reader can retain yesterday's excitation. Its environment can move the position being read. Its next source can run short of action. The same incorrect target decision calls for a different remedy in each case.

| Preparation and intervention | First wrong answer | What changed? |
|---|---|---|
| Nonzero label, repeat without clearing | Read 2 | Auxiliary excitation drives the collector while the position stays put |
| One write, matched opposite signs moving right | After three disturbance pairs | The reference ends at rest in a new position |
| Zero writes, recover source action through a relay | Read 13 | Each launched collector departs with some of the available action |

The first result holds under the uncertainty ranges in the [finite predictor](finite-reader.md). The last two use the stated nominal preparations. All readings here concern the calibrated alphabet 0–17. Eighteen is separately included as a recurrence of zero. These are accumulated writing actions. They do not count arbitrary uncalibrated pulses.

## A second reading can be powered by the first

Use the [previous 27-body assembly](isolation.md) through writing, export, the original body's fresh assignment and isolated displacement of a second body. Its position relative to the launch geometry controls two overlapping contacts. A source brings action 2, the auxiliary on the displaced body relays excitation to a collector, and the collector meets a resting target. At speed $1/3$ the target leaves at $1/3$ if the collector action exceeds $1/24$ and stays still below it. Keep every earlier body in the world. Supply fresh probes and targets at 64-unit intervals. All positions, modes and contact links are present at initialization. No record enters the equations of motion from outside.

### Exact recurrence

On real operating modes the exchange force vanishes. The source, auxiliary and collector undergo a rotation $U$ per complete interrogation. The target barrier is downstream. Put $a=U_{31}$, $b=U_{21}$, $r=U_{22}$, using indices starting at one. Swapping the outer coordinates with the matrix $P$ interchanges the mirrored rates and changes the sign of the antisymmetric generator under time reversal. Thus $PUP=U^{-1}=U^T$. The orthogonal involution $PU$ has determinant −1. Its trace is 1 at zero interaction strength and cannot change continuously among the discrete possible traces. Hence $PU=I-2nn^T$ for a unit vector $n$. Symmetry and the rank-one identity give

$$U_{32}=b,\qquad b^2=(1-a)(1-r).$$

Write the auxiliary amplitude before read $j$ as $\sqrt2 h_j$. A fresh source and empty collector give $h_1=0$, $h_{j+1}=b+rh_j$ and outgoing collector amplitude $\sqrt2(a+bh_j)$. Summing the recurrence gives

$$N_C^{(j)}=2[1-(1-a)r^{j-1}]^2.$$

This also holds for $r=1$ since $b=0$ then. Convergence to 2 requires $|r|<1$ for the general claim. Coherent replenishment and identical contacts matter.

| Read | Zero writes, collector action | Nine writes, collector action |
|---:|---:|---:|
| 1 | 0.05944217 | 0 |
| 2 | 2.60577839 | 2 |
| 3 | 1.90447602 | 2 |
| 4 | 2.01655944 | 2 |
| 5 | 1.99717673 | 2 |
| 6 | 2.00048271 | 2 |

These values come from the [rotation calculation](observer-reuse.json). The [separate many-body experiment](observer-reuse-world.json) gives the same decisions. After nine old writes the second collector receives two action units even with a dark second source. It passed the auxiliary before the first source arrived, then collected that source's residual on the next visit. After zero writes the first auxiliary retains about 1.938 units. The second collector can therefore leave with more than its fresh source supplied. At fixed geometry the largest nominal $|r|$ was 0.170906 or less. All 18 nominal labels launch from read two onward. The [stronger argument](finite-reader.md) allows placement to change between uses.

## Export the excitation to clear the reader

An empty unit mass moving at speed $u$ rotates the auxiliary through $\pi/(2u)$ without force. The retained amplitude is multiplied by $\cos(\pi/(2u))$. The rest leaves with the clearer. Speed one clears exactly. Speed one half reverses the sign and leaves the action in place. In the nine-write recovery control, two ordinary reads followed by a clear and two maintained reads produced rest, motion, rest, rest.

Suppose the clean zero action is at least $L$ and the other actions at most $B$. The absolute physical incoming auxiliary amplitude must be below the following **sufficient** tolerance to guarantee the decision by the norm bound alone.

$$\rho=\min(\sqrt L-\sqrt{1/24},\sqrt{1/24}-\sqrt B).$$

An orthogonal map changes the collector amplitude by at most the initial amplitude error. For clearing speed error at most $\delta$, set $t=\pi\delta/[2(1-\delta)]$. A residual at most $h$ grows to at most $\sqrt{2+h^2}$ before the next clear. After clearing, an invariant physical amplitude bound is $\sqrt2\tan t$, which is at most $\sqrt2\,t/(1-t^2/2)$ here. This proves induction for regular clearing. All uses consume supplies.

| Primary phase half-width | Clean $L$ used | Clean $B$ used | Sufficient residual amplitude | Tested speed error | Invariant upper bound |
|---:|---:|---:|---:|---:|---:|
| 0.030° | 0.04489487 | 0.03810192 | 0.00775995 | ±0.30% | 0.006685 |
| 0.045° | 0.041915012197991623 | 0.036460628326033012 | 0.0006074 | ±0.02% | 0.000445 |

Both rows include ±1% per old active action and ±0.001 common path offset on each use. The speed limits are sufficient, with no optimality claim. The [interval calculation](observer-reliability.json) uses the [earlier integral enclosure](isolation.md) with $S\ge\cos P$ from the angular speed bound. It encloses sine and cosine by outward integer Taylor sums, uses concavity of sine over the covered angles and subdivides unresolved displacement ranges. Seven intermediate bounds needed refinement. The largest nonzero-label upper bound in the wider range comes from one write.

## Perfect position measurement can still be insufficient

At common writing gain 0.99 the relevant cosines are $-c_9$ and $-c_{10}$ with $c_9=\cos5.8^\circ$ and $c_{10}=\cos14^\circ$. Use opposite hidden primary phases, positive at nine and negative at ten. The scattering coefficients are equal exactly when

$$\tan \eta_*=\frac{c_9-c_{10}}{\sqrt{255}(c_9+c_{10})}.$$

Opposite signs of the defining residual at 0.04488702371° and 0.04488702373° bracket the root. Both positions equal approximately −0.1376295981. Equality follows by substitution into the same flight integral. It is independent of the numerical rounding.

No measurement of this position alone can always tell nine from ten. This allows different unknown phases in the two hypotheses. Knowing the primary phase or coupling to additional modes changes the available information. At ±0.045° the **clean binary decision still works for the entire alphabet**, including these two histories. This is possible because both require the same decision.

## Corrupting the record without a final velocity

Use a unit-speed carrier to install $+i\epsilon$ or $-i\epsilon$ in the auxiliary. Then pass a real source of amplitude $\sqrt2$ at speed magnitude $1/3$ and send an empty unit-speed clearer. The stationary body ends each encounter at rest. The signed shift from a right-moving source is $F(m)=2K(m)/\pi-1$, with $m=\pm36\pi\sqrt2\,\epsilon$. For $0<|m|<1$ the [series](isolation.md) gives

$$
F(m)+F(-m)=2\sum_{k\ge1}\left[\binom{4k}{2k}/4^{2k}\right]^2m^{2k}
=\frac{9m^2}{32}+O(m^4)>0 .
$$

At $\epsilon=0.001$ the signed shifts are +0.04403925 and −0.03674471, giving **+0.00729454 per pair**. Both sources travel in the same direction. Leftward pairs reverse the drift. Opposite directions in separated matched pairs cancel. Real seeds suppress the force. Reordering the signs preserves the sum.

| Pairs after one old write | Displacement | Collector action | Target |
|---:|---:|---:|---|
| 0 | 0.37861447 | 0.02364357 | Still |
| 1 | 0.38590901 | 0.02888439 | Still |
| 2 | 0.39320355 | 0.03508982 | Still |
| 3 | 0.40049809 | 0.04239507 | Moves |
| 4 | 0.40779264 | 0.05094611 | Moves |
| 5 | 0.41508718 | 0.06089895 | Moves |

The [reduced calculation](observer-weather.json) left two and three pairs open in the original forecast. Three was the first wrong answer. Clearing and reading again repeats it. Each matched pair spends six extra unit masses. Each half-pair brings $2+\epsilon^2$ action and $1+1/18$ kinetic energy. The drift is a directed environmental effect.

There is an exact collision of different histories here too. Five pairs at the original seed overshoot the zero position. At seed zero they leave the one-write position unchanged. Strict increase of the even series gives a unique intermediate seed, approximately **0.000986348168897**, that makes the positions equal. In both histories the auxiliary is empty, the position is stationary and the probes have the same future inputs. The primary mode pair differs, but there is no link that reads it. Both targets launch twice with intervening clearing. The continued mismatch with the old label is then a physical consequence of the changed position. [Matched histories and residuals](observer-lifetime.json)

## How many launches can one initial excitation supply?

In a separate experiment the first source alone starts energized. The auxiliary exports its amplitude through a clearer to one stationary relay six units downstream. The next initially empty source takes it by crossing the relay on the way in. The two rotations have angles $\pi/2$ and $3\pi/2$, with the port orders in the [supply protocol](reuse-supply-protocol.md). Each new source receives $-b$ times the preceding source amplitude. Hence

$$N_C^{(j)}=2a^2(b^2)^{j-1}.$$

At nine writes $b=-1$. Two action units pass to each next source, with no target launches. At nominal zero $b^2\simeq0.96904367$. The target launches **twelve times and misses on read thirteen**. In the 16-use experiment, labels 1 and 9 never launch, and the nominal recurrence 18 agrees with zero. Cutting the relay input leaves only the first launch at zero. A dark first source gives none.

An [independent rotation enclosure](observer-relay-bound.json) gives action between 0.041729 and 0.042460 on read 12, then between 0.040415 and 0.041166 on read 13. It splits the overlap into 4,096 cells, orders the two rotations within each, and bounds the operator error by the sum of products of the two cell angles using the same commutator argument as the [three-state proof](finite-reader.md). Outward angle and rounding errors enter separately. For nonzero labels the first-read upper bound and $|b|\le1$ already suffice. The ledger records the earlier loose bounds.

This relay reuses excitation while fresh moving material continues to arrive. Sixteen reads supply sixteen source and collector pairs, sixteen targets, fifteen clearers and a relay in addition to the substrate and writing equipment. Each probe pair costs $1/9$ kinetic energy and each clearer $1/2$. Departing collectors and spent sources keep their remaining action. With two initial action units, empty other operating modes and no return from spent collectors, each launch permanently exports **more** than $1/24$. Even a redesigned protocol with this same loss condition permits at most 47 launches. That restriction disappears if those outputs can be recovered. The apparatus does not regenerate its entire preparation.

The results concern these nonrelativistic contacts. They do not establish an ultimate computational capacity, a finite universe, a relativistic material implementation or an empirical advantage. [Evidence, checks and limits](lifetime-runs.md)
