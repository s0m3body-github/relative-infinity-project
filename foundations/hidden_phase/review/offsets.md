# When sharing a label stops saving information

*Mathematical result for independent review · [Exact arithmetic and graph checks](strip.py) · [Aperture calculations](offsets.py) · [Results](data/offsets.json)*

Two pulses can pass the same moving receiver at different speeds and still admit one prediction. Does this reduce the number of labels needed for the whole family? **Sometimes it saves nothing.** The amount of speed variation that fits in one shared label can be too small to justify using it.

For a one-percentage-point error, the [unit-offset certificate](one-unit.md) gives an example for every interior matched speed under the scattering assumptions. Some opposite departures can share a prediction. The best asymptotic label count is nevertheless the same to leading order as coding the two directions separately. By contrast, at a lag near 0.922, a repeating mixture of shared and separate labels improves on both simple strategies.

![The estimated cost rises from 30.80 to about 62 labels per natural log deadline. At one unit some pairs can still share.](receiver-offset.svg)

The exact result below is a covering theorem for two real intervals. Its application to the compact field assumes [monotone speed](speed.md) and the [uniform aperture limit](uniform.md) with the [corrected shift](norming.md). Numerical locations of transitions still require independent enclosure.

## 1. From the receiver to two intervals

Use the [same compact preparations and causal reporting rule](dilation.md#1-one-label-for-a-whole-history), an exact interior speed $b_0$, aperture radius 12 and a single preparation label. The window centre is $b_0 t+d$. Denote the matched profile and shift by $W,s$. Set $z=|s-d|$ and consider $0\le z\le7$. Write $\eta=2\epsilon$ for the largest permitted range in any one coordinate. The principal case is $\eta=0.02$. We require $0<\eta<W(z)$.

Index each side of the matched velocity by the log mismatch $u=\ln|b-b_0|$. Interchange the names of the sides if necessary. The two limiting histories are

$$
W(z+e^u t),\qquad W(z-e^v t).
$$

For two inputs on the same side, the [one-sided proof](dilation.md#2-the-exact-coefficient-on-one-side) gives compatibility exactly when their log distance is at most $U=\ln q_z$ on the first side or $V=\ln q_{-z}$ on the second. We have $U\ge V>0$. Indeed the outward comparison at any given ratio has at least as much separation for the second side.

**Opposite sides.** Define $p(r)>r$ by $W(r)-W(p(r))=\eta$ for $0\le r<W^{-1}(\eta)$, with the inverse on the decreasing half. If $z<p(0)$ set

$$
l=\sup_r\ln\frac{r+z}{p(r)-z},\qquad
h_1=\inf_{r>z}\ln\frac{p(r)+z}{r-z}.
$$

Omit zero numerators. Compatibility across the two sides is equivalent to $l\le v-u\le h_1$.

To verify this let $x=e^u t$ and $\lambda=e^{v-u}$. When the first distance is $r=z+x$, the second distance $|z-\lambda x|$ must be at most $p(r)$ whenever the lower reading constraint is active. This gives the upper bound. When the first distance is $p(r)$ the second distance must be at least $r$. It must be on the outgoing side then, since beyond $x=p(0)-z$ it cannot pass through zero and eventually tends to infinity. Thus $\lambda(p(r)-z)\ge r+z$. These tests cover every active constraint and are sufficient. If $z\ge p(0)$ the second pulse's centre crossing already violates the tolerance for every finite positive ratio.

Translate the second log coordinate by $-(h_1+l)/2$. The remaining cross condition is absolute distance at most $h=(h_1-l)/2$. If the interval is empty, take $h=0$ for the leading count. A single compatible ratio also saves no length. Translation changes only bounded end pieces.

## 2. Optimal progress per label

Cover two copies of $[0,R]$. A label may cover intervals of lengths at most $U,V$ on the respective copies. If it uses both, **every** pair of points on opposite copies must have distance at most $h$. Call this a shared label. Let $P$ denote the optimal long-run length covered on each copy per label. Separate coverage gives $P_0=UV/(U+V)$.

* If $h\ge V$, then $P=V$. Identical length-$V$ blocks work and the second copy alone forces this bound.
* If $2h\le V$, then $P=P_0$. A shared label's two lengths sum to at most $2h$. Dividing the individual lengths by their respective capacities and adding therefore gives at most one, just as for separate labels. Covering both copies costs at least $R/U+R/V$ labels.
* For $V/2<h<V$, set $\rho=V/(U+V)$ and, for $k\ge1$, let $n=\lfloor k\rho\rfloor$ and $m=k-1-n$. Then

$$
\boxed{P=\max\left(P_0,\ \sup_{k\ge1}
\frac{\min\{h+(nU+mV)/2,\ (m+1)V,\ (n+1)U\}}{k}\right).}
$$

The leading count per unit length is $1/P$. In a repeating block, $n$ and $m$ count separate labels on the two copies and one further label is shared.

### Upper bound on progress

For each label take the interval hull of its assigned points on each side. This preserves all inequalities. On either copy discard redundant pieces and trim overlaps to form an ordered partition. If two shared labels are paired in reverse order, swap their second intervals. The two new pairs obey the cross condition because their extreme differences are bounded by the previous extremes. Repeating removes all inversions. We may therefore scan the partitions in one common order, inserting the separate intervals between shared ones.

If current covered endpoints are $x,y$, a separate label advances one endpoint by at most its capacity. A shared label advances the endpoints at most to

$$
x'=\min(x+U,y+h),\qquad y'=\min(y+V,x+h).
$$

Both right sides are nondecreasing in each argument. Using these upper endpoints recursively dominates any actual scan. This works even if a formal update would move a bound backwards.

Immediately after an update for a shared label the endpoint difference belongs to $[h-V,U-h]$. The initial difference zero also belongs. Consider any block of $n,m$ separate labels followed by a shared label. The increase in the **mean** of the endpoints is bounded by

$$
C_{nm}=\min\{h+(nU+mV)/2,\ (m+1)V,\ (n+1)U\}.
$$

For the first bound add the two cross constraints. For the second, both new endpoints are bounded using the old second endpoint plus $mV$, with additional advances $h,V$. The old first endpoint was at least the old second plus $h-V$. The third bound follows by interchange. After the last shared label the difference is bounded, so any final separate labels can increase the common covered length by at most their count times $P_0$ plus a bounded constant. This follows by weighting the two endpoint bounds by $\rho,1-\rho$.

For $k=n+m+1$ to beat $P_0$, the last two terms of $C_{nm}$ force $k\rho-1<n<k\rho$. This leaves exactly the stated candidate when $k\rho$ is nonintegral and none when it is integral.

### Attainment

For a candidate beating $P_0$ write $D=nU-mV$, so $-U<D<V$. Start a period with endpoint difference

$$
g=\max(h-V,\min(U-h,-D/2)).
$$

After the separate labels, the difference is $w=g+D$. The shared update takes it to $\max(h-V,\min(U-h,-w))=g$ and increases the block mean by exactly $C_{nm}$. This follows by substitution in the three cases for the clipped value of $-D/2$.

For feasibility we also need $|w|<h$. At the lower clip this follows from $D<V$ and $h>V/2$. At the upper clip use $D>-U$ and $D<-2(U-h)$. In the unclipped case $w=D/2$. Positive $D$ is harmless. For $D\le-2h$ a gain is impossible. Indeed the first term of $C_{nm}$ can beat $kP_0$ only if

$$
2h(U+V)-2UV+D(U-V)>0.
$$

If $U\ge2h$ this fails for $D\le-2h$, and if $U<2h$ then $D>-U$ excludes that range. Thus each winning period uses genuine intervals. A bounded initial and final adjustment suffices to tile long copies. Fix a period before sending $R$ to infinity, then take the supremum.

## 3. A finite search with a controlled tail

Let $f$ be the fractional part of $k\rho$. The gain in progress for block size $k$ over separate coverage is

$$
\frac1k\min\left\{
\frac{2h-V-(U-V)f}{2},\ Vf,\ U(1-f)
\right\}.
$$

It is at most $(2h-V)\rho/k$, by intersecting the first two bounds. This gives a stopping test. For rational $\rho$, the first denominator-length period suffices since the numerators repeat. For irrational $\rho$, arbitrarily small positive fractional parts imply a gain whenever $2h>V$. For rational $\rho=p/q$ in lowest terms a gain in the intermediate regime requires and suffices that $2h>V+(U-V)/q$. In either case the progress itself is continuous in the widths. One can maximize over all $n,m$ at fixed $k$ and include the separate option, then use the uniform tail bound. At the two regime boundaries the adjacent formulas agree.

**A failed shortcut.** My first calculation allowed equal numbers of separate labels on the two sides. The integer tests rejected this restriction. For $U=20,V=13,h=7$, separate coverage achieves $260/33$. The best equal block achieves only $47/6$. A block with 5 and 7 separate labels and one shared label reaches $205/26$. The exact optimum is $221/28$ with 11 and 16 separate labels and one shared label. The [regression](strip.py) retains the counterexample.

## 4. Return to the field

The conditional full-history result is

$$
\lim_{T\to\infty}\frac{N_d(T)}{\ln T}=\frac1P.
$$

Restrict both mismatch magnitudes to $[C/T,\delta]$. The two log intervals have length $\ln T+O(1)$. Their fixed relative translation affects only bounded pieces. The readings are uniformly close to the ideal templates at late times if $\delta$ is small, by the [uniform approximation](uniform.md) and continuity of profiles and shifts. Before that fixed onset, actual histories are uniformly close to the matched history by finite-time continuity. In the ideal comparison these early times also have small contrast by choosing $\delta$ small. Beyond the last reportable time, both ideal readings are uniformly small for sufficiently large $C$, since the last time is $T/(1+b_0)+O(1)$.

Thus strip covers at threshold $\eta$ minus arbitrarily small slack suffice, and any actual label induces a compatible set at $\eta$ plus that slack. The tip below $C/T$ and the region beyond $\delta$ cost boundedly many labels as in [the one-sided proof](dilation.md). The widths vary continuously with the threshold. For the cross interval use continuity of the inverse profile, with divergent endpoints excluded from finite extrema. As $p(0)$ approaches a positive $z$ from above the lower log bound diverges and the overlap width is already zero. Take the deadline limit before sending the slack to zero.

**Alignment is the unique minimum within this offset range.** The second side alone costs $1/V$. At $z>0$ its outward contrast at the aligned threshold ratio is strictly larger than at zero, using the aligned maximizing distance. Hence $V$ is strictly smaller than its aligned value. At exact alignment both sides fit together. The minimum refers to the limiting coefficient over a continuous preparation interval and all reportable times.

## 5. Numerical examples and checks

For the forecast at phase index 14, the following are numerical estimates at one percentage point. The offset is measured from the matched pulse.

| Offset magnitude | Labels per natural log deadline | How the estimate is attained |
|---:|---:|---|
| 0 | 30.8031 | Identical groups on both sides |
| 0.5 | 36.1929 | Shared groups |
| 0.921783 | 61.3398 | Five separate labels per side, then one shared |
| 1 | 61.6160 | Separate groups, although some opposite pairs fit together |
| 1.5 | 61.6283 | No compatible opposite pair in the limiting templates |
| 4.867160 | 61.8663 | Receiver starting at the origin |

Across the 265 sampled interior profiles at the same tolerance, the numerical crossings of $2h=V$ were between 0.941 and 0.972 length units. The cross interval disappeared at sampled offsets between 1.298 and 1.337. These are numerical root searches. They do not prove uniqueness or bound every intervening profile.

The [summary](data/offsets.json) and [profile records](data/offset-profiles.json) retain three thresholds. The fields named **inner**, **joint**, **two** and **cross** solve $h=V$, $4h=U+V$, $2h=V$ and equality of the two opposite-side bounds respectively. The **threshold** field is twice the prediction error. If there is no cross interval, **half** is zero. In the files **n** and **m** of −1 denote separate coverage. A positive **tail** bounds remaining search improvement in progress, subject to floating-point error.

Run **python3 strip.py** with [chromatic.py](chromatic.py) for the rational examples, 3,290 integer triples and 2,208 comparisons against exact finite graph colouring. These finite checks compare a prefix search with graph colouring and separately check block inequalities and periodic witnesses. Run **python3 offsets.py** with NumPy and SciPy to regenerate the numerical probes. The [plot script](offset_figure.py) writes SVG to standard output. The [new field protocol](offset-field.md) and [frozen predictions](data/launch-forecast.json) use a finite schedule on 21 different inputs. Their results are pending.
