# Resolving a signed preparation grid

Independent AI-internal pencil review by OpenAI Codex (AI), 25 December 2026. I used the supplied map and the pulse equations from my earlier derivations in this conversation. I consulted no other work or results and used no computational tests.

## Result for the calibrated map

Let $0=p_0<p_1<\cdots<p_M=1$, $M\ge2$. Include both signs of $h=\pm\sqrt{p(1-p)}$ at each interior occupation. There are $2M$ distinct labels. Use $\|(X,Y)\|_\infty=\max(|X|,|Y|)$ and $Z=(-ph,p^2)$. The largest possible minimum distance $D_M$ satisfies
$$
\boxed{\displaystyle D_M=\frac{7\sqrt7}{16M}-O(M^{-3}),\qquad D_M<\frac{7\sqrt7}{16M}.}
$$
Equal successive **chord distances** on one branch give the unique optimal occupations for every $M$. Equal **arc lengths** give a simpler asymptotically optimal construction. Both improve on the $M^{-3/2}$ scale of equally spaced occupations.

### Why only adjacent distances matter

Write $\gamma(p)=(x,y)=(p^{3/2}\sqrt{1-p},p^2)$ and $d(p,q)=\|\gamma(q)-\gamma(p)\|_\infty$. At different occupations using opposite signs replaces $|x(q)-x(p)|$ by $x(q)+x(p)$, so cannot reduce the distance. At a single interior occupation,
$$
2x(p)\ \ge\ \min\{d(0,p),d(p,1)\}.
$$
Indeed $p^2\le2x$ for $p\le4/5$. For $p\ge4/5$, $(1-p)(1+p)^2\le4p^3$, hence $1-p^2\le2x$.

Every proper subinterval of $[p,q]$ has strictly smaller chord distance. This is immediate when $x$ is monotone. For intervals straddling its maximum at $3/4$, put
$$
a_-=(5-\sqrt7)/8,\qquad a_+=(5+\sqrt7)/8 .
$$
On $[a_-,a_+]$, $|dx/dy|=|3-4p|/(4\sqrt{p(1-p)})\le1$, so vertical distance controls all chords there. A straddling interval extending outside this region has vertical span at least $(5\sqrt7-2)/32$, strictly larger than $\max x=3\sqrt3/16$. Every subinterval then has horizontal span below the full distance, and a proper one also has smaller vertical span. This proves strict nesting. Together these facts reduce the full minimum to $\min_i d(p_{i-1},p_i)$.

### Exact construction and proof

For a trial distance $\delta$, start at zero and repeatedly solve $d(p_i,p_{i+1})=\delta$ for the next larger occupation. Each scalar solve is strictly monotone. If any step cannot fit before or at 1, the trial fails. If all $M$ steps fit, moving the last point to 1 is allowed. Bisect $\delta$ to the threshold. Strict nesting makes the greedy points the earliest possible for any feasible spacing.

For existence and uniqueness, let $D_j(v)$ be the optimum for $j$ intervals of one branch on $[0,v]$. Then $D_1(v)=d(0,v)$ and
$$
D_j(v)=\max_{0\le u\le v}\min\{D_{j-1}(u),d(u,v)\}.
$$
Inductively the two arguments are continuous, the first strictly increasing in $u$, the second strictly decreasing. Their unique intersection gives the optimum and moves strictly right as $v$ increases. Thus $D_j(v)$ is continuous and strictly increasing, and every interval at the optimum has equal chord distance. Take $v=1$.

### Arc length and the leading constant

The max-norm speed is $\max(|x'|,y')$. Its dominant signed coordinates are $x,y,-x$ in order, switching at $a_-,a_+$. Define
$$
s(p)=
\begin{cases}
x(p),&p\le a_-,\\
x(a_-)+p^2-a_-^2,&a_-\le p\le a_+,\\
L-x(p),&p\ge a_+,
\end{cases}
\qquad L=x(a_-)+a_+^2-a_-^2+x(a_+)=\frac{7\sqrt7}{16}.
$$
The three lengths are $(2\sqrt7-1)/32,\ 5\sqrt7/16,\ (2\sqrt7+1)/32$. The sum of adjacent distances cannot exceed $L$. Equality in the bound $D_M\le L/M$ would require equally spaced arc nodes and no chord crossing a switch in its interior, since no single signed coordinate realizes the full length across a switch. But $s(a_-)/L=1/7-1/(14\sqrt7)$ is irrational.

For the simple construction take $p_i=s^{-1}(iL/M)$, using monotone inversion of $x$ on each end piece. All but at most two distances equal $L/M$. On either side of a switch the tangent in arc coordinates approaches the same vector with bounded one-sided derivative. A crossing interval of length $\ell$ loses at most $O(\ell^2)$ in chord distance. Thus this explicit construction has minimum at least $L/M-O(M^{-2})$. Its first nonzero occupation is asymptotic to $(L/M)^{2/3}$ and $1-p_{M-1}\sim(L/M)^2$. Uniform vertical spacing $p_i=\sqrt{i/M}$ is another simple guarantee of at least $1/M$.

For the exact optimum every crossing interval has length at most $2D_M$ since each side has length equal to its own subchord distance. An optimal interval cannot cross both switches since their vertical distance exceeds $L/2$. Only the crossing intervals lose any length, so $0<L-MD_M=O(D_M^2)$. This proves the claimed order.

One can sharpen the loss. Put $r_\pm=s(a_\pm)/L$, $c(p)=(3-2p)/(32p[p(1-p)]^{3/2})$, and let $\|z\|_{\mathbb Z}$ denote distance to the nearest integer. Then
$$
D_M=\frac{L}{M}-\frac{L^2}{M^3}
\sum_{\nu\in\{-,+\}}c(a_\nu)\|M r_\nu\|_{\mathbb Z}^2+O(M^{-4}).
$$
Indeed $c=\tfrac12|d^2x/dy^2|$ at either switch. Orient the horizontal coordinate to increase locally. The two increasing coordinates there have relative slope 1, so their inverse functions have the same absolute second derivative. With left and right arc lengths $u,v$, the two coordinate deficits from $u+v$ are $cu^2+O(u^3)$ and $cv^2+O(v^3)$ in some order. The chord loses the smaller deficit. Optimal arc nodes differ from $iL/M$ by $O(M^{-2})$ uniformly, by the total-loss bound just proved. The distance from a switch to its nearest node is consequently $(L/M)\|Mr_\nu\|_{\mathbb Z}+O(M^{-2})$. Substituting and dividing total loss by $M$ gives the formula.
## What changes if the coupling is hidden

Suppose the measured vector after known scale factors are removed is $W=\lambda Z$, with a positive gain. For two predictions constrained to have the **same** gain the distance simply scales by $\lambda$. If a single reading must determine the preparation while $\lambda\in[l,u]$, $0<l<u<\infty$, the competing hypotheses may instead assign different gains. The relevant distance is the minimum between their two radial segments. Write $D_M^{\rm seg}$ for the optimum minimum of these distances. For every fixed interval of positive width,
$$
\boxed{\displaystyle \lim_{M\to\infty}M D_M^{\rm seg}=l\frac{\pi-1}{4}.}
$$
The gain is a nuisance parameter here. Separating every possible real gain as a distinct label with a positive minimum gap is impossible.

### Radial segments and a second constructive grid

On the positive branch use the direction coordinate $t$ and scale $H$,
$$
t=\frac{\sqrt p}{\sqrt p+\sqrt{1-p}},\qquad
p=\frac{t^2}{t^2+(1-t)^2},\qquad
\gamma=H(t)(1-t,t),\qquad H(t)=\frac{t^3}{[t^2+(1-t)^2]^2}.
$$
At zero use $t=0$. For $t_i<t_j$, set $H_i=H(t_i)$. The distance between segments is at least
$$
l\max(H_i,H_j)(t_j-t_i).
$$
Take the dot product of the difference with $(t_i,-(1-t_i))$, of dual norm 1, and repeat with $t_j$. Opposite signs of the horizontal coordinate cannot decrease this bound. For matching signs and positive $H_i,H_j$ the bound is **attained** whenever $\max(H_i,H_j)/\min(H_i,H_j)\le u/l$. Choose both radial scales equal to $l\max(H_i,H_j)$.

Set $B(t)=\int_0^t H(v)\,dv$. The substitution $z=2v-1$ gives
$$
B(1)=\tfrac14\int_{-1}^1\frac{1+3z^2}{(1+z^2)^2}\,dz
=\frac{\pi-1}{4}=:L_b .
$$
Choose $B(t_i)=iL_b/M$ and invert for $p_i$. To check the lower bound for **all** pairs, $H$ increases to its sole maximum at $t_*=(\sqrt7-1)/2$ and then decreases to 1. On a monotone interval the larger endpoint value times the width bounds its integral from above. For an interval spanning the maximum, the larger endpoint value is at least 1. If its width is at least $L_b/M$, the desired bound follows directly. Otherwise the deficit against the integral is $O(M^{-3})$ by bounded second derivative and $H'(t_*)=0$. At an interior node the conjugate gap is $2lH(t_i)(1-t_i)$. For $t_i\le2/3$ this is at least $l B(t_i)$, and for $t_i\ge t_*$ it is at least $2l[B(1)-B(t_i)]$. Between those ranges it is bounded away from zero. This proves a minimum at least $lL_b/M-O(M^{-3})$ for large $M$.

For the upper bound first note $D_M^{\rm seg}\le lL/M$ by taking gain $l$ throughout. Cut off $[0,\eta]$ in the $t$ coordinate. The adjacent gaps there sum to at most $l$ times the original branch length on that piece. Partition $[\eta,1]$ into finitely many bins with $\sup H/\inf H\le u/l$ on each. Within a bin the exact segment formula bounds the sum of adjacent gaps by $l(\sup H)$ times the bin width. Only finitely many intervals cross bin boundaries. Charge each such interval just the minimum gap, which is $O(1/M)$. Taking the large-$M$ upper limit of $M D_M^{\rm seg}$, then refining the partition and sending $\eta$ to zero, gives $lL_b$.

### Distinctions and counterexamples

* The calibrated optimal grid can lose even the $1/M$ rate with hidden interval gain. On its first arc, at any fixed positive index $j$, $x_j\sim jL/M$, $H_j\sim jL/M$ and $t_j=O(M^{-1/3})$. Choose a fixed $j$ with $(j+1)/j<u/l$. The equal-radius construction then makes the distance of these neighbours $O(M^{-4/3})$.
* For a **fixed finite set** of possible positive gains with minimum $l$, the sharp asymptotic constant is instead $lL$. Exclude $(0,\eta)$ from the positive occupations and distribute the $M$ positive nodes by equal arc length on $[\eta,1]$. Curves of distinct gains on this compact piece are disjoint because each nonzero direction fixes the occupation. Their mutual distances and distances from zero are positive. For a common gain the adjacent-distance proof applies with zero included. Let $M$ increase and then $\eta$ decrease to zero. This also explains why the interval result is not uniform as its width tends to zero.
* If gain zero is allowed, every preparation can give zero. If gains approach zero, no positive uniform absolute tolerance survives. At positive gain and nonzero $W=(X,Y)$, exact recovery gives $p=Y^2/(X^2+Y^2)$, $h=-pX/Y$, $\lambda=Y/p^2$. Gain at $p=0$ is unidentifiable. Measuring only $Y$ merges conjugates and confounds $(p,\lambda)=(1/2,1/3)$ and $(1,1/12)$.

## Transfer to a physical time sample

Use $\tau>0$ for elapsed time. Identify a complex reading with its real and imaginary coordinates. Suppose the control-subtracted reading is $K\tau^\nu F_\tau$, where $K$ is a known nonzero real constant and $F_\tau=W+E_\tau$. The calibrated case can absorb the known gain into $K$. Two different guarantees are useful.

1. If all that is certified is $\sup\|E_\tau\|_\infty\le e(\tau)$, a limiting grid gap $G$ gives a normalized finite-time gap at least $G-2e(\tau)$. To retain its leading constant by this argument, take $M e(\tau)\to0$. A uniform error estimate alone permits complete collapse near zero. For example $F_\tau(W)=[1-\chi(\|W\|_2^2/\tau^2)]W$ with smooth $\chi$ equal to 1 near zero and 0 beyond 1 has error $O(\tau)$ but merges a neighbourhood of labels at each positive time.
2. If for every competing pair
$$
\|E_\tau(W_1)-E_\tau(W_2)\|_\infty\le C_0\tau\|W_1-W_2\|_\infty,
$$
then all gaps, including the infima over hidden gains, are between $1-C_0\tau$ and $1+C_0\tau$ times their limiting values. A fixed sufficiently short interval now works for **all** $M$. The leading asymptotic constant transfers in the joint limit $\tau\to0$, $M\to\infty$ without prescribing their relative rates. This statement concerns the actual finite-time predictions. Using an uncorrected limiting decoder also requires budgeting its bias.

### Why the coherent pulse permits the stronger estimate

For the earlier real rotation by $b$ with $0<|b|<\pi/4$, let $U,V$ denote summed directional fields at zero, $D=|U_a(0)|^2$, and use the same pulse for the control. Immediately after the pulse $J_2=2pD\sin(2b)$. The opposite projected terms in the two logarithmic derivatives contribute $\pm i\lambda J_2(p+i h)$. Thus for $\Delta\log(U/V)$ on a continuous branch the leading vector is $K\tau^\nu W$ with $K=4D\sin(2b)$ and $\nu=1$. The argument below also applies to a higher-order onset if its leading coefficient and smoothness have been established separately.

Assume uniformly smooth short-time solutions and parameter derivatives up to the Taylor order needed, and both ports bounded away from zero. Divide each component by its initial multiplier, continuing the resulting equations to zero weight. The independent real arguments of the normalized system can be taken as $p$ and $z=\lambda p$. The total densities use weights $1-p,p$ and the projected potential uses $z$ times the normalized channel-2 current. Extend these arguments independently over a compact rectangle for the smoothness argument.

At $z=0$ both channels equal the control. At $p=0$ the first channel equals the control for all $z$. Therefore the first channel's deviation has a factor $pz$ and the channel difference has a factor $z$, with smooth quotients by integration of parameter derivatives. The coherent sum uses weights $1-p-i h,p+i h$. Its deviation in each port has the exact form $X A+Y B$, where
$$
X=-z h,\quad Y=p z,\quad A=A(p,z,\tau),\quad B=B(p,z,\tau).
$$
This form survives taking the local logarithm relative to the control. For instance, average the two signs to obtain the even part and use $X^2=z(1-p)Y$. The odd part has a factor $X$. Equivalently, integrate the rational logarithmic derivative, multiplying its denominator by the expression with $X$ reversed. The remaining coefficients are smooth in $p,z$. Taylor expansion with integral remainder therefore yields
$$
E_\tau=\tau[X A_\tau(p,z)+Y B_\tau(p,z)]
$$
with uniformly bounded $C^1$ coefficients. This step requires more than a Taylor estimate at each fixed label.

To see why it suffices even for different gains, write $r_i=\|W_i\|_2$, $d=\|W_i-W_j\|_2$ and choose $Y_i\le Y_j$. For nonzero labels $p=Y^2/r^2$ and $z=r^2/Y$. Normalizing the vectors gives $r_i|p_i-p_j|\le4d$. Also
$$
r_i|z_i-z_j|
\le \frac{r_i(r_i+r_j)}{Y_j}d+\frac{r_i z_i}{Y_j}d
\le 3u\,d .
$$
Indeed $r_i^2/Y_j\le z_i$, $r_i r_j/Y_j\le\sqrt{z_i z_j}$ and $r_i z_i/Y_i=\lambda_i\sqrt{p_i}$. Subtract the two remainder formulas, weighting coefficient differences by $X_i,Y_i$. These bounds and $d\le\sqrt2\|W_i-W_j\|_\infty$ prove the stronger estimate. If one vector is zero, bounded coefficients suffice directly.

With closed additive errors of radius $\epsilon$ per raw coordinate after control subtraction, a sufficient condition for unique decoding with the finite-time model is
$$
2\epsilon<|K|\tau^\nu(1-C_0\tau)G .
$$
The exact threshold uses the actual minimum raw gap. At half that gap a closest pair has a common midpoint. No numerical value of $C_0$ or usable sampling time follows from smoothness alone. A finite aperture, time averaging, or an uncertain control must be included in the observed map or error bound. In particular a receiver coupled only through component-summed **densities or bilinears** is invariant under reversal of $h$ in the normalized vector model. It has zero signed gap regardless of the grid. The positive constants above require access to the complex directional sums or an equivalent phase-sensitive measurement.
