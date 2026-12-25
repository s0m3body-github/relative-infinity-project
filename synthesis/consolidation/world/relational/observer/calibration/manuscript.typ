#set document(title: "How Much Calibration Information Can Waiting Replace?", author: "Relative Infinity research programme")
#let ink = rgb("#152b41")
#let teal = rgb("#006963")
#let grey = rgb("#485965")
#let fog = rgb("#eaf3f1")
#let lab(a) = text(font:"DejaVu Sans",size:8pt,weight:"bold",fill:teal,tracking:.55pt,a)
#let hairline() = line(length:100%,stroke:.5pt+rgb("#a4b9b9"))
#set page(paper:"a4",margin:(x:23mm,top:21mm,bottom:22mm),
  header:context [#lab("RELATIVE INFINITY™") #h(1fr) #text(size:9pt,fill:grey)[Physical resources of prediction  /  Working paper]],
  footer:context [#hairline()#v(2pt)#text(8.7pt,fill:grey)[25 December 2026    /    Draft for independent review]#h(1fr)#counter(page).display("1 / 1",both:true)])
#set text(font:"Libertinus Serif",size:11.2pt,fill:ink,lang:"en")
#set par(justify:true,leading:.60em,spacing:.80em)
#set heading(numbering:"1.")
#show heading.where(level:1):it=>block(above:4pt,below:12pt)[#text(20pt,weight:"bold")[#counter(heading).display() #it.body]]
#let sub(s) = block(above:10pt,below:4pt)[#text(13pt,fill:teal,weight:"bold",s)]
#let claim(tag,body) = block(width:100%,fill:fog,inset:10pt,above:9pt,below:9pt,breakable:false)[#lab(tag)#v(5pt)#body]
#let note(body) = block(above:6pt,below:4pt)[#set text(size:9.6pt,fill:grey);#body]
#let tab(n,..items)=block(width:100%,above:9pt,below:6pt)[#set text(size:10pt)
#table(columns:n,align:(i,j)=>if i==0 {left} else {center+horizon},inset:(x:5pt,y:4pt),stroke:none,
fill:(i,j)=>if j==0 {rgb("#dcebe9")} else if calc.odd(j) {rgb("#f3f6f7")},..items)]
#let citekey(a) = text(9pt,fill:teal)[#box[\[#a\]]]
#let code(x) = text(size:9pt,raw(x))
#v(3mm)
#text(size:28pt,weight:"bold")[How Much Calibration Information Can Waiting Replace?]
#v(2pt)
#text(size:16pt,fill:teal)[A Hamiltonian Model of Measurement, Predictive Memory and Physical Information Acquisition]
#v(8pt)
#hairline()
#note[Relative Infinity™ research programme · Research direction and originating proposals by Martin Hajduch. Human authorship and verification pending. This is a working manuscript for technical review.]
#sub("Abstract")
A calibrated device must predict whether a target will move after an unknown number of identical writes. The only fresh evidence for initialization is a snapshot of a bank of mechanical probes and one supplementary message. We determine how many different messages suffice in the worst case and how many states must remain available when initialization ends.

For a fixed launch arc and uncertain constant increment, a horizon of $H$ writes gives $Theta(H^2)$ initial response strings and $Theta(H^3)$ mutually necessary predictive states. For a rational catalogue of denominator at most $Q$, we derive the cost of the missing input from equal-mass scattering in a compact potential. With sample uncertainty $delta$, independently unknown threshold tolerances $rho$, fixed velocity error and time $T$ from contact entry, the minimum supplementary alphabet has order
$ 1+Q^2 (delta+rho+exp(-lambda_0 T)). $
Here $lambda_0$ is the slowest critical rate in the nominal range. We exhibit a code and a family of indistinguishable histories giving matching orders. A certified example needs no extra message before its slowest collisions end. A small uncertainty in the fabricated speeds reverses that conclusion at the same deadline.

#claim("THE EXPERIMENT IN ONE LINE")[At 353 possible gains the initial supplementary message falls from nine bits to zero by time ten on the nominal instrument. The initialized machine still needs eighteen bits. The parallel bank uses 705 prepared bodies and simultaneous access to 352 velocities.]
#sub("Scope")
All results are mathematical or computational. We supply the dynamics, a laboratory time standard, the apparatus and a zero-error task. We do not infer a universal information rate, priority over all previous work, or an experimental discovery. The paper ends at the decoder input and the mathematical machine it initializes. Physically collecting the records is a separate problem.
#note[Keywords  /  zero-error side information, Hamiltonian scattering, finite-state prediction, measurement time, instrument accuracy]
#pagebreak()
= What does the predictor receive?

A fixed but unknown gain $w in [0.99,1.01]$ is chosen once. The source of a question first permits calibration. It then supplies identical letters W and finally STOP, after any number $n$ from zero through $H$. There is no clock, free count or continuing read access. The answer is a bit $Y_w(n)$. The predictor is deterministic and time homogeneous. A transition table may be designed for the known horizon.

#sub("A mechanical source of the bit")
Use a one-dimensional laboratory with dimensionless units. For a complex canonical pair $a_i=(q_i+i p_i)/sqrt(2)$ define $C=|a_1|^2-|a_2|^2$ and $J=2 "Im"(a_1^ast a_2)$. In the common rotating frame, the write Hamiltonian is $(pi/9) C_"in" J_"rec" W(r)$, with $W(r)=cos^2(pi r/2)$ on $|r|<1$ and zero elsewhere. Free translation is quadratic. Real receiving pairs remain real, so $J=0$ and the reciprocal force and input phase shift vanish on these initial data. The Hamilton equations rotate the receiver by $(pi/9)C_"in"$ at unit relative speed since $integral W(r) dif r=1$.

Start a stationary unit-action pair at angle $-2 degree$. Let each incoming writer have $C_"in"=w/2$. Assume distinct, separated writes with no other contacts. One full contact adds $10 w$ degrees. The second population is $P=sin^2((20 n w-4 ) degree/2)$. Freeze the following launch observable for a known real $10.41070<beta<10.41078$, in degrees.
$ Y_w(n) = bold(1){ "dist"_360 (20 n w,4) < beta }. $
Here the distance is the shorter angle on the circle, in degrees. To realize the strict rule use the *first* population $1-P$ as a repulsive coefficient $2(1-P)/3$ multiplying $W$. Send a driver of unit relative speed at the stationary pair. Give both equal mass $8 cos^2(beta degree/2)/3$. Reflection exchanges velocities. Count a launch if the initially stationary body's limiting speed exceeds $3/4$. At equality it tends to $1/2$ and the particles never separate. The terminal observable uses a limit, with no uniform bound on terminal latency.

#sub("Three distinct costs")
$K(H)$ counts the smallest possible alphabet for an exact calibration message with no side observation. Equivalently it counts distinct length-$(H+1)$ answer strings. $M(H)$ counts states shared across all starts after initialization. The start can depend on the calibration but all subsequent updates and the output map are common. The bit cost of storing one of $m$ alternatives is $ceil(log_2 m)$. We charge the effects of the calibration in $M$ once.

With a noisy mechanical record available, $S$ denotes the least alphabet of an extra message from a helper who sees the true gain alone. The helper sends once, before the stop is chosen. The decoder sees both inputs. Neither fabrication errors nor measurement noise are disclosed. Errors are bounded adversarially. No distribution or typical-case coding is assumed.
#pagebreak()
= One future bit, many predictive states

#claim("THEOREM 1   /   PREDICTION")[
For the gain interval and launch arc above, $K(H)=Theta(H^2)$ and $M(H)=Theta(H^3)$. For the catalogue $cal(F)_Q$ of all reduced $p/q=w/18 in [11/200,101/1800]$, $q<=Q$, and $H=3Q$, the two exact minima are
$ K_Q=|cal(F)_Q|, quad M_Q=sum_(p/q in cal(F)_Q) q . $
]
*Proof.* At stop $n>0$, changes in the answer can occur only at $20 n w=360 k+4 plus.minus beta$ for integers $k$. There are $O(n+1)$ such cuts. The combined partition, including the cut points themselves, has $O(H^2)$ pieces. An index and a count through $H$ therefore give the upper bounds.

For a catalogue gain the angular step is $360p/q$. It is at most 20.2 degrees, strictly smaller than both the open launch arc and its complement. No complete passage through either arc can be missed, even with the strict endpoint convention. Every run of ones belongs to a single passage. In a cyclic word of length $q$ there are exactly $p$ beginnings of runs of ones. A shorter period would have a repetition count dividing both $p$ and $q$. Thus the period is $q$ and the frequency of beginnings, $p/q$, distinguishes different slopes under any phase shift.

Two periodic sequences with periods $q,q'$ agreeing in $q+q'$ consecutive positions agree thereafter. Compare each of the first $q$ positions to the one $q'$ later. The first sequence inherits the second period everywhere by its own periodicity. The sequences now agree for a full common period. This weak version suffices.

Take the first $q$ prefixes of each calibrated start. At each prefix at least $2Q$ common future output positions remain, including STOP now. Distinct phases of one slope are incompatible by primitivity. Phases of different slopes are incompatible by the frequency calculation. Thus all the indicated states are necessary. Disjoint cycles, initialized at residue zero and advanced by $p$ modulo $q$, attain the bound. The starts are distinct as well.

Finally the denominator shell $Q/2<q<=Q$ in the fixed wedge contains $c Q^2+O(Q)$ integer pairs, $c>0$, by summing widths. Pairs divisible by $d$ in both entries number $c(Q/d)^2+O(Q/d+1)$. Removing their union loses at most a fraction $sum_(d>=2) d^(-2)<1$ of the leading term and $O(Q ln Q)$ error. A positive fraction remains, so $K_Q=Theta(Q^2)$ and $M_Q=Theta(Q^3)$. Use $Q=floor(H/3)$ as a subproblem of the continuum task. #h(1fr) $square$
#note[The memory law is $3 log_2 H+O(1)$ bits. A clock, repeated access to the calibration or advance knowledge of the stop changes the task. This count excludes design of the transition table.]

#pagebreak()
= A bank of moving thresholds

Order the catalogue by increasing gain. Place one nominal threshold $g$ halfway between each pair of successive gains. Every station may have its own fixed actual setting $h in [g-rho,g+rho]$. The observer knows these bounds. A single physical sample $s in [w-delta,w+delta]$ drives *all* stations. Assume $0<=delta,rho<=0.01$.

#sub("Preparation and accounting")
All masses are one. A writer moves from zero at unit speed with action $s$ in its first mode alone. All probes start at rest at position four in state $(1,0)$. Their loading interaction is that of Section 1 with coefficient $pi/6$. The shared writer is unchanged since every receiving $J$ vanishes. Simultaneous loading sets each second population to $sin^2(pi s/6)$. After loading a separate incoming driver meets each probe through this population times $2W(r)/3$. This Hamiltonian fixes the population during scattering. Define
$ A(s)=2/3 sin^2(pi s/6), quad v(h)=2sqrt(A(h)), quad lambda(h)=pi v(h)/2. $
Each driver starts at $3-10v(h)$ with speed $v(h)$ so all contacts begin at laboratory time ten. This correlated preparation removes timing error. Only the specified links exist. With $K_Q-1$ stations there are $2K_Q-1$ bodies, incoming momentum $1+sum v$, kinetic energy $(1+sum v^2)/2$ and mode action $s+K_Q-1$ at unit free frequency. Add a unit-speed free unit mass as a clock, costing momentum one and energy one half.

#sub("Passage, reflection and the critical orbit")
At elapsed time $T=0$ from entry, separation $r=x_"probe"-x_"driver"$ is one and $dot(r)=-v$. Potential and kinetic energy give
$ dot(r)^2 /4 + A(s) W(r)=v^2/4, quad V=(v+dot(r))/2 . $
$V$ is the measured probe velocity. Put $m=A(s)/A(h)$ and $x=pi(1-r)/2$. On approach $dot(x)=lambda(h)sqrt(1-m sin^2 x)$. Write $cal(K)(m)=integral_0^(pi/2)(1-m sin^2 x)^(-1/2)dif x$. Passage integrates to $pi$. Reflection integrates to the turning point and back with $sin y=sqrt(m)sin x$. Thus
$ T_"exit"= 2/lambda(h) cases(cal(K)(m) & m<1, cal(K)(1/m)/sqrt(m) & m>1). $
The corresponding final velocities are zero and $v$. At equality $tan(pi r/4)=exp(-lambda(h)T)$ and $V$ tends to $v/2$ without separation. Since $A'$ stays positive and $cal(K)(m)=ln(4/sqrt(1-m))+o(1)$ as $m$ tends up to one #citekey(1), both finite branches obey the uniform estimate
$ T_"exit"=lambda(h)^(-1) ln(1/|s-h|)+O(1). $

#pagebreak()
= An alphabet for the missing information

Take one simultaneous velocity snapshot after time $T>=0$. Each coordinate admits any measurement error in $[-0.1,0.1]$, independently. The readout contains no positions, phases, setting labels or time series. The decoder must work for every admissible bank. Let $lambda_0=lambda(0.99)$.

#claim("THEOREM 2   /   PHYSICAL ACQUISITION")[
With the catalogue of Theorem 1 at horizon $3Q$, the minimum supplementary alphabet satisfies, uniformly for large $Q$ and all allowed times and radii,
$ S(Q,T,delta,rho)=Theta(1+Q^2 (delta+rho+exp(-lambda_0 T))). $
This includes static fabrication errors. They need not be resampled between trials.
]
#sub("Sufficient information")
Write $R=exp(-lambda_0 T)$. For $h>=0.99$ in range, the exit estimate gives a constant $B$ such that $|s-h|>B R$ guarantees separation by $T$. Two catalogue gains at distance $d$ bracket a nominal threshold in the middle half of their interval. Indeed take consecutive catalogue points straddling their midpoint and average those points, using either inner gap at a tie. If
$ d>4(delta+rho+B R), $
the actual setting remains inside their interval, hence above 0.99. The two samples clear it on opposite sides by more than $B R$. The settled velocities differ by over 0.8 even when the passing and reflecting worlds have different settings.

The determinant of two distinct reduced fractions gives gain gap at least $18/Q^2$. Therefore gains with a common possible record differ in rank by at most $4Q^2(delta+rho+B R)/18$. Send the rank modulo one plus the floor of this number, or send the whole rank if cheaper. A record and a symbol now determine the gain.

#sub("Necessary information from finite sensitivity")
A common sample is possible for all gains in a length-$2delta$ interval. Partitioning the domain into such pieces yields a set requiring $Omega(Q^2 delta)$ symbols for positive $delta$. At least one symbol is always necessary.

To bound what waiting can do, fix the bank and compare exact samples in an interval $I$. During contact $dot.double(r)=pi A(s) sin(pi r)$. Extending the sine by zero beyond contact gives a globally $pi$-Lipschitz function. With $Lambda=pi sqrt(max_(s in I) A(s))$, differences obey
$ |Delta dot.double(r)|<=Lambda^2 |Delta r|+pi^2/9 |Delta s|. $
Integrate twice from common entry data. Iterating the positive integral kernel gives the solution of the equality with zero initial data as an upper bound. One integration for velocity then gives, simultaneously at every probe,
$ |Delta V|<=pi^2/(18 Lambda) sinh(Lambda T) |Delta s|. $

#pagebreak()
= The slow end of the catalogue

#sub("A local counting lemma")
For fixed small $0<a<0.01$ and $Q^(-2)<=x<=1$, there is a cluster of $Omega_a(Q^2 x)$ gains of diameter at most $a x$, within $x+1/Q$ of 0.99. A global count would leave the location of such a cluster undetermined. Use the determinant-one basis
$ (p,q)=t(6,109)+j(11,200), quad 18p/q-0.99=18t/(200q). $
Restrict to $Q/2<q<=Q$. If $a Q x>=1$, take $1<=t<=L=floor(a Q x)$. Gains lie within $0.18 a x$ of the endpoint. For each $t$, the interval of integers $j$ has length $Q/400$ up to rounding. Coprimality is equivalent to $gcd(t,j)=1$. Among $L Q/400+O(L)$ pairs, a union bound removes at most
$ (L Q/400) sum_(d>=2) d^(-2)+O(L ln(2L)) $
by counting multiples of $d<=L$ in both entries. A positive fraction remains uniformly. If $a Q x<1$, take $t=1$. A number of such gains of order $Q$ lie within $0.18/Q$ of the endpoint. Consecutive gaps are at most $72/Q^2$. Take the smaller of the list length and $1+floor(a x Q^2/72)$ successive entries. This proves the lemma, since $Q^2 x<Q/a$ in this case.

#sub("Two different obstructions")
When $R>=Q^(-2)$ apply the lemma with $x=R$. Then $T<=2 ln Q/lambda_0$ and $Lambda<=lambda_0+O(R+1/Q)$. Both $R T$ and $T/Q$ stay bounded. The velocity diameter is at most a constant times $a$ by Section 4. Choose $a$ sufficiently small to make this less than 0.2. The coordinate midranges give a common noisy record. Every cluster member needs a distinct symbol. For smaller $R$ the constant lower bound suffices.

If $rho<=max(4 B R,Q^(-2))$ this already covers the fabrication term up to constants. Otherwise apply the lemma with $x=rho$ and exact samples. At each station choose whichever of $g$ and $g+rho$ lies farther from the cluster centre. The whole cluster now lies on one side at distance greater than $rho/4>B R$. All actual settings are at least 0.99. This *one bank* finishes every comparison with the same velocity vector for all these gains. Thus $Omega(Q^2 rho)$ symbols are necessary. The largest of the four lower bounds controls their sum up to a constant. #h(1fr) $square$

#note[The acquisition cost in bits is $ceil(log_2 S)$. Where the exponential dominates, its leading decline is $lambda_0/ln 2$, about 1.83 bits per model time unit. This is a scaling coefficient up to bounded terms. It gives no constant per-step decrease in the integer cost.]

#pagebreak()
= Reading the bank before it settles

#claim("THEOREM 3   /   FINITE CERTIFICATE")[
With nominal thresholds and a common sample radius at most a quarter of the minimum catalogue gap, the largest consecutive block of gains admitting one common noisy record has size exactly $S$. At $Q=1024$, quarter-gap sampling and $T=10$, this size is one while two admissible histories at the closest station still have unfinished contacts.
]
#sub("Why the endpoint test works")
For each probe write $d=-dot(r)/v$ and $u=lambda(h)T$. Energy gives $(d')^2=(1-d^2)(m-1+d^2)$ in $u$. Initially $d$ decreases from one. For $m<1$ it reaches $sqrt(1-m)$ at $cal(K)(m)$, returns to one at twice that time and stays there. At $m=1$ it tends to zero. For $m>1$ it falls to minus one and stays there. The descending time to a reached level $d$ is
$ I_m(d)=integral_d^1 1/sqrt((1-z^2)(m-1+z^2)) dif z . $
It decreases as $m$ increases. Thus the larger $m$ has smaller $d$ during common descent. On ascent the time to level $d$ is $2cal(K)(m)-I_m(d)$, increasing in $m$, giving the same order. Only the smaller $m$ can already be rising while the larger is still descending because the passage minimum time increases. That interval widens the order. The free continuations preserve it. Hence $V$ is nondecreasing in sampled gain at every fixed deadline.

Let $L_j$ and $U_j$ denote the noiseless vectors at the smallest and largest admissible samples of rank $j$. For $i<j$ the sample intervals are disjoint. A common measured record exists precisely when $max_k (L_(j,k)-U_(i,k))<=0.2$. Necessity follows by order. For sufficiency take the coordinate midpoint. The same record works for all intervening ranks. A largest block of size $b$ therefore needs $b$ symbols. Rank modulo $b$ suffices by the same criterion. The numerical part is certified in Sections 7–8. #h(1fr) $square$

#sub("A sharp deadline in order and leading constant")
Write $Delta_Q$ for the least gap. It is $Theta(Q^(-2))$ by the determinant and packing. With $delta=Delta_Q/4$ and $rho=0$, all comparisons finish by $(2/lambda_0) ln Q+O(1)$. For a lower bound take the last two denominators with $t=1$ in Section 5. They are $Q-O(1)$ and the gains differ by $18/(q q')$. Section 4 with $Lambda=lambda_0+O(1/Q)$ requires at least this leading time even to distinguish their *exact* samples with noise. Thus the earliest guaranteed zero-message time has the same asymptote. Add ten for travel. The bound excludes spatial collection and prediction time.

#pagebreak()
= What does the instrument cost?

#sub("Exact alphabet sizes with nominal fabrication")
After the catalogue bound, the next two columns count starts and states from Theorem 1. Each remaining entry gives the minimum supplementary alphabet for exact samples followed by that for a quarter-gap error. These are counts of symbols.
#tab((1fr,1fr,1.3fr,1.3fr,1.3fr,1.3fr,1.15fr,.95fr,.95fr,.95fr),
[$Q$],[$K_Q$],[$M_Q$],[$T=0$],[2],[4],[6],[8],[10],[12],
[128],[5],[486],[5/5],[5/5],[3/3],[1/2],[1/1],[1/1],[1/1],
[216],[15],[2,269],[15/15],[15/15],[8/9],[3/3],[1/1],[1/1],[1/1],
[256],[22],[3,926],[22/22],[22/22],[13/14],[3/4],[1/1],[1/1],[1/1],
[512],[87],[29,743],[87/87],[87/87],[56/57],[10/10],[2/2],[1/1],[1/1],
[1024],[353],[241,169],[353/353],[353/353],[232/232],[29/30],[5/5],[1/1],[1/1])
At the last size, quarter-gap inward samples at station 174 between ranks 173 and 174 give velocities within $10^(-10)$ of 0.26004619628 and 0.55571220200 at time ten. Their difference exceeds 0.29566. Neither has separated. The exact alphabet requires nine, nine, eight, five, three, zero and zero bits across the seven columns. All stops through 3,072 still require eighteen retained bits.

#sub("Fabrication in equivalent gain units")
For the intended settled binary words, finite completion and correct separation at every cut require $delta+rho<Delta_Q/2$. This suffices by monotonicity of $A$. Equality permits a critical orbit. Above equality one can shift the closest cut and choose adjacent samples on the same side, leaving other cuts nominal. If samples can coincide there is an even simpler obstruction. These arguments concern the guaranteed complete words.

Here $Delta_Q=18/999919$ and $delta=9/1999838$. The remaining tolerance is strictly below 4.50036453 parts per million (ppm) of unit gain, rounded. Compute the smaller velocity difference from each nominal speed to the speeds at the two inward samples. The minimum over all cuts is about $3.333437 times 10^(-6)$ at station 174, or 4.08632 ppm of its speed 0.81575593.

#tab((1.1fr,1.4fr,1fr,1fr,1fr,1fr,1fr,1fr),
[$rho$ ppm],[Settled],[$T=10$],[12],[14],[16],[20],[24],
[0],[Yes],[Yes],[Yes],[Yes],[Yes],[Yes],[Yes],
[2],[Yes],[No],[Yes],[Yes],[Yes],[Yes],[Yes],
[4],[Yes],[No],[Yes],[Yes],[Yes],[Yes],[Yes],
[4.5],[Yes],[No],[No],[No],[No],[Yes],[Yes],
[5],[No],[No],[No],[No],[No],[No],[No],
[10],[No],[No],[No],[No],[No],[No],[No])
#note[Yes means guaranteed identification without a supplement on the unknown instrument. No means an admissible ambiguity. Only the six displayed snapshots are tested. The last two radii admit exact ties at four and 71 cuts respectively. Settled uses the separate strict criterion.]

#pagebreak()
= How to challenge the certificates

#sub("An outward integer calculation")
Run #code("python3 -I -S check.py") next to #code("witnesses.json"). No simulation framework is required. The hints propose one block of size $b$ and a separating station for each pair of ranks exactly $b$ apart. The program regenerates the catalogue and checks both bounds of Section 6. It rejects unsafe signs and inconclusive inequalities. Witness selection can be replaced without trusting a search procedure.

All intervals use integer units $10^(-120)$. Bound $pi$ by $16 arctan(1/5)-4 arctan(1/239)$ with 90 alternating terms and the next term. Use sine through degree 89 with the last retained magnitude as a conservative remainder, directed division and integer square roots. The short argument $h_0=u/2^72$ is below 0.1. Write $a="sn"(h_0|m)$, $c="cn"(h_0|m)$ and $d="dn"(h_0|m)$. Since $a''=-(1+m)a+2m a^3$, $a(0)=0$ and $a'(0)=1$, comparison on this short interval gives $h_0-h_0^3<=a<=h_0$ for $0<m<2$. Indeed before leaving $[0,0.1]$ concavity gives the upper bound and $a''>=-3h_0$ the lower bound. Initialize $c,d$ by positive square roots. Each argument doubling maps the triple to #citekey(2)
$ (2 a c d, c^2-a^2 d^2, d^2-m a^2 c^2)/(1-m a^4). $
These identities also follow by differentiation. Until exit $d=-dot(r)/v$, including for $m>1$. The first zero of $c$ in passage or $d$ in reflection marks half the encounter time. From below halfway a doubling cannot overshoot the exit. Once halfway is crossed with a further doubling left, return the free velocity. Otherwise use $v(1-d)/2$ on the final step. The two velocities in Section 7 are interior, so the turn test and values together certify unfinished encounters.

#sub("An unknown setting is a continuous interval")
In scaled time the normalized speed $F=(1-d)/2$ is ordered in $m$, lies in $[0,1]$ and has $|F'|<=m/4<=1$ by the force law, also across exit. Bound the high input below using $g+rho$, the low input above using $g-rho$, at the corresponding endpoint times. For each allow a further $(1+2T)(v_"max"-v_"min")$ to cover the speed factor and scaled time variation since $lambda=pi v/2$ and $v<1$. A gap above 0.2 at each adjacent cut proves identification. For failure use two full vectors with sup distance at most 0.2. At 5 ppm and times ten and twelve, the 4.5 ppm witness already suffices with different unknown settings. From time fourteen on the tested grid a single fixed adverse 5 ppm bank suffices. No interpolation between snapshots is assumed.

#pagebreak()
= Prior work and tests that could change the result

#sub("What requires the apparatus?")
Fixed-length interval codings of rotations already have cubic word counts in relevant settings #citekey(3). Minimal automata with a finite length promise also have a substantial history #citekey(4). Theorem 1 fixes the starting phase and pays separately for distinct starts and for shared states after those starts. Its lower bound counts incompatible futures with enough common horizon left. We claim no priority for a cubic exponent.

The helper problem is a one-use instance of zero-error side information #citekey(5). Gains are vertices and a shared possible record is an edge. A valid symbol assignment is precisely a proper coloring because every gain needs a different answer string. The physics determines those edges. Order in this bank lets us certify the exact coloring number with a common block and a residue code.

Estimation entropy concerns sustained estimates of a dynamical state #citekey(6). Physical measurement as a computational resource, including the cost of resolving nearby inputs, has also been studied #citekey(7). Here a single deadline changes the amount still missing about a *different* subsequent process. The candidate contribution for review is the matching two-sided estimate for this particular instrument, including imperfect static thresholds. A search for equivalent results in adjacent fields remains open.

#sub("Limits and attempted falsification")
A hidden timing cue, a gain-dependent second sample or the ability to characterize the manufactured bank before use would change the channel. The lower bound invites a concrete challenge. Find a symbol code using fewer messages than a certified common block under exactly the declared errors, or a pair with a common record sharing a proposed symbol. A violation would require checking sample correlation, velocity ordering and rounding first. For the physical model, vary clocks, station links and force profiles separately before extrapolating the scaling.

#sub("Disclosure on AI Use")
OpenAI Codex assisted with derivations, experiment design, implementation, literature searches, verification scripts and drafting. This project review copy awaits independent mathematical and computational review and human approval of authorship, sources and responsibility.

#sub("References and reproducibility")
#let ref(i,url,body) = block(above:3pt,below:1pt)[#text(size:9.5pt)[#citekey(i) #link(url,body)]]
#ref(1,"https://dlmf.nist.gov/19.12")[NIST Digital Library of Mathematical Functions, §19.12, Asymptotic Approximations.]
#ref(2,"https://dlmf.nist.gov/22.8")[NIST Digital Library of Mathematical Functions, §22.8, Addition Theorems.]
#ref(3,"https://arxiv.org/abs/1302.3722")[A. Frid and D. Jamet, The number of binary rotation words, especially p. 2.]
#ref(4,"https://www.sciencedirect.com/science/article/pii/S0304397500002929")[C. Câmpeanu, N. Sântean and S. Yu, Minimal cover-automata for finite languages (2001).]
#ref(5,"https://doi.org/10.1109/TIT.1976.1055607")[H. S. Witsenhausen, The zero-error side information problem and chromatic numbers (1976).]
#ref(6,"https://arxiv.org/abs/1605.03210")[C. Kawan, Exponential state estimation, entropy and Lyapunov exponents (2016 preprint).]
#ref(7,"https://doi.org/10.1017/S0960129516000219")[E. Beggs, J. F. Costa, D. Poças and J. Tucker, Computations with oracles that measure vanishing quantities.]
#note[The companion review kit includes source, witnesses, an integer checker and a review checklist. No external laboratory data enter the tables.]
