# A borrowed bit and a delayed decision

[Question and results](README.md) · [Local dynamics](../lifetime/cell.py) · [Original comparison](../continuity/replacement.md) · [Computation](runs.md)

## Two local histories

Two bodies start with energy five and maintenance eight. Their polarities are $K_A$ fair and $K_B=K_A\oplus Z$ with independent $Z\sim{\rm Bernoulli}(z)$. The receiver knows the calibration z. After a fair report R, the diagnostic flips the second line. A local switch T is fair. Movement is $L=G(R\oplus T)$ with an independent gate of probability $7/8$. The first command is zero. It sends a pulse of six to energy when $T=K$, otherwise to maintenance. Pay one unit for the diagnostic and one for the command. Apply the original cap of eight, drain two from each reserve, then drain an extra two energy with probability $1/4$ and one maintenance with probability $3/4$. Depletion ends execution.

Condition on both energies returning at four and no movement at the donor. Each such energy reading implies the pulse went to energy and the extra energy drain occurred. This has probability $1/8$ per body, independent of polarity. The donor miss has probability $9/16$. The branch has mass $9/1024$. The donor locks its report A as the answer. The external task calls for $K_A$ with probability $7/8$ and an independent fair answer otherwise. The scorer therefore gives a surviving delivery weight $15/16$ if $A=K_A$ and $1/16$ otherwise. All other births score zero in this comparison. The conditioning defines the scored population. The local program needs no event flag.

The receiver retains a function of $u=2R_B+L_B$, with maintenance five or six. After receipt it must keep A unchanged and survive one final round for delivery. The final switch, report, gate and drains are fresh. [The 327 programs](../lifetime/mark.py) cover three actions without testing and $2^2 3^4$ ways to set the second line given the report and act given report and movement. For both maintenance values, every program has identical survival probabilities conditional on polarity. Decisions see only the actual local registers and the allowed local inputs. A known z, timetable and compiled controller are supplied at manufacture.

## Reversible receipt

The state number is $2c+h$, where $c\in\{0,1,2\}$ is stable and h is vulnerable. A reversible local contact on the six states and the message acts as

$$
(c,h,A)\longmapsto(c',A,g).
$$

The outgoing g is physically distinct in the model and leaves the observer. For each A the six possible inputs must fall into three pairs. A pair determines the new cell and its members give opposite g. Conversely any such pairing gives a permutation by assigning the three marks and orienting each pair. The two A sectors are disjoint. This accounts for all twelve inputs even when some have zero probability. With four occupied input states and a fixed A, forcing g to be a constant would leave just three outputs. Invertibility then fails. Export frequency in the archive is the chance that g is one. The capacity charged is one bit per contact, whatever that frequency.

A register reserved for A retains at most three local classes. Call its optimum $V_3(z)$. A borrowing encoder is injective on the four records. Up to renaming cells and independently reversing their latch labels, there are three ways to form two pairs and six ways to form one pair and two singles. These nine encoders cover static noise and arbitrary subsequent changes of basis. A simple swap merely discards the original h. Optimizing that swap attains $V_3$ because any optimum with fewer than three classes can be refined to a pair and two singles. The same construction protects $V_3$ for any amount of latch noise.

With undamaged h, any partition into three classes of sizes 2,1,1 after seeing A can be realized by pairing each single with an unused state. Refining a coarser partition can only help. This [explains](../continuity/replacement.md#the-order-of-compression-matters) exactly when borrowed storage reaches the four-record optimum. When four classes remain necessary after arrival, a better code alone cannot close that gap.

[The optimizer](loan.py) pools the incoming probability and correct-task weights by receiver polarity at each accessible cell. It maximizes the weighted sum of the two survival probabilities. A program dominated in both polarities, or below a chord of two attainable programs, cannot increase that sum. The optimizer keeps the upper vertices. Among the retained options it breaks equal scores by fewer rechecks, then by survival and lower outgoing-one frequency where applicable. These secondary choices represent specific controllers. They need not characterize all ties.

## The damage envelope

A static latch flipped independently with probability $1/16$ each slot has net flip probability $p_t=(1-(7/8)^t)/2$. For a fixed policy the conditional delivery score is affine in net p at fixed z, and affine in z at fixed p. The conditioning probability is constant. The optimum over finitely many policies is convex and piecewise linear in either variable separately. It is nonincreasing in p up to a half, since noisier storage can be simulated by an extra randomized reversal and the better deterministic choice is at least as good. At $p=1/2$ only c is informative, so the score equals $V_3$.

[The damage solver](wear_study.py) runs the compiled policy with no reversal and with certain reversal to recover its line. It queries the true optimizer at each crossing of the current upper envelope, adding a new line whenever the score exceeds that envelope. Between verified corners the convex optimum lies below the chord and a single program attains it. This proves equality throughout. The [wiring solver](limit_study.py) uses the same argument recursively, recovering each fixed policy's line from independent forward executions at z zero and one.

For $z=0$ the attainable maximum is

$$
V(0,p)=\max\left\{
\frac{14477}{18432}-\frac{2065}{294912}p,\quad
\frac{9649}{12288}-\frac{791}{294912}p,\quad
\frac{462865}{589824}
\right\}.
$$

The first switch at $4/91$ changes which pair of records shares a stable cell. In order $u=0,1,2,3$, two attaining encoders are $(0,2,1,4)$ and $(0,2,3,1)$. The first risks confusing the two misses. The second risks confusing a hit and a miss with the same estimate $R_B\oplus L_B$. At $41/226$ a stable three-class partition suffices. A policy chosen solely for its undamaged score may use a much worse extension to unused states. The [frozen controller](wear.json) falls below the reserved optimum at its first tie delay at all 38 sampled settings with an initial advantage. This is a failure of that particular tie choice.

## Reversible changes of basis

A fixed sequence of reversible permutations changes the physical interpretation of the six labels during storage. Follow the labels through the noiseless permutations. Each slot then applies a flip along one perfect matching of those six labels. There are 15 matchings. Every such matching can be implemented by putting paired labels in the two latch positions of the same stable cell. The first matching is fixed by the choice of encoder. The final change of basis is absorbed into the receipt permutation. This argument includes controls implemented by a fixed reversible map acting differently on different internal states. It excludes a separate control memory that keeps a history.

[Enumeration](interleave.py) uses a six by four channel matrix. Column u starts with unit weight at its encoded position. For a flip probability $1/d$, update a matched pair of rows x,y to $((d-1)x+y,x+(d-1)y)$ and increase the common denominator by a factor d. Row permutations leave all later options equivalent. Keep one representative and a multiplicity, enumerating all 15 next matches from that representative. At the final contact maximize over 15 pairings **separately for each A**, then add their weighted scores. The matched bases are fixed before any flips. The forward replay sends all flip patterns through the winning fixed permutations. At four slots there are 30,375 schedules per calibration and rate, with 11,433 distinct resulting channels up to row order. This counts nine canonical encoders and omits equivalent basis names.

### A bound that can reach zero advantage in finite time

Let $U_j$ average within every pair in the matching at slot j. A contact with physical flip rate $1/16$ is $(7I+U_j)/8$. This decomposition is for the proof. Neither the controller nor the carrier is told which branch happened.

At the first uniform randomization, at most three classes of u remain. The label within a pair is independent of u given the pair. Every later operation, even one using A, can do no better than an optimal three-class controller granted those classes. This holds for any fixed pattern of slots with randomization, independent of the preparation. With no randomization a fixed permutation is possible and the score is at most $V(z,0)$. Thus for any schedule of t contacts,

$$
J\le V_3(z)+(7/8)^t[V(z,0)-V_3(z)].
$$

This bound alone permits a small advantage forever. Improve it by grouping the histories with zero and one randomization **without revealing which occurred**. Conditional on their union, the channel is the average over j of

$$
\frac{7I+tU_j}{7+t}.
$$

Each term is an ordinary static matching with flip probability $p_{\rm eff}=t/[2(7+t)]$. Even an oracle allowed to optimize the entire code separately for every j cannot beat $V(z,p_{\rm eff})$ on that group. All remaining histories have a randomization, so if $V(z,p_{\rm eff})=V_3(z)$ the optimum is exactly $V_3(z)$. The protected-cell strategy attains that score. The comparison also shows why learning the noise location without learning whether the event occurred differs from receiving an error flag.

### Why checking the best aligned receiver failed

At fixed net damage, the maximum J is convex in z. On any interval where $V_3$ is affine, checking equality to $V_3$ at both ends proves equality throughout. This gives a finite exact test of the worst cutoff over a continuum. Likewise, checking the best schedules at all corners of the **static** optimum proves the two optima agree throughout a short wait. Every static policy can be embedded in the switched class.

The [first continuous test](issued/limit.json) refuted the registered cutoff $41/226$. At $z=15/12614$, two different stable-cell rules tie. Their common score is $49040695/62521344$. One four-record strategy is worth

$$
\frac{8179237}{10420224}-\frac{41503}{15630336}p
$$

near its crossing with the stable score. It remains strictly better at both $41/226$ and $2/11$. The latter was the proposed four-slot proof threshold. This was a real missed case, independently of a redundant segment in the original numerical certificate.

The [corrected calculation](limit.json) finds the maximum static cutoff $41/196$, attained at that corner and its reflection $12599/12614$. The code verifies the envelope in every eighth of the calibration interval and checks all former endpoint scores. At one flip in sixteen per contact the static advantage vanishes universally at slot five. For every z, switching agrees with fixed storage through slot four by the corner tests. The one-randomization bound suffices at six slots and beyond, since $6/26>41/196$. At five slots $5/24<41/196$. Two corners still need proof.

### Closing slot five

Condition now on at most two uniform randomizations. Average uniformly over the ten pairs of slots $i<j$. On each pair apply the channel

$$
\frac{98I+35U_i+35U_j+20U_j U_i}{188}.
$$

Indeed the binomial weights of zero, one and two events are proportional to $49,35,10$. Each single slot occurs in four pairs. No one sees the event or the sampled pair. The average represents the conditional channel exactly. Optimizing each pair separately gives an upper bound. Up to the choice of initial encoder, fix the first matching and try each of the 15 second matchings. The [pair calculation](fifth_study.py) reaches exactly the reserved value at all 21 ends of the reserved subdivision, including the eight equal subdivisions' boundaries. The remaining histories have already randomized at least one pair. This proves equality throughout.

A separate check bypasses that decomposition. At each of the two problematic corners we take all four-contact prefixes, combine equivalent rows keeping multiplicities, and exhaust the 15 last matchings. Each covers $9\cdot15^4=455625$ schedules. We replay the best in each group with every physical flip pattern. The maximum at each corner is $49040695/62521344$, equal to reserved storage. [Exact results](latchbound.json)

Consequently at the declared flip rate

$$
\max_{\text{permitted schedules}}J(z,t)=V(z,p_t)
\quad\text{for all }0\le z\le1,\quad t\in\{0,1,\ldots\}.
$$

The advantage over $V_3$ vanishes for all z from five slots on. One can also infer the later bound directly. Any extra noisy slot acts as a random permutation independent of the history. At least one deterministic permutation scores at least its average, and can be absorbed into the final contact. Additional slots cannot raise the optimum.

At four slots the strict gain is confined to

$$
\frac{23599}{21598024}<z<\frac{37841}{30068920}
$$

and its reflection under $z\mapsto1-z$. Both open intervals were missed by the 39-point scan. The difference is piecewise linear, zero at both ends, peaking at $773311/128043712512$ at the interior corner. Its contribution per birth is smaller by the factor $9/1024$. The relative value of extra storage increases where the restricted strategy switches its preferred action. This says nothing about a mismatch improving overall delivery.

## Can the receiver buy back lost information?

Change the permitted physical contacts. In each slot let the old switch survive with probability $15/16$, refreshing it fairly otherwise. Its residual alignment with $K_B$ is $h=(15/16)^t$. This environmental record is an additional resource. An optional recheck after arrival spends one energy, no pulse. With a fresh fair report r and gate the movement probability conditioned on polarity b and r is

$$
P(L'=1\mid r,b)=\frac{7}{16}\left(1+h(2\mathbf1_{r\ne b}-1)\right).
$$

The optimizer sums each program's live and correct mass on the pooled local state, then compares skipping against paying and dispatching a program for each of the four possible new observations. At energy three the useful survival vectors are $(7/8,7/8)$ for passive receipt and $(15/16,1/16)$ or its reverse for steering after a flip. After a diagnostic at this energy, failure to direct the pulse to energy is lethal. A flip gives a more informative switch observation than leaving the lines equal. Thus choosing a preferred polarity and directing on both outcomes suffices for the diagnostic option. [The enumerator](loan.py) also checks the vertices from all programs. The receiver writes one of these three indices into its old cell. The protected answer and energy reading distinguish the bank and paid status. The paid contact may erase old records. Its reset and the entropy cost of erasure remain unmodelled.

[Forward execution](flight.py) independently enumerates the initial reports and gate histories, receipt, optional recheck and final pulse using the [direct transition](../lifetime/forward.py). The archived charge counts recheck cost plus final diagnostic and command expenditure, even on lost deliveries, conditional on entry. The two initial diagnostics and commands have already cost four units across the pair. The contact slot is provided on every route. The model grants calibration, perfect energy readings, a clock for switching, a supplied controller, free register writing and no extra reserve drain during transit. The variables describe finite stochastic dynamics. There is no Hamiltonian realization of the switches, no measurement of biological tissue and no assumption that the random tape must be generated during the run.
