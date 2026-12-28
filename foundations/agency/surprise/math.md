# Can we tell how an individual came to know its wiring?

[Overview](README.md) · [Task and transfer calibration](learning.md) · [Who delivers?](delivery.md) · [Evidence](runs.md)

## Which events can be read?

Use the [single-life rule](../lifetime/math.md) with one fair fixed polarity $K$, initial reserves $(3,8)$, external pulse six and a fresh independent fair switch $T$ each round. The default opening probability of a fresh gate $G$ is $q=7/8$. The controller can pay one energy unit for a fair report $R$, choose a flip $F$ and observe movement $L=G(R\oplus FT)$. It can spend another unit to set command $C$. An energy pulse then occurs if $C\oplus T\oplus K=0$. Otherwise the pulse goes to maintenance. Waiting instead of commanding gives an independent fair route. Without a diagnostic it can wait or command blindly.

Energy must exceed charges before receipt. Cap each store at eight after receipt, subtract two from each, then subtract two more energy with probability $1/4$ and one more maintenance with probability $3/4$, independently. End on either nonpositive store. The controller reads the surviving reserves. Hidden switches, gate, polarity, pulse route and shocks are unavailable. A live history carries its permitted records. Include all deaths at their original probability.

The experiment charges operations and grants an accurate clock, a supplied model, exact inference and later recall. At the **first** boundary we vary what survives. A preselected random rule can be retained as a label. Its conditional performance is a mixture of deterministic rule scores, so it cannot beat the best fixed rule.

## Two different histories with one law

Test and flip, then always command. With a fair private seed $B$, selection uses $(C,Z)=(R\oplus L\oplus B,B)$ and writing uses $(R\oplus B,B\oplus L)$. Hold every exogenous input except the seed fixed. Map $B_{\rm write}=B_{\rm select}\oplus L$. This permutation preserves conditional mass and gives the same command, pulse, final record, shocks, reserves and death status. The [full count](relay.py) even retains the inaccessible $K,T,R,G$ in the comparison. It excludes the original seed and the write event. Identical accessible joint laws stay identical under any common future kernel that uses only those states and the same future inputs. A surviving physical copy of the seed would change the access class.

At this start the directed organism lives exactly when it receives energy, with probability $1/2$. Then $Z=K$ iff $L=R\oplus T$, so survivor accuracy is $(1+q)/2$. Exposing the seed gives total variation $P(L=1)=q/2$ between origins. Biasing it to $P(B=1)=5/8$ with the seed still concealed gives $q/8$.

After command, flip only the movement copy entering the memory writer with probability $p$. Send a sham disturbance to the selector. The fixed writer decoder scores $(1+q(1-2p))/2$ among survivors. The selector keeps $(1+q)/2$. At $p=1/2$ they give $1/2$ and $15/16$, with identical survival. For $p>1/2$ a decoder aware of the disturbance should invert. Both original mechanisms undergo survival selection. This intervention isolates the role of one physical write. [Mask and seed controls](relay.json)

## Why a random deadline can still reward longevity

Let $S_t$ be survival through round $t$. A uniform independent deadline through H pays $\sum_{t=1}^H S_t/H$, exactly the expected truncated lifetime divided by H. A stronger bound applies when independent arrival masses $w_t$ never increase, without an advance cue.

Any paid first action from $(3,8)$ survives with probability $1/2$. Grant the surviving controller its true wiring and a perfect subsequent test. This dominates any less reliable test, since the observer can thin a detected movement. After the first round both reserves are at most six. For each of these 36 states, both polarities and all 327 available rules, the [integer certificate](offer.py) verifies

$$
 U(e,m)\ \ge\ {\mathbb E}\!\left[1_{\rm live}(1+U(e',m'))\right].
$$

Here is $10U$, with maintenance increasing across columns.

| Energy | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| 1 or 2 | 0 | 0 | 4 | 13 | 14 | 16 |
| 3 or 4 | 9 | 10 | 13 | 26 | 28 | 32 |
| 5 or 6 | 18 | 19 | 21 | 31 | 32 | 34 |

Induct from zero continuation. Every paid-first survival prefix of length n sums to at most $\min(n/2,11/5)$. Always waiting gives successive prefixes $7/8,99/64,2003/1024,72457/32768$. The first three beat their bounds and the fourth exceeds the universal ceiling. Now

$$
\sum_t w_t S_t=\sum_n(w_n-w_{n+1})\sum_{t\le n}S_t.
$$

Use a zero tail for a finite distribution. For an infinite distribution interchange nonnegative sums. This excludes purchasing first against even the simple passive control. Global optimality of always waiting is a separate question.

## A task changes the ordering

The task arrives once, uniformly after a return through H. Its hidden target is $K$ with probability r, else an independent fair bit. A dead organism scores zero. Given live joint masses $i,j$ for the two polarities at an observable record, the best immediate correct mass is

$$
\frac{i+j+r|i-j|}{2}.
$$

Pool hidden routes before taking that absolute value. Each complete plan has a score affine in r because the unobserved mechanism is drawn only for the answer. The [planner](demand.py) takes the upper envelope of alternatives, adds independent continuation values separately at distinct records and checks intersections on every linear piece over $[0,1]$. It counts 2,048 equally weighted tickets per polarity per round for gate rates in sixteenths. Starting with both polarities of unit weight, divide integer totals by $4H\,2048^H$. The [two-round check](shapes.py) instead enumerates both rounds with the earlier [joint kernel](../lifetime/cell.py).

At $H=2$, near the two crossings the optimal scores (skip, test with first recall, test with first reserves alone) respectively are

$$
\frac{1515}{4096}+\frac{161r}{2048},\quad
\frac{8003+7315r}{32768},\quad
\frac{3991+3647r}{16384}.
$$

The first action therefore changes strictly for $4117/4739<r<2069/2359$. Equality gives a tie at the corresponding endpoint. At $7/8$ the three numerators over 262144 are 114992, 115229 and 114914. The gain over skipping tolerates an independent lethal loss below $237/115229$ on the tested write path. This prices a loss that ends the whole attempt, with no rescue. A different price of one energy unit **before** the experiment leaves only two energy. Even at $r=1$ the best score is $631/2048$, the same in all three classes. [Point tests](shapes.json)

The fresh rule attaining the full optimum here commands $R$ and keeps $L$. The randomized writer above retains $B\oplus L$ and commands $R\oplus B$. Its concealment makes the useful confidence flag unavailable. It ties selection at 114914. **Writing and having a useful additional record are different interventions.**

## Why only three restricted first rules suffice

Keep this start and the same first charges. Allow independent timing weights and any bounded continuation whose law uses the first history through $K$, reserves and permitted evidence, symmetric under relabelling polarity. The optimum at a fixed reserve is a supremum of affine functions of the posterior, hence convex. Symmetry makes it nondecreasing in absolute bias. The unnormalized value is convex in the two masses.

1. Flip both reports. This reveals as much about T as any no-flip choice, where movement depends only on the report and a fresh gate. The less informative policy can be simulated by independent randomization, which cannot improve the maximum.
2. Given a hit, the estimate $R\oplus L$ of T is certain. On a miss its signed reliability is $v=q/(2-q)$. These strengths are independent of R. A live test with a command leaves energy 3 or 5. A live test without one leaves 4 or 6 and conveys no polarity information. Each branch survives with probability one half. Conditional on the branch, the subsequent drains are independent of the evidence.
3. With full recall choose whether to direct separately on each L. Directing with $C=R$ makes $L$ the preferred polarity on a live directed return. The reserves identify the branch. Keeping just L therefore achieves full value. This proof allows four choices of the subset of movements on which to direct.
4. With only reserves at closure, align all directed estimates by commanding $C=R\oplus L$. This makes polarity zero preferable in the directed pool. No sign cancellation occurs. This choice also achieves the same immediate accuracy as reading the details before erasure. Waiting yields no such estimate. At a fixed fraction directed, use hits first, then misses. This maximizes the absolute pooled bias and leaves the waiting contribution unchanged.
5. The hit fraction is $q/2$. As the directed fraction varies on either side of that point, the optimally sorted masses are affine. The optimized value on each piece is convex, hence bounded by the larger endpoint value. All endpoints are feasible. Wait always, direct on hits only, or direct always. The argument allows fractional assignments for the upper bound. Deterministic rules attain it.

[All 324 paid policies](shape_study.py) agreed with both reductions across 160 schedules. The comparison uses first weight 0, 1, 1, 5 or 1 and equal later weights 1, 3, 1, 1 or 0 respectively. Always directing with the one-bit record happened to suffice throughout this grid. We retain the subset choice in the proof. Other starts, a reward for balanced survival, access to the initial seed or feedback about the forthcoming call can change these conclusions.
