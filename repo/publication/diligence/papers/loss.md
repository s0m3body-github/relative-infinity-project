# Can a missed detection carry evidence?

[Cluster test](cluster.md) · [Conditional CHSH control](tolerance.md) · [Power and cost](readout.md) · [Ternary programs](loss.py) · [Bound and construction](flags.py)

**Keep the identity of the detector that missed.** At 92% visibility and 99% independent efficiency, the flagged triples force a change of **1.707 percentage points** in some receiver probability in the comparison class below. [Trial counts and preparation rates](rate.md) show how the cost rises at the threshold.

At 90% white-noise visibility and the same efficiency, fair replacement gives $T=5.993171$, below six. The same triples with erasure flags still force **0.05058 percentage points** of change. This is a theoretical lower bound on competing models. Quantum theory predicts no such signal. No experimental data enter this calculation.

## What is compared

The target is the linear cluster distribution of [Li et al., Eq. 5](https://arxiv.org/pdf/2608.05271#page=3), with visibility $\eta$ as in [our setting table](cluster.md#the-linear-cluster-and-white-noise). Each detector independently returns its sign with probability $a,b,c,d$ in station order, and reports zero on a miss. These probabilities include transmission to the detector. A missing entire emission is a different preparation.

Keep only the complete $ABD$ and $ACD$ probability tables, including zeros. The candidate must reproduce both for every input. Conditioned on the early settings and results at $A,D$, the late stations $B,C$ have local response tables fixed before their free settings. Allow arbitrary correlations of their losses. No contact exceptions or fitting tolerances here. Let $\delta$ be the maximum total variation change of any three-site distribution when the omitted input changes. The two measured triples already fix all changes except those in $BCD$ and $ABC$.

Write $r=\eta/\sqrt2$, $v=\eta$, $m=\min(b,c)$, $p=ad$. For this target the exact minimum is

$$
\boxed{\delta_*=\tfrac12\left[p(br+cv-3/2)-m\{(1-a)d+a(1-d)\}\right]_+.}
$$

With common efficiency $e>0$ the threshold for a strictly positive result is $e>3.5/[2+\eta(1+1/\sqrt2)]$. At 80% visibility even ideal detectors give zero. This statement concerns this state, these measurements and these accessible records. Changing states can help.

## Why the flags matter

For each $y,z$, start at early settings $(x,w)=(1-z,z)$. In each context let $G$ indicate that both early detectors fired. The signs in this table include zeros.

| $z$ | $X$ from ABD | $Y$ from ACD | product to transfer $Z$ | early miss to charge |
|---|---|---|---|---|
| 1 | $A_0 B_y$ | $A_0 C_1 D_1$ | $B_y C_1 D_1$ | A missed, D fired |
| 0 | $(-1)^y A_1 B_y D_0$ | $C_0 D_0$ | $(-1)^y A_1 B_y C_0$ | D missed, A fired |

On $G=1$, $Z=XY\ge X+Y-1$. Use $F$ for the indicator of the listed early miss **and** a click at one prespecified late station. Choose the less efficient of B and C for the sharp prediction. Either choice is valid. In each context $|(1-G)Z|\le F$. Transferring the unmasked $Z$ to early settings 11 costs at most $2\delta$ in its mean. Thus

$$
E_{11}(GZ)\ge E_{1-z,z}[G(X+Y-1)-F]-E_{11}F-2\delta .
$$

At 11 the four left sides sum to at most $2E_{11}G$ by conditional CHSH. Subtract this cap from the sum of the four observed right sides with the $-2\delta$ terms removed. Call the result $W$. Every such model satisfies $W\le8\delta$. All terms can be estimated with only one late detector per trial. No conditional proportions or discarded trials enter. Substitution gives the boxed lower bound. Independence of losses is used to predict the score, never to constrain the candidate.

## A completion that meets the bound

First consider $b+c\le3/2$. For **any** ideal no-signalling input, guess one B setting uniformly. Given the early record, draw the answer at that setting. Draw answers to both C settings from their respective conditional distributions given that answer. B reports a miss on the unguessed setting. This local table reproduces the observed triples at late efficiencies $(1/2,1)$. The full distribution at fixed inputs is the ideal distribution with B independently erased half the time, so it remains no-signalling. Reverse roles for $(1,1/2)$. Mix and thin locally to get the whole region. Early erasures can be applied before this procedure.

This adapts the setting guess of [Massar and Pironio](https://arxiv.org/pdf/quant-ph/0210103#page=2). The projection is essential. At $b=c=3/4$ this mixture never misses both late outcomes, whereas independent losses would do so with probability $1/16$. The experiment cannot see that difference. The nonsignalling example in [box()](loss.py) attains the threshold with $r=v=1$. It is outside quantum theory.

For $b+c\ge3/2$ put $u=br,t=cv,k=u+t-1$. If $k<1/2$, raise $u,t$ within $b,c$ until their sum is $3/2$. Apply the following construction at that boundary, then attenuate each late sign by an independent flip to restore its original mean. This works because each retained nonconstant moment has just one late sign. If $p=0$, one early site always misses, and independent late signs with their required conditional means suffice.

**Both early sites fire.** Draw their signs $A,D$ independently and fairly. For contexts other than 11 use disjoint late misses. Draw a pair of signs $U,V$ with masses

| Values | Mass |
|---|---:|
| $(1,0),(0,1)$ | $1-c,1-b$ respectively |
| $(-1,1),(1,-1)$ | $(b-u)/2,(c-t)/2$ respectively |
| $(1,1)$ | remainder |

Then $EU=u, EV=t, E(UV)=k$. Use $B_y=AU$ for $x=0$, and $(-1)^y ADU$ otherwise. Set $C_w=DV$ for $w=0$ and $ADV$ otherwise. Give the other C setting a fair sign with the same click flag.

At 11 make the signed product means $\ell_0,\ell_1$, independent of $y$, with sum one. Use the setting guess on B with mass $2(1-b)$ and on C with mass $2(1-c)$. For each guessed setting, choose a fair sign and satisfy both surviving CHSH edges. This supplies $2-b-c$ per signed mean. For each column $z$, with mass $\ell_z-(2-b-c)$ answer all settings, satisfying both its edges and balancing the other column with a fair sign. These are local tables. The masses below are nonnegative and total one.

**At least one early site misses.** Nest the late click flags so both fire with probability $m$. Use the required remaining single means with independent signs except in the two rows listed in the transfer table. In those rows the late single means vanish. On double late clicks give $Z$ mean $-\lambda$ at the starting context and $+\lambda$ at 11. For $z=1$ use equal fair B signs, for $z=0$ opposite fair B signs. Set the relevant C sign by their product constraint with the surviving early sign and leave its other sign fair. When both early sites miss use independent signs.

**Balance the two columns.** Let $g_0=2ma(1-d),g_1=2m(1-a)d$. Set $\lambda=\min(1,2p(k-1/2)/(g_0+g_1))$, using zero for a zero denominator, and

$$
\ell_z=k-(\lambda g_z+2\delta_*)/p .
$$

Their sum is one and $1-k\le\ell_z\le k$. Since $k\le b+c-1$, even the smaller column covers its setting-guess mass. The construction preserves each measured triple including all flags. In the transferred contexts, summing over the missing station's outcome cancels all sign terms except the signed product. The change in its mean is $p(k-\ell_z)-\lambda g_z=2\delta_*$. Only outcomes with all three receiver signs present change. Within each surviving early sign the two late signs have unchanged single means, so the TV is half the product change after averaging. The other comparisons cancel by the fair early sign or the unused C sign. This proves attainment.

## Computational challenge

The search in [loss.json](loss.json) includes 64 feasibility boundaries and 45 tests including the earlier controls. A second optimization represents each early setting and outcome by 81 deterministic ternary late tables. With 36 early cases there are 2,916 nonnegative weights. It minimizes the worst TV directly, with no proposed inequality or mask structure imposed. The [75 comparisons](flags.json) check both retained tables, normalization, positive weights, all receiver changes, the analytic formula and primal and dual residuals. The largest error was $1.11\times10^{-14}$ or less. Six further tests include rational brackets on opposite sides of the 90%, 99% example. The searches and proof share a team. Priority and human review remain open.

~~~sh
python3 -m unittest repo.publication.diligence.papers.test_loss repo.publication.diligence.papers.test_flags
python3 -m repo.publication.diligence.papers.loss
python3 -m repo.publication.diligence.papers.flags
~~~
