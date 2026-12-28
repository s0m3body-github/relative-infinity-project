# What a causal record is worth

[Results](README.md) · [Initial predictions](protocol.md) · [Dependence extension](dependence-plan.md) · [Reserve extension](reserve-plan.md) · [Evidence](runs.md)

## Changes that cancel in the average

Use the [earlier two lines](../deliberation/control.md). The provisional bit $R$ has $P(R=1)=\pi$. A hidden fair bit $T$ selects a line, independently. Both lines initially agree. Flip one with probability $f_R$ using an independent uniform draw $U$. An independent binary gate $G$ opens with probability $q$. The unperturbed and perturbed movements on the same inputs are $GR$ and $G(R\oplus TF)$, with $F=1[U<f_R]$. Counting paired changes requires this common preparation. The observer never sees the counterfactual movement.

Upward and downward change probabilities are

$$
a=q(1-\pi)f_0/2,\qquad b=q\pi f_1/2,\qquad D=a+b,\quad\delta=|a-b|.
$$

The measured movement flips with probability $e$. The line to be identified changes independently with probability $s$. For equal priors the optimal accuracy is one half plus one half the total variation distance of the two record laws. Movement noise multiplies their signed difference by $1-2e$, rewiring by $1-2s$. With $R$ retained, the upward and downward differences occupy separate record cells. With $R$ erased they subtract in the same cell. Thus with $\eta=|(1-2e)(1-2s)|$,

$$
P_{\rm keep}=\tfrac12+\eta D,\qquad P_{\rm erase}=\tfrac12+\eta\delta.
$$

For a balanced report both $a,b$ range independently over $[0,q/4]$. Hence the largest marginal shift at fixed disturbance is $\min(D,q/2-D)$. At $q=7/8$ a selective flip and a fair-coin flip both change $7/32$ of actions. With no noise each yields $23/32$ identification using memory. Erasing the report gives $23/32$ for the selective flip and $1/2$ for the coin. The earlier comparison of different probes mixed retention with disturbance.

**Which records survive erasure matters.** Keeping the flip flag alone alongside movement changes nothing because only its active branch carries a difference. Keeping the original coin interval can separate opposite changes. At $\pi=3/4$, $f_0=1$, $f_1=1/3$, $q=7/8$ and no noise, the upward and downward masses are each $7/64$. Below $U=1/3$ the upward mass is $7/192$ and the downward mass $7/64$. Above it only $7/96$ upward remains. Identification rises from $1/2$ to $1/2+7/48=31/48$ when this interval survives. The complete report gives $23/32$. [Rational record enumeration](price.py)

## How long must a choice stand?

Now the hidden line is fixed, the report fair and the movement reliable. Each ordinary selection of the correct line deposits one unit with probability $q$ independently. A miss could mean the line was wrong or the gate closed. A diagnostic has no deposit. Flipping for both reports provides a single trial of a known line since $R$ and the movement tell us whether the output that could move actually moved. A hit identifies that line. A miss has likelihood $r=1-q$ there and 1 on the opposite line. Choosing no flip for a report produces an uninformative sample which can always be simulated from scratch.

Lock each ordinary address for $L$ uses, except for a possibly shorter final block. Once a deposit occurs keep that line. Let $V_n(x,y)$ be the maximum unnormalized future income on the unresolved branch with remaining line masses $x,y$. Put $\ell=\min(n,L)$ and $k=n-\ell$. The exact recursion is

$$
V_0=0,\qquad
V_n(x,y)=\max_{(i,j)=(x,y),(y,x)}
\{q\ell i+(1-r^\ell)i k q+V_k(i r^\ell,j)\}.
$$

Without diagnosis start at $(1/2,1/2)$. With it, add $Hq^2/2$ for the identified branch and start the unresolved branch at $(r/2,1/2)$. This recursion independently checks the following block formula.

**Proof of the block policy.** Before block $j$ let $F_j$ be the unconditional mass of the unresolved history. If the two lines have been tried $a,b$ times on that history, including any diagnostic trial, $F_j=(r^a+r^b)/2$. The loss relative to always using the known line in a block of length $\ell$ is

$$
q\ell\frac{F_{j+1}-r^\ell F_j}{1-r^\ell}.
$$

Indeed, the numerator divided by the denominator is the mass on the wrong address. In the summed loss the coefficient of each intermediate $F_j$ is positive since the previous length is $L$ and $L/(1-r^L)>\ell r^\ell/(1-r^\ell)$ for $0<r<1$. The last coefficient is positive too. Minimize all prefix masses by keeping trial counts as equal as possible. After an even number of full blocks their smallest difference is 0 without the diagnostic and 1 with it. After an odd number it is $L$ or $L-1$ respectively. Giving the next block to the less tried line attains all those minima. A short last block also minimizes imbalance this way. In the odd case the next possible larger imbalance before that block is at least $L$ without the probe or $L+1$ with it, and $\ell\le L$. In the even case the next distinct imbalance is at least $2L$ or $2L-1$ respectively. Endpoints follow by continuity.

Index blocks from zero. On block $2j$ the wrong-address masses are $r^{jL}/2$ without and $r^{jL+1}/2$ with the diagnostic. On block $2j+1$ both are $r^{(j+1)L}/2$. Multiplying the difference by the expected deposit per correct use yields

$$
G_L(H)=\frac{q^2}{2}\sum_{j\ge0:2jL<H}\min(L,H-2jL)r^{jL}.
$$

For $L\ge H$ this gives $Hq^2/2$. For $L=1$ it gives $q(1-r^{\lceil H/2\rceil})/2$. At fixed $L$ and $q>0$ the limit is $Lq^2/[2(1-r^L)]$. At $q=7/8$ the limits for one and two uses per block are $7/16$ and $7/9$. Neither repays a unit. For $L\ge3$ the third use already gives a net gain of $19/128$. Prices are deducted once before the report.

## What the cells teach

In the [reserve experiment](reserves.py), let $E,M$ denote the reserves, $d$ the diagnostic charge, $a$ the command charge, each zero or one, and $o=0,1$ the energy or maintenance pulse. A passive pulse is fair. A cell returns a mark precisely when $E>d+a$, $M>0$ and

$$
\min(8,E-d-a+3(1-o))>2+X,\qquad
\min(8,M+3o)>2+Y.
$$

The independent shocks have $P(X=2)=1/4$ and $P(Y=1)=3/4$, otherwise zero. This single deadline represents a hard threshold for losing functionality. A pulse adds resources from outside. This is a finite accounting rule without a microscopic conservation law.

| Reserves before command | Passive | Direct energy | Direct maintenance |
|---|---:|---:|---:|
| (2,3) | 1/8 | 3/16 | 0 |
| (5,3) | 5/8 | 1/4 | 3/4 |

The learner estimates the mark probability separately for each reserve row, charge and anonymous pulse indication. It multiplies these estimates by the separately learned probabilities of each indication under each command. A common pair of reference pulses aligns reader polarities. The controller gets a calibrated row and has no direct access to either hidden route or future survival.

In the [combined study](inspect_cell.py) the diagnostic and pulse share the same fair hidden switch. For paid decisions use the row $(E-1,M)$. For each provisional report pick the flip with largest estimated return after maximizing over the three commands at each movement. Weight by the measured joint frequency of report, movement and indication for each tested operation and command. Compare with the best unprobed command. Ties favour skipping and passive receipt. The examiner independently evaluates all $2^2 3^4=324$ deterministic paid policies and three unprobed actions on each wiring convention. Random mixtures cannot exceed that maximum.

For example, after payment at (5,3) a directed maintenance pulse succeeds with probability $3/4$ and a misdirected one with $1/4$. The best identification succeeds with $15/16$, giving $(15/16)(3/4)+(1/16)(1/4)=23/32$. At (7,3) the corresponding probabilities are 1 and $1/4$, giving $61/64$. Reassignment to an independent switch with the same diagnostic law leaves the pulse unknown. At (7,3) an uninformed command still achieves $5/8$, exactly the unprobed optimum. The terminal criterion cannot select economy between those ties.

## Coordination can conceal replacement

Keep the [four equally likely settings](../deliberation/math.md), independent of initial preparation and later tapes. The initial local signs have zero single and pair means and triple mean $\eta v$, with setting signs $\eta=(1,-1,-1,-1)$ and visibility $0\le v\le1$. Later local programs get only their local earlier sign and their own tape. No further settings, shared source information or messages. For fixed later tapes each map has form $s_i+b_i x_i$, either a constant sign or a copy or inversion. Its conditional normalized Mermin statistic is

$$
m=v\prod_i b_i-\tfrac12\prod_i s_i,\qquad |m|\le L=\max(v,1/2).
$$

Write $P$ for the joint tape law, $P^*$ for the product of its marginals, and $M,M^*$ for the corresponding means of $m$. Total correlation is $D_{\rm KL}(P\Vert P^*)$ in bits. Apply the same stochastic channel to both laws, emitting a bit of probability $(1+m/L)/2$. By [data processing](https://arxiv.org/abs/1508.06025),

$$
TC\ \ge\ d_2\left(\frac{1+M/L}{2}\ \bigg\Vert\ \frac{1+M^*/L}{2}\right)
$$

where $d_2$ is binary relative entropy. The unscaled signed-parity event gives the supplied bound with scale 1. If only the [local refresh rates](../deliberation/math.md) $r_i$ are known, the earlier $|M^*|\le B=\prod_i\sqrt{1-2r_i}$ still applies. In the unscaled bound use the closest permitted reference mean to $M$, clipping it to $[-B,B]$.

With complete refresh each site's mean output vanishes for either earlier sign. Thus $M^*=0$ and the sharp minimum is $1-h_2((1+|M|/L)/2)$ for $|M|\le L$. For $v\ge1/2$ multiply the earlier signs by masks $z_i$ drawn with probability $(1+(M/L)z_1z_2z_3)/8$. Below that visibility output constants $z_i$ with the bias sign reversed. The masks have fair individual marginals and the entropy deficit is exactly the claimed minimum. At unit visibility the minima for $|M|=0,1/2,3/4,1$ are 0, 0.18872, 0.45644 and 1 bit. Perfect even parity still needs two independent fair bits to prepare its four outcomes. Appending one common unused fair bit adds two bits of total correlation and changes no decision.

If the earlier sign must matter for every fixed tape, only copy and inversion remain. The sharp scale is now $v$ for $v>0$. At zero visibility only $M=0$ survives this restriction. For example, with $v=1/4$, a fully refreshed score of $1/2$ costs one bit of dependence and is possible only by ignoring the original choices. A large score by itself cannot certify persistence.
