# Can we tell whether the same circuit used a return twice?

[Question](README.md) · [Frozen tests](protocol.md) · [Checks](runs.md)

## One binary decision

A classical signal after preparation is available at a splitter. Set the retained sign $i$ and the outward sign $j$ independently by local contacts. A unary transducer sends a response back from $d$ links away. After $2d$ ticks the home operation has both inputs. Its recorded bit is $Y_{ij}$. The [implementation](cut.py) propagates the bits one link per tick. The blank output before contact gives no information. All four entries are physically possible across **separate uses** of a stable classical controller. In particular an identity transducer and an arbitrary binary gate realize any four-bit table.

Hold the controller and nuisance inputs fixed within a comparison. For $z=1-x$ write

$$
a=Y_{xx},\quad b=Y_{xz},\quad c=Y_{zz}.
$$

First change the outward signal, then the retained one. Count disagreements $R=P(a\ne b)$, $L=P(b\ne c)$ and $F=P(a\ne c)$ on this same population. The events below partition all nonconstant binary triples.

| Event | Interpretation at this output | Probability |
|---|---|---|
| $a\ne b=c$ | The return alone makes the full change | $U=(F+R-L)/2$ |
| $a=c\ne b$ | Changing both cancels the effect of the return | $V=(R+L-F)/2$ |
| $a=b\ne c$ | Only the retained input changes the answer along this path | $D=(F+L-R)/2$ |

Indeed $R=U+V$, $L=V+D$, $F=U+D$. The rest have $a=b=c$. Measure both orientations. For AND at $x=0$ the last step changes the answer, while at $x=1$ the first step does. The choice of path matters. A cancellation can be useful error correction. The definition of $U$ says nothing about merit, internal traffic or the fate of a later action. These unsigned comparisons have a narrower scope than a general [causal mediation analysis](https://hsph.harvard.edu/wp-content/uploads/2024/10/MedInt_Ep-3.pdf).

As a control, XOR with one hidden fair sign held through a block. All four isolated outputs are now fair even for a constant transducer. With this mask any pair distribution is fixed by its disagreement rate. The [search](relaycut.json) exhibits the following counts out of two, in order $(R,L,F)$.

| Contrast omitted | Population 1 | Population 2 |
|---|---|---|
| R | (0,1,1) | (2,1,1) |
| L | (1,0,1) | (1,2,1) |
| F | (1,1,0) | (1,1,2) |

Each row changes $U$. These mixtures can be realized by the two nonconstant types that share the doubled contrast, or one type and a constant for the count of zero. Thus dropping any one of these three comparisons can lose identification. If trials have fresh uncontrolled nuisance inputs, even all three experimental marginal distributions need not specify this coupling.

## What if only one command is possible on each individual?

Suppose even the three single-command bit probabilities are known perfectly, but one cannot repeat a trial with the same nuisance values. Put $p=(P(a=0),P(b=1),P(c=1))$ and $w=p_1+p_2+p_3$. Across compatible couplings the sharp interval is

$$
\max(0,1-w,w-2)\ \le U\le\ 1-\max_i p_i+\min_i p_i.
$$

To see this, complement the first reading. $U$ is now agreement of all three. All ones have probability at most the smallest marginal. All zeros have probability at most one minus the largest. Thresholding a single uniform number at the three probabilities attains both simultaneously. For $w\le1$ make the three one-events disjoint. At least $1-w$ of the population must have no ones and this attains it. Complement for $w\ge2$. For the middle slab $1\le w\le2$, its vertices inside the unit cube are precisely the six nonconstant binary triples. At a vertex at least two coordinates must be fixed to zero or one and the third is then integral. Mixing the vertices gives the required marginals and no agreement. Interpolating the extremal mixtures gives every intermediate rate.

Thus three fair response frequencies leave the entire interval $[0,1]$ open. None of these bounds equates a light pulse applied to a mouse with an independently controlled command on one rail.

## Two deadlines change the inference problem

Let each command elicit a binary word at $T$ scheduled contacts. Use the same input tag throughout. Define persistence as the fraction of controllers satisfying $a_t\ne b_t=c_t$ at **every** contact. There is no requirement about intervening ticks. This definition concerns a response pattern. Reapplying one tag to a bank of gates demonstrates that the pattern can occur without one continuously circulating bit.

Complement the baseline word. Put $A=\bar a,B=b,C=c$, so persistence is $\pi=P(A=B=C)$. All paired word distributions determine the sum $s$ of the three word equality probabilities. A triple has either three, one or zero equal pairs. Thus

$$
s=3\pi+P(\text{exactly two equal})=1+2\pi-P(\text{all different}).
$$

For one binary read, three different values are impossible and $\pi=(s-1)/2$. For general words,

$$
\max(0,(s-1)/2)\le\pi\le s/3.
$$

The width increases up to $s=1$ and decreases thereafter. Hence **any two populations agreeing on all pairs differ in persistence by at most one third**. Individual pair tables can give tighter bounds.

### Sharpness with all four commands

For an alphabet of $m\ge3$ words use two exchangeable distributions.

* H chooses all equal with probability $1/3$ and all distinct otherwise.
* L always chooses exactly two equal.

Choose uniformly among ordered triples of the specified type. By symmetry each given pair agrees with probability $1/3$ in both populations. All matching entries are equally probable, as are all mismatching entries. Thus every pair table agrees. H has persistence $1/3$, L zero.

For $m=2^T$ with $T\ge2$ install the four actual output words in command order $00,01,10,11$ as

$$
(\bar A,B,\bar B,C).
$$

Every pair is a function of at most two transformed words. In the reverse orientation the triple is $(\bar C,\bar B,\bar A)$ after complementing its baseline. The same gap holds. At each contact one binary gate indexed by the clock implements exactly the corresponding four entries. No table is available to the reader.

The result includes choosing the second command from the entire first record. For any realized first word the joint probability of that word and the next observation is read from the corresponding pair table. Randomizing the rule mixes these equal laws. The same holds for any number of independent blocks limited to two settings per controller. A persistent identifier permitting a third query on the same controller would change the experiment.

## Recovering the rate with a two-state pointer

A scheduled contact flips a local sign when a mask bit and the incoming transformed bit are both one. Start positive. For three readings of one stable controller apply masks $r\oplus s,r,s$ to $A,B,C$, respectively. Here $r,s$ are independent uniform $T$-bit words. The sign is

$$
Z=(-1)^{r\cdot(A\oplus B)+s\cdot(A\oplus C)}.
$$

A nonzero difference vector has equally many positive and negative parities, by flipping any one corresponding mask bit. Thus $E[Z\mid A,B,C]=[A=B=C]$. The ensemble mean estimates $\pi$. One positive sign leaves ambiguity. For independent blocks the variance of the sample mean is $(1-\pi^2)/n$ for $n$ blocks.

The pointer carries one bit. This protocol also consumes three command sequences, $3T$ residual signal contacts, local baseline inversion, a clock, resettable lines, a stable controller and $2T$ bits of independent programming retained or supplied across the sequences. With serial flights at distance $d$, propagation alone takes $6dT$ ticks. The model omits reset energetics. For this particular linear sign estimator unbiased on every triple, all $2^{2T}$ keys must have equal probability. By [Walsh inversion](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf), the desired delta function of the two differences has constant transform. This does not lower-bound other readout mechanisms. Tying the two masks makes the first mask zero and tests only $B=C$.

Finally retain the controller independently across each gap with probability $\rho$, otherwise draw a fresh independent one from its population. Whenever either gap breaks, only one- and two-command laws enter and the two populations agree. The observed difference therefore falls to $\rho^2/3$. The apparatus can lose the evidence it is trying to acquire.

These are results on matched classical response functions. No accessible statistic here establishes the ontological origin of a supplied bit. No comparison assumes one can copy an unknown quantum state or recreate an individual.
