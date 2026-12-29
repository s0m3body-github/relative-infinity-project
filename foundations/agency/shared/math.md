# Can the order of calculation change the amount of openness?

[Question](README.md) · [Registered tests](protocol.md) · [Pair evidence](jointscale.json) · [Four records](jointword.json)

## The conditioning state

Fix a physical event boundary and the inputs. Let $X$ include the complete world immediately before that event, down to any already prepared tickets. The event has finite record law $K_x(y)$. Conditioning on $X$ is an operation in the mathematical account of the world. The embedded receiver cannot inspect $X$. All quantities below are first calculated at fixed $x$, then averaged if the preparation varies.

For a binary result with probability $p$ of one the [existing assignment](../aspect/README.md) uses $U=4p(1-p)$ for its openness factor. This note treats that factor alone. The remainder of the assignment needs separate tests of influence and return.

## Failure of ordinary addition

A plausible way to use the binary rule twice for a word $(A,B)$ is

$$
L_{AB}=U(A)+\sum_a P(a)U(B\mid a).
$$

For nonconstant binary $A$, the conditional mean of $B$ is affine in $A$. Its slope is $\operatorname{Cov}(A,B)/\operatorname{Var}(A)$. Total variance therefore gives $L_{AB}=U(A)+(1-\rho^2)U(B)$ for nonconstant $B$ with correlation $\rho$. Thus

$$
L_{AB}-L_{BA}=\rho^2[U(A)-U(B)].
$$

A constant register contributes zero in either order. For weights $(2,0,1,1)$ on $00,01,10,11$, the totals are $3/2$ and $17/12$. The word probabilities and the physical event are unchanged. If an actual device has a directed edge $A\to B$, the sequential sum can instead describe costs along that particular physical chain.

### Sharp largest discrepancy for any pair

Complement and exchange the bits so their one-probabilities are $p\le q\le 1/2$. For fixed marginals the joint probability of two ones lies in $[0,p]$. The two endpoint covariance magnitudes are $pq$ and $p(1-q)$. The upper endpoint gives the larger magnitude and corresponds to nested events.

Write $s=1-2p,\ t=1-2q$. It suffices to maximize

$$
(s^2-t^2)\frac{(1-s)(1+t)}{(1+s)(1-t)},\qquad 0\le t\le s\le1.
$$

The objective goes to zero at $s=1$ and $s=t$, including the shared corner because $\rho^2\le1$. At $t=0$ and $0<s<1$ the inward derivative is positive. At the interior maximum the two log derivatives give

$$
s(1-s^2)=s^2-t^2=t(1-t^2).
$$

Subtracting and dividing by $s-t$ gives $s^2+st+t^2=1$. Substitution gives $d=s-t=st$, hence $d^2+3d=1$. The unique positive solution $d=(\sqrt{13}-3)/2$ gives $s,t=(\sqrt{1+d}\pm d)/2$, both admissible. Substitution gives the sharp bound

$$
\boxed{d\sqrt{1+d}(1-2d)=0.1363158317799\ldots}.
$$

**Rejected calculation.** I initially used $(3-\sqrt5)/2$ in the bound. The first run returned 0.106001126272, below the actual discrepancy $3645/26752$ for weights $(0,9,45,10)$. That value of $d$ solves the wrong quadratic. The [corrected interval](budget.py) brackets both radicals with integer square roots and checks the stationary equation. The counterexample remains a [regression test](test_budget.py). On all 47,905 laws of mass 64, exactly 45,392 have unequal totals. The finite maximum is below the lower endpoint of the analytic enclosure.

## Two consistent choices, with different meanings

**Preserve the binary number.** Draw two independent words from the same conditional law. Twice their probability of disagreement is

$$
G(K)=2\left(1-\sum_y K(y)^2\right).
$$

It reproduces $4p(1-p)$. A difference first appears in $A$, or both draws reach the same $a$ and differ later. Therefore

$$
G(A,B)=G(A)+\sum_a P(a)^2G(B\mid a).
$$

The **square** charges for the two draws reaching that branch. The identity iterates to every order, including dependencies and deterministic copies. For the pair above $G=5/4$. For $m$ independent fair bits $G=2(1-2^{-m})$. This is twice the order-two Tsallis entropy in the convention $S_2=1-\sum p_i^2$. It saturates, so its scale cannot serve as a count of independent bits.

**Preserve ordinary averaging.** Require the binary score $f$ to be nonnegative, symmetric, continuous, zero at certainty and one on a fair bit. For every three mutually exclusive outcomes with masses $x,y,z$, compare a test of the first outcome followed if necessary by the second, and the reverse. Binary order invariance gives

$$
f(x)+(1-x)f(y/(1-x))=f(y)+(1-y)f(x/(1-y)).
$$

Zero branches have zero weight. Define a finite score by refining probabilities along any binary tree and weighting each split by its reach probability. The displayed equality, applied to the three subtrees at a rotation, preserves that score. Internal subtree terms keep their original unconditional weights. Child swaps follow from symmetry. Rotations and swaps can isolate any leaf at the root and recursively order all other leaves. The result is independent of grouping. Continuity extends to zero mass because $f$ is bounded. Refining one leaf of mass $p$ therefore adds $p f(t)$ for a conditional split $t,1-t$.

These are the hypotheses of [Faddeev’s theorem, as stated by Baez, Fritz and Leinster, theorem 5](https://math.ucr.edu/home/baez/information_loss.pdf#page=7). The normalization forces Shannon entropy in bits. It adds across independent events. One cannot keep both the original binary number and the ordinary weighting for arbitrary factorizations.

[Four-register enumeration](word.py) checks all 24 permutations of all 65,535 nonempty uniform supports on 16 words. For $n$ equally weighted paths, $2^{nH}=n^n/\prod_y c_y^{c_y}$ with counts $c_y$. Each conditional branch having $l,r$ paths contributes the exact ratio $(l+r)^{l+r}/(l^l r^r)$, with $0^0=1$. Cross multiplication checks entropy. Counting ordered pairs whose first difference occurs at this branch checks $G$. Both agree in **1,572,840** order evaluations. The ordinary variance sum varies on 59,768 supports, with largest spread $2/15$ in this family.

## Why ordinary records cannot calibrate either score

Let $P=\mathbb E K_X$ be the word law accessible after a fixed public history. An observer with just that history can bound the conditional score by

$$
G(P)-\mathbb E G(K_X)=2\sum_y\operatorname{Var}(K_X(y))\ge0.
$$

Both endpoints and every intermediate value are possible in the unrestricted source class. With a hidden flag of probability $\lambda$, draw afresh from $P$ on flagged trials. Otherwise use a sealed ticket drawn from $P$ in advance. Then the observed law stays $P$ and the mean conditional score is $\lambda G(P)$. The same interpolation holds for Shannon entropy. For controlled experiments the construction requires an allowed implementation for each branch. The [cluster example](../../present/answers/records.md) supplies a setting-independent bank of programs.

Thus two independent ordinary trials measure $G(P)/2$ by comparing their records. They measure $\mathbb E G(K_X)/2$ only if the conditional draws really share the same prior state or the conditional law is already determined by the public history. A physical reset which also renews private tickets changes the comparison.

## Who gets credit?

Averaging conditional entropy increments over all orders gives the Shapley allocation for the joint entropy set function. Two independent fair bits and their XOR each receive $2/3$ bit. Every pair is independent, yet each last increment is zero. Four independent bits each receive one bit. Four copies of one fair bit each receive $1/4$.

There is a direct impossibility even without choosing an allocation formula. If shares add to one for a single fair event and exchangeable records receive equal shares, two copies each get $1/2$. Duplicate only the first copy on a passive display. All three are exchangeable in the record law, so the untouched second share must fall to $1/3$. Its physical connections never changed. Consequently conservation, distributional symmetry and immunity of other shares to copying cannot all hold on records alone.

Replication effects are established in [work on allocation in cooperative games](https://arxiv.org/abs/2006.14583). The [receiver experiment](receiver.md) asks what interventions add beyond distributions, a distinction also made in [Janzing, Minorics and Blöbaum](https://proceedings.mlr.press/v108/janzing20a.html). Nothing here establishes a unique division into subjects.
