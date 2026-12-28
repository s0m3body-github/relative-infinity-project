# What the actions can certify

[Study](README.md) · [Registered design](protocol.md) · [Resampling extension](renewal-plan.md) · [Checks](runs.md)

## Two arrivals and a return

The [learner](learner.py) has two hidden units with separate inputs. For cue $x$ and weights $w_0,w_1,v_0,v_1\in[1/2,2]$ put

$$
h_i=\tanh(w_i x_i),\qquad z_i=v_i h_i,\qquad z=z_0+z_1 .
$$

Route $A$ delivers contribution $z_A$ first. The provisional and completed choices are the nonnegative signs of $z_A$ and $z$, with zero classified positive. Their XOR is the report $R$. Given a subsequent target $y$, let $d=1/(1+e^{-z})-y$. The online update subtracts $1/16$ times the gradients $d v_i x_i(1-h_i^2)$ and $d h_i$ respectively and projects back to the weight interval. Both features enter once. By induction **any** order policy with the same initial weights and labelled examples gives the same completed learning history. This does not cover more general floating-point sums, stateful feature extraction or training on provisional answers.

On $x=(2,-1/16)$ the positive contribution is at least $\tanh(1)/2>1/4$ and the other has magnitude at most $1/4$. Thus $R=A$ throughout learning. Swapping magnitudes reverses that relation. Aligned positive cues force $R=0$. On all cues an extra tap can reconstruct the first sign from the corresponding hidden activation. The bypass uses that path and the final answer. A still simpler wire suffices only on the anchor cue.

Write $J$ for a stored preference and $U$ for the OR of $m$ fair proposals. The one-bit action returned to the next input selector is

$$
A'=(R\oplus J\oplus E)U,\qquad q=P(U=1)=1-2^{-m},\quad P(E=1)=e .
$$

The reference labelled $m=0$ forces $U=1$. The flip $E$ is independent. A report inversion changes the action exactly when $U=1$. It always changes whether forcing $U$ would matter. For $J=0$ on the anchor, the conditional mean of the action sign is $1-q+q(1-2e)(-1)^A$. With $H$ identical returns the conditional mean becomes $s+b(-1)^A$ where

$$
k=q(1-2e),\qquad s=(1-q)\sum_{j=0}^{H-1}k^j,\qquad b=k^H.
$$

Flipping the first report changes the sign of $b$ at that site only. This intervention does not change $s$. For $J=1$ reverse the sign of $k$ at each step. An independent fair report each step sets $b=0$ and $s=1-q$. A missed deadline forces route zero.

## What must be distributed?

Use the [Mermin experiment](https://doi.org/10.1103/PhysRevLett.65.1838) in its [three-player game form](https://arxiv.org/abs/quant-ph/0306042). Settings $x$ are uniform on $000,011,101,110$ and independent of all prior devices and common randomness. A site measures Pauli $X$ for zero or $Y$ for one. The density matrix on $000,111$ has diagonal entries $1/2$ and real off-diagonals $v/2$ with $0\le v\le1$. The [projection code](veto.py) uses the full eight-dimensional basis. Analytically, products involving fewer than three of these off-diagonal operators have zero mean. The full product interchanges the support vectors with phase $i^{\sum x_i}=\eta_x$ on this promise. Thus the initial signs have only one nonconstant moment, $v\eta_x$.

For independent site processing with the same affine response, the final signs $Z_i$ have means $s$, pair moments $s^2$ and triple moments $s^3+\eta_x d$ where $d=vb^3$. For $z_i\in\{-1,+1\}$,

$$
P(Z=z\mid x)=\frac{\prod_i(1+s z_i)+\eta_x d\prod_i z_i}{8},\qquad
M=\frac14\sum_x\eta_x\,\mathbb E[\prod_i Z_i\mid x]=d-s^3/2 .
$$

All proper subsets have exactly the independent-control law, including their local histories if the later processing remains private. Inverting one live report changes $d$ to $-d$. For a given setting this gives total variation $|d|$ on the **final triple** and zero on either one or two final signs. A single site retaining the initial sign as well can detect a change of its local transition law.

The four signed terms defining $4M$ multiply to $-1$ for any deterministic local setting tables. Each of the six table entries occurs twice. Thus $|M|\le1/2$ for all mixtures, including arbitrarily large common random tapes independent of the settings. The learner's source is entangled. No local operation communicates the settings. A central simulator with all three settings can sample the joint law. A single site given a second question can infer the third and flip its share of a prearranged uniform even-parity mask to meet the required parity. This reproduces the ideal distribution. The exclusion needs the specified separation and independence.

## Does the ordinary statistic miss a stronger test?

For the four promised settings, $0\le s\le1$ and $0\le d\le (1-s)^3$, the final law is compatible with local setting tables **if and only if** $2d\le1+s^3$. The domain already imposes positivity. We do not claim this for additional settings, retained trajectories, unequal biases or arbitrary three-site states.

Here is a finite rational certificate. Average a candidate local simulation over all site permutations. This preserves the target, so the search loses no feasible point. The six signs of a deterministic table give 64 vertices before averaging and 20 distinct averaged points. In homogeneous coordinates use the constant, two single-sign sums, three pair sums by settings, and two triple sums. Their multiplicities are $1,3,3,3,6,3,1,3$. All appear in the allowed contexts. The target is

$$
(1,3s,3s,3s^2,6s^2,3s^2,s^3+d,3(s^3-d)).
$$

These moments recover each binary distribution by sign expansion. The [integer search](faces.py) enumerates every seven-element subset of the 20 points. Seven independent homogeneous rows with a strict supporting side certify affine dimension seven. Every facet contains such a subset. Discard dependent sets and normals with vertices on both sides. Primitive inward normals yield [29 facets](facets.json). At $d=0$ independent bits already realize the point, so only facets decreasing in $d$ can exclude it.

Twelve distinct upper comparisons remain after substitution. Two are precisely positivity and Mermin. For $s\in[0,1/4]$ substitute the Mermin upper bound into the other ten, then substitute the positivity bound on $[1/4,1]$. It suffices that the substituted bound dominates the smaller of the two. Each resulting cubic, after positive rescaling, has nonnegative Bernstein coordinates. For $[l,r]$ these are

$$
f(l),\quad f(l)+(r-l)f'(l)/3,\quad f(r)-(r-l)f'(r)/3,\quad f(r).
$$

The cubic Bernstein basis is nonnegative. The [continuous check](renew.py) records all twenty rational quadruples in [the proof row](renew.json). Independently, at 129 biases a linear program proposed support sets. Rational elimination recovered nonnegative mixtures, verified a tight supporting inequality and expanded each mixture back to all 32 raw conditional probabilities. This proof uses finite enumeration and exact arithmetic after the support search.

## How much influence can later choices have?

Allow any local program after the first measurement. Its inputs are one initial sign $X_i$, fixed parameters, and a private tape $U_i$ independent of the other tapes, source and questions. There is no further setting input. The output is one final sign $Z_i$. Include all subsequent private noise in the tape. Write $\mathbb E[Z_i\mid X_i]=s_i+b_iX_i$. With the initial outcome fixed, replace the tape by an independent copy. Let $r_i$ be the unconditional probability that this changes the final action. Independent resampling conditional on $X_i$ gives

$$
1-2r_i=\mathbb E[Z_i(U_i)Z_i(U'_i)]=s_i^2+b_i^2.
$$

Resampling only the last independent part of the tape gives a weakly smaller change probability, by conditioning on the prefix and applying Jensen's inequality. Since the final statistic is $M=v\prod_i b_i-\frac12\prod_i s_i$, the triangle inequality and Hölder's inequality give

$$
|M|\le\prod_i(|b_i|^3+|s_i|^3)^{1/3}\le\prod_i\sqrt{1-2r_i}.
$$

The second inequality compares the third and second norms in two coordinates. Independent random inversions at $v=1$ attain equality because all biases vanish. Thus violating the local bound demands mean resampling probability below $(1-2^{-2/3})/2$. This is an upper bound on **private resampling of one final bit**. Other records may hold the earlier evidence without this constraint.

For the original OR policy at $v=1,e=0$, put $p=q^H$. Then $s=1-p$, $b=p$ and $M=p^3-(1-p)^3/2$ increases strictly with $p$. Exceeding $1/2$ requires $p$ above a fixed interior root. Therefore the minimum positive $m$ is $\log_2 H+O(1)$, by solving $1-2^{-m}>p_*^{1/H}$. Flipping a specified proposal bit changes the final action with probability $q^{H-1}2^{-m}$ because the initial order must be one, all other proposals in that round zero, and every other round open. The individual influence is of order $1/H$ at minimum width. Any fixed $0<e<1/2$ bounds $b$ by $(1-2e)^H$, eventually preventing a violation even with unlimited width. No time, energy or precision advantage follows from the width alone.

## A coordinated counterexample and an override bound

Allow an even-parity triple of later bits, generated as $(u,w,u\oplus w)$ with independent balanced $u,w$. Each site XORs its share with its report. Every individual action is refreshed, and any pair of shares is independent. The product of the three signs is unchanged on each trial. Resampling the **whole shared preparation** changes each action with probability $1/2$ while $|M|=1$ for ideal initial visibility. This violates the private-input premise. Two shared classical bits per round suffice, with the shares distributed before settings arrive. Every action still depends on the first sign at fixed tape.

Now allow arbitrary correlated later tapes independent of the initial outcomes and settings. Fix all their values. Each site has only four possible maps of its first sign. Three copies or inversions give $|M|=v$. A mixture of constant and nonconstant sites gives zero because all proper initial products have zero expectation. Three constant sites give magnitude $1/2$. If $p$ is the chance that **at least one** site's map is constant, convexity gives

$$
|M|\le (1-p)+p/2,\qquad p\le2(1-|M|).
$$

Mix a perfect positive strategy with three constants whose product is negative to attain the bound at $v=1$. At $|M|=1$ only copies and inversions with common net parity survive. An action can change on every trial under a forced later bit and still never override its earlier dependence. These results concern counterfactual dependence in a specified model. An action constant in its first argument may be controlled by many other causes. Nothing in this calculation identifies a conscious subject.
