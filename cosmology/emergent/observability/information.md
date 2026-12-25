# What a predictor needs to retain

Working argument for mathematical review · [Protocol](forecast.md) · [Blinded derivation](blind-math.md) · [One fixed law](hidden-state.md)

## A bound conditional on what the receiver already knows

A physical trial begins with a preparation $s$. Let $o$ be the record available to both encoder and receiver, including any visible calibration, medium tag and history up to release. Fix the future input protocol. Let $S_o$ contain **every** preparation consistent with that record. For bounded input errors use the entire feasible set, even if it overlaps the set for another record. An informed encoder sends one fixed-length label after learning $o$ and $s$. No further updates arrive. The decoder may output arbitrary real answers for each allowed query $q$ up to deadline $T$.

Write $F_q(s)$ for the required reading and $e_q>0$ for the tolerated error. Define

$$
d_T(s,s')=\sup_{q\le T}\frac{|F_q(s)-F_q(s')|}{e_q}.
$$

Within $S_o$ draw an edge for $d_T>2$. Let $N_o$ be the least number of classes containing no internal edge, or infinity if no finite partition suffices. Then

$$
B^*(T)=\left\lceil\log_2\sup_o N_o\right\rceil .
$$

Indeed, equal labels force the two future answers to be within twice each tolerance by the triangle inequality. Conversely, in each class and coordinate, return the midpoint of the infimum and supremum. This meets every tolerance, including equality. Reuse label numbers across records. The construction assumes no restrictions on decoder complexity or choice of a valid code for each record. Loss of signal can be treated as a separate exact symbol. Different required loss sets then conflict. An encoder that sees only $o$ cannot manufacture a hidden bit. If one class fails, that encoder cannot solve the task with any number of bits from $o$ alone.

A pairwise incompatible subset gives a lower bound. If a hidden interval of width $W$ has target histories Lipschitz with constant $M$ in this scaled distance, partition it into at most $\max(1,\lceil MW/2\rceil)$ classes. A single continuous reading with image width $R$ requires at least $\max(1,\lceil R/(2e)\rceil)$ labels. These statements adapt the [covering argument in Hidden Phase](https://github.com/s0m3body-github/relative-infinity-project/blob/aee5ead0a4df7960ecaddce25713525018a90c59/foundations/hidden_phase/paper.md). They concern one-message prediction, not a thermodynamic or computational cost for nature.

## When the last position determines the entire history cost

**Short-time criterion.** Suppose a single hidden parameter $s$ ranges over a compact interval and a smooth real reading $Z$ satisfies

$$
\partial_s\partial_t Z(s,t) = m A(s)t^{m-1}+O(t^m)
$$

uniformly as $t\downarrow 0$. Assume $Z(s,0)$ is common and continuous $A$ has a fixed sign bounded away from zero. For all sufficiently short deadlines every pairwise history distance is attained at the deadline. The exact cost at uniform absolute tolerance $e$ uses

$$
N(T)=\max\left(1,\left\lceil
\frac{|Z(s_{\max},T)-Z(s_{\min},T)|}{2e}
\right\rceil\right).
$$

**Proof.** Integrate the mixed derivative over any two ordered parameters. On a common time interval their difference starts at zero and grows strictly in magnitude. Terminal values therefore form a monotone interval. Cover it with intervals of width $2e$. The same labels work at every earlier time by the midpoint argument. The terminal interval gives the matching lower bound. For several readings, each with this property, apply the full conflict criterion. Different partitions need not coincide.

For an endpoint separation $H T^m+o(T^m)$ with $H>0$, the boundary between zero and positive cost is asymptotic to $(2e/H)^{1/m}$ as $e\downarrow0$. At equality no extra bit is needed. With discrete sample times report the first incompatible sample. The theorem supplies neither a numerical size for the common interval nor a large-time growth claim. If the receiver sees a resolved tag, $S_o$ is a singleton and the cost is zero at all deadlines.

## A continuous unknown interaction

For the first wave comparison, allow $0\le\lambda\le1/3$. The [phase-variable derivation](blind-math.md) retains $\lambda$ through differentiation. Put $w=|W|^2$, $b=w(0)$, $\omega=\cos a$ and $I=\int f'(\omega w^2/2+w^3/6)\,dx>0$. At fixed nonzero drive, smooth dependence on $\lambda$ yields

$$
\begin{aligned}
\partial_\lambda(X_\lambda-X_0)&=\frac{2\delta I}{3Q}t^4+O(t^6),\\
\partial_\lambda(y_\lambda-y_0)&=-\frac{b\delta^2}{3\omega L^2}t^4+O(t^6).
\end{aligned}
$$

Here and for the time-differentiated versions, Taylor's theorem is applied to the differentiated equations. A pointwise expansion alone would not justify differentiating a remainder. The characteristic integral equations have polynomial field and parameter dependence with bounded derivatives on bounded sets. With the smooth localized data, finitely many spatial and parameter derivatives are uniformly bounded on a short interval by the same contraction and linearized estimates as for the original fields. The tap remains nonzero there. Compactness supplies a common interval. Time symmetry applies to the autonomous post-switch continuation.

Both channels consequently admit the exact short-time formula. Their widths scale as $|\delta|T^4$ and $\delta^2 T^4$, respectively. Which one needs more labels depends on **both** tolerances. An off-centre coherence tap, $\operatorname{Im}(\bar u v)$ at $x=1$, instead has a difference starting at order $t^2$ by the second derivative in the [original derivation](proposal.md). It can separate the pair earlier for appropriate resolution. The sampled nine-state experiment does not establish a continuum upper bound at time 1.

## A continuous hidden state with fixed coefficients

Use the [vector extension](hidden-state.md). In the sum and difference basis the launch amplitudes are proportional to $1$ and $e^{-i\theta}$. Neither the two complex sums nor the total intensity contains $\theta$. The charge centre uses an intensity detector summing powers over components. The central clock uses coherent sums. A receiver that can also measure the relative phase of the difference port knows the state already.

Let $p=\sin^2(\theta/2)$. At rest the component currents vanish and the common cubic term sees the total power. The first current derivative for component 2 is $p\delta f\rho'_0$. The extra second derivatives of its two fields are $\pm i\lambda p\delta f\rho'_0$ times the respective initial fields. Their contributions to the second derivative of the total density cancel. The second derivative of the complex cross product in component 2 brings in another factor of $p$ from the initial product. The equations for the total current sum the component cross products. Thus for the same $C$ as in the original comparison

$$
X_p(t)-X_0(t)=C p^2 t^4+O(t^6).
$$

Constant, independent phase rotations of each component preserve the vector equation. Total-density motion therefore depends only on $p$. Complex conjugate choices of the **mixing vector** give identical total-density histories even though the coherent tap can respond differently. On a closed interior interval the derivative criterion applies because $2Cp$ has fixed nonzero sign. At $p=0$ the lower bound degenerates.

**Including the endpoints.** The [separate assessment](vector-review.md) suggests a way to handle this degeneracy. Write each component as its constant mixing coefficient times a normalized pair of fields with common initial data. Continue the normalized equations at zero weight. The background powers are the weighted averages with weights $1-p,p$, and the extra potential in the second pair is proportional to $p$. At $p=0$ both pairs coincide throughout the common existence interval. The parameter derivative of the first pair at zero solves the homogeneous linearized problem with zero initial data. The explicit derivative from the weights is the difference of two equal powers. Consequently the first pair changes by $p^2$ times a smooth function and the difference of pairs has a factor $p$. The total density, hence its first moment, also changes by $p^2$ times a smooth function. This argument uses uniform smooth dependence with spatial decay, as above.

For a fixed nonzero drive, apply the time expansion to the smooth quotient, using time symmetry of the post-switch extension. Differentiating gives $\partial_p\partial_t X_p=p t^3[8C+O(t^2)]$ uniformly on $[0,1]$. Every pair of distinct occupations therefore separates monotonically on a common short interval, including pairs with one endpoint at zero. The terminal-range proof now gives the exact label count for the full continuous family

$$
N_X(T)=\max\left(1,\left\lceil
\frac{|X_1(T)-X_0(T)|}{2\epsilon_X}\right\rceil\right).
$$

Here $X_1$ denotes unit occupation of the second component. This result does not assume monotonicity throughout the numerical interval to time 1. Its derivation needs no fifth-order coefficient for the coherent rate.

The separation can occur here even with common nonzero precision requirements. On a fixed sufficiently short interval the clock variation is bounded uniformly by a constant times $\delta^2$ from reflection symmetry and smoothness. The position span on a nontrivial interior preparation interval is bounded below by a positive constant times $|\delta|T^4$ for small drives, by smooth dependence and oddness. For example, take tolerances proportional to $|\delta|^{3/2}$ in their respective units at a fixed such $T$. Then one common clock forecast suffices while the position label count diverges as the drive and tolerances go to zero together. This last result changes the precision across experiments. It makes no claim of unbounded growth at fixed tolerance and fixed finite time.

A fully observed deterministic initial value problem with a unique continuation and specified inputs is a counterexample to any universal positive information deficit. This construction needs an inaccessible channel. The constitutive law, allowed preparations, type of detector, availability of calibration and permissible message must accompany any physical claim.
