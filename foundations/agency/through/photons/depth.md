# When even two complete readings are insufficient

[Study](README.md) · [Initial question](pixels.md) · [Generalization](challenge.md) · [Four cells](lightpixels.json) · [Larger devices](lightdepth.json)

**An observer can learn exactly how often a decision changes under a fresh input and still fail to learn the conditional entropy of that decision.** For four pixels a third reading resolves this particular ambiguity. For larger devices the number of required readings grows without bound in the observation class below.

## What exists and what returns

Each sensor starts with a stored bit $s_i$. The arriving occupancy is $f_i$ and the threshold register is $x_i=s_i\lor f_i$. For the numerical comparison both strings have independent fair entries. A separate Poisson stream of mean $\ln 2$ per pixel has this binary occupancy. An open realization requires a fresh draw given the entire preceding world. A preloaded realization stores the whole input history. The same marginal law describes both. Preparing two indistinguishable histories using a preloaded tape does not imply a way to generate an open draw in software.

A deterministic gate reads $x$ and emits one bit. A remote cell receives it after one step and sends it back over a second link. The local selector acts only on this returning record, toggling cell 0 then 1 or 1 then 0, each initially in the same state. At the intermediate time, the cells identify the chosen route. After both toggles, an AND gives the same answer either way. Cutting the return and supplying an independent replay removes the influence of the original launch on the route while retaining its frequencies. [Executable path and controls](test_pixels.py). The links, initial agreement, gate table, selector, readout, timing and reinitialization are supplied. This is a finite causal circuit. There is no model here for the energy cost or for a biological feedback path.

Fix $s$, and let $p_s$ be the chance of returning 1 over the fresh occupancies. In the live model measure

$$
U=E_s h_2(p_s),\qquad D=2 E_s[p_s(1-p_s)].
$$

A selector may influence the intermediate visit even with **zero difference in task success**. A sealed replica yields exactly the same observations for the same input distribution. If the unused tape is included among the preceding state variables, the sealed replica has zero fresh entropy. None of the following comparisons can establish which kind of source is present.

## A pair of devices one can build on paper

Group four inputs into left and right pairs $(1,2),(4,8)$, using binary mask weights. Gate A accepts masks 5, 10, 7 and 13. Gate B accepts 6, 9, 7 and 13. The first two masks in each table take one input per pair, with even or odd right-side parity. The two common masks omit one right input. No other patterns pass.

| Observation | A | B |
|---|---:|---:|
| Success sets by number fired, 0 to 4 | 0, 0, 2, 2, 0 | 0, 0, 2, 2, 0 |
| Change probability $D$ | 85/256 | 85/256 |
| Conditional bits $U$ | 0.700648 | 0.685329 |

At any common illumination this pair agrees on the output probability. It agrees also under every single labelled clamp and, in a separate passive experiment, on every two-reading law invariant under simultaneous pixel permutations. In particular both devices agree on the chance of changing routes after a redraw. With $s$ retained and fresh $f$ for each of three readings, A gives three ones **3/512 more often**. The total variation between the two three-bit laws is 3/128. Mask numbering matters when building the gates. The exhaustive scan stores a maximizing example in another numbering.

## Why there is no universal finite depth

**Proposition.** Use $r\ge2$ pairs, $2r$ pixels. Let a transversal choose one member in each pair. A accepts the even transversals, B the odd ones. Both also accept the $r$ patterns in which every pixel except a single right pixel fires. Write $t$ for the number of gate readings from a common preparation and $l$ for the size of the union of individually addressed pixel positions. Require the distribution of input columns across the $t$ times to be invariant under all permutations outside the addressed set. Arbitrary correlations across times are allowed. The two full output laws coincide whenever

$$t+l\le r.$$

To see this, compute the probability that any subset of the readings are all ones. List the accepted input masks at those times as rows. An array consisting only of common rows contributes identically. Otherwise there are at most $t-1$ common rows. Each of these singles out at most one pair by its missing pixel. Some pair has neither a named pixel nor an omission. Swap the two columns of the first such pair. Every transversal changes parity and all common rows stay put. This is a weight-preserving bijection, since the choice of pair depends only on the common rows and named positions. Inclusion and exclusion give every mixed string probability. The argument also covers adaptive protocols if each fixed setting sequence on a given outcome path has the stipulated symmetry and budget. It does not cover interleaved inspection of hidden pixels or arbitrary spatial gradients.

**Separation.** Now take uniform stored bits and independent fair refreshes with the stored string held fixed. Only transversal stored strings contribute to differences in $p_s$. A stored pair with both bits set excludes all transversal responses. A stored pair with neither set balances the counts of even and odd admissible transversal completions. For a transversal $s$ with $j$ right bits, the common rows contribute $(r-j)z$ with $z=2^{-r}$. The one admissible transversal contributes a further $z$ to the corresponding gate. Thus for any function $F$,

$$
E_s[F(p_s^A)-F(p_s^B)]
=4^{-r}\sum_{j=0}^r(-1)^j{r\choose j}
 [F((r-j+1)z)-F((r-j)z)]
=4^{-r}\Delta_z^{r+1}F(0).
$$

For $F(p)=p^{r+1}$ this is $(r+1)!\,2^{-r(r+3)}$. It is the probability gap for all ones on the first distinguishing group. Every other length-$r+1$ string has the same absolute gap by expansion of the failure factors and cancellation of lower moments. Total variation is $2^r$ times the gap. For this readout the first accessible difference gets extremely small. At twenty pixels the eleven-reading total variation is $155925/5192296858534827628530496329220096$. Even repeated independent groups require at least $(2a-1)/\mathrm{TV}$ groups for equal-prior accuracy $a>1/2$, by subadditivity of product total variation. Other physical access may cost far less.

For $F=h_2$ this difference is nonzero for every $r$. For $r\ge3$, $(r+1)z\le1/2$ and the derivative of order $m=r+1$ is

$$
h_2^{(m)}(p)=\frac{(m-2)!}{\ln 2}
  \left[\frac{(-1)^{m-1}}{p^{m-1}}-\frac{1}{(1-p)^{m-1}}\right].
$$

Its sign is $(-1)^r$ throughout the open interval. Integrating over the finite-difference cube preserves a strict sign. One can first move the origin slightly to the right for the singular endpoint and take a limit, or integrate directly since the cube volume element near a sum of zero cancels the singular power. At $r=2$, $4^{-2}[h_2(3/4)-3h_2(1/2)+3h_2(1/4)]=(4h_2(1/4)-3)/16>0$.

**A sharp price for addressing.** In a single-reading experiment on $2r$ pixels the worst case requires addressing $r$ positions at once, even just to determine $U$ exactly. The pair above proves necessity for access only through clamps and uniform remaining illumination. For sufficiency, any desired mask has at most $r$ ones or at most $r$ zeroes. Clamp the smaller set. Set the other inputs uniformly to the opposite value, or take an endpoint of their response polynomial. This reconstructs the truth table. It assumes interventions on fired bits and control over the remaining occupancy, including the stored part. Uncontrolled background may invalidate this procedure.

## Computational challenge

The [first search](pixels.py) enumerated all 65,536 gates, partitioned by invariant layer sizes. A uniform response curve determines the number of accepted masks of each weight by the Bernstein basis. For one named clamp, count the accepted masks containing it at each weight. Pair profiles count the joint weights and intersection size of ordered accepting masks, which fix the column multiset. The single-pixel and passive pair arms here are separate experiments. The last row adds all two-pixel clamps, resolving the remaining weight-two masks.

| Available observations, cumulative | Distinct classes | Classes with ambiguous $D$ | Classes with ambiguous $U$ |
|---|---:|---:|---:|
| Uniform illumination curve | 700 | 540 | 540 |
| One labelled clamp | 55,296 | 0 | 2,304 |
| Passive pairs | 55,296 | 0 | 2,304 |
| Two labelled clamps | 65,536 | 0 | 0 |

For $c_s=16p_s$, the exact integer $\prod_s c_s^{c_s}(16-c_s)^{16-c_s}$ determines $U$ and conversely, using $0^0=1$. Equality uses the whole product, avoiding prime factorization and rounded logarithms. A [second search](depth.py) computed all $16^2$ stored and fresh pairs directly per gate. Combining the common illumination curve with the first two moments gives 2,716 classes, 252 still ambiguous in $U$. With three moments it gives 3,004 classes, zero ambiguous. This finite sufficiency result needs the curve, exact probabilities and this four-pixel law. Larger cases use an independent subset transform on complete truth tables through 20 pixels, exact integer moment tests, and explicit column comparisons through eight pixels.

Grouped observations can fail to identify general mixtures, as studied by [Vandermeulen and Scott](https://arxiv.org/abs/1502.06644). Moment matching is also used to bound entropy estimation, for example by [Wu and Yang](https://arxiv.org/abs/1407.0381). The question here concerns a specific physical preparation, access to individual positions and a binary internal route. Priority has not been assessed.
