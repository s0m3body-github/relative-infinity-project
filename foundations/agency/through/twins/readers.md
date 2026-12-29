# Can another station replace a second reading?

[Overview](README.md) · [Initial plan](protocol.md) · [Instrument challenge](sectors.md)

One choice per station gives the four tables $P(A,B\mid x,y)$ across trials. We want the probability of a different local answer under a change of input. The answer depends on what survives the first operation. All bounds below concern population probabilities. They assume the two settings are independent of each other and the preparation.

## A classical device with a fixed table

Suppose each preparation fixes binary local replies $A_0,A_1,B_0,B_1$ with no input from the other station. Write $t=P(A_0\ne A_1)$. For each $y,b$ take $m=P(B_y=b)$, $u=P(A_0=1,B_y=b)$ and $v=P(A_1=1,B_y=b)$. Require consistent single-site marginals. Within this stratum the disagreement mass lies in
$$
[|u-v|,\ \min(u+v,2m-u-v)].
$$
This follows by overlapping the two sets of ones as much or as little as possible. Sum the endpoints over $b$ and intersect the resulting intervals over $y$. An empty intersection rejects the fixed local table.

Every remaining $t$ works. First distribute its mass within the allowed intervals for each $y$. The joint law of $A_0,A_1$ is fixed by their two marginal means and $t$, so every construction has the same marginal on that pair. Draw the $B_y$ independently given this pair from their constructed conditionals. This glues any finite number of columns. For integer counts $n$, $nt$ has the parity of the sum of the two A counts. All counts with that parity in the interval can be reached by matching histories inside each A cell.

If a fresh input bit has probability $q$ of one independently of the table, $H(A_X\mid\text{table})=t h_2(q)$. Supplying $X$ to the conditioning record reduces that entropy to zero. The table could be entirely preloaded.

The [enumeration](twinpairs.json) used every multiset of eight local programs, covering 490,314 mixtures and 157,641 distinct tables of observable records. The second reader tightened 117,896 intervals and fixed $t$ exactly on 81,056. All permitted integer counts were attained. Separate linear programs over five-bit tables recovered both endpoints with three reference settings in 81 cases. These counts describe the chosen grid.

### A calibration that can give the wrong answer

Let $A_x=H\oplus(Gx)$ for a fair polarity $H$ and independent switch $G$ of mean $t$. A second reader shares both and flips its result with independent probability $\eta$. At equal settings the mismatch is $\eta$. Across settings it is $\eta+(1-2\eta)t$. With probability $r$ of independently replacing the second reply by a fair bit in between reads, the measured mismatch moves a fraction $r$ of the way to one half.

The [two-path test](twinroute.json) recovered the effective switch in 1,320 of 1,650 conditions. At $\eta=1/2$ the paired records carry no such contrast. Complementing the switch on **both** paths preserves the equal-input calibration and returns $1-t$ in place of the intended $t$. In 640 conditions this misidentified the pre-fault switch. A good agreement check need not certify the underlying mechanism.

## Quantum readouts with specified state update

Use two local projective sign observables $A_0,A_1$. For a Lüders update that leaves the projected state intact, the probability of disagreement on a later change is $t=(1-c)/2$, where $c=\langle A_0A_1+A_1A_0\rangle/2$. Multiply the two projectors in measurement order and sum over the signed first result to obtain this [sequential correlator](https://arxiv.org/abs/1302.6223). It refers to an actual sequence on one system.

For each remote setting let $u=E_{0y},v=E_{1y}$. The real inner products among unit vectors $A_0\psi,A_1\psi,B_y\psi$ must form a positive semidefinite Gram matrix. Purify mixed preparations if needed. Its determinant requires
$$
uv-\sqrt{(1-u^2)(1-v^2)}\le c\le uv+\sqrt{(1-u^2)(1-v^2)}.
$$
Intersect the intervals over $y$. For correlators alone, or with unbiased marginals, this is sharp. Choose two real unit vectors with inner product $c$, then choose each remote vector with the prescribed projections and a remaining perpendicular component. At $c=\pm1$ the projections coincide up to sign. Use the corresponding Pauli observables on a Bell pair with the remote matrices transposed. Extra specified biases can constrain this construction. See the [correlator criterion](https://arxiv.org/abs/quant-ph/0309137) and [effective incompatibility bounds](https://arxiv.org/abs/1702.06845).

Using the norms of the local sum and difference vectors gives $|S|\le2(\sqrt{t}+\sqrt{1-t})$. Thus the quantum maximum fixes $t=1/2$ for this update. Among 83,521 [correlator quadruples](twinspin.json) in steps of $1/8$, 68,617 were quantum feasible and 52,513 allowed local tables. The ranges differed in 39,704 of the latter cases. The quantum interval collapsed to a point on 19,400 quadruples. Both quantum endpoints were constructed with worst residual below $2.14\times10^{-14}$. Another 2,162,688 settings and preparations tested the [marginal bound](information.md), including biased states.

## Repeatability can conceal a rewrite

Keep the initial Bell pair and an invariant two-dimensional local sector with $Z,X$. Allow the first measurement to prepare another state in the eigenspace of the result. The next setting arrives **after** preparation. The separated first records and a perfect immediate repeat cannot detect this change.

* With no spare states a repeatable result fixes the outgoing ray, so $t=1/2$.
* A spare dimension carries a definite pair of signs. Only one sign per initial setting can use it. Hence $1/4\le t\le3/4$, with either extreme available by choosing the extra signs.
* Two spare states carrying $++$ and $--$ allow $t=0$. Using $+-$ and $-+$ instead permits $t=1$. Randomly mixing with a return to the original sector gives the intervening values across instruments.
* To attain both endpoints while holding the observables fixed requires all four joint eigenspaces. They are mutually orthogonal and have zero projection into the initial sector. Four extra dimensions suffice. This necessity also covers noncommuting extensions because certainty of both signs requires support in the joint eigenspace.

All 341 ordered allocations of diagonal flags through four spare dimensions were tested. Exactly 24 supported both extremes. The state count concerns the measured system and excludes the machinery needed to rewrite it.

## A control sensitive to that rewrite

Let $u=1-2e_{\rm repeat}$ and $w=1-2t_{\rm after}$ be the signed agreements for repeated and changed inputs on matched ensembles. Let $c'$ be the mean half anticommutator **after** the first operation. In a direct sum over prepared histories take the post-read state vector multiplied by the first outcome sign, and the same vector without that sign acted on separately by the repeated and changed observables. Weight each history by the square root of its probability. The three unit vectors have inner products $u,w,c'$. Thus
$$
(w-c'u)^2\le(1-c'^2)(1-u^2).
$$
A qubit tilted in the plane of the two observables reaches either endpoint. At perfect repeatability $w=c'$. An earlier value $c$ can replace $c'$ only with a preservation guarantee. With bounded drift intersect $[c-\Delta,c+\Delta]$ with $[-1,1]$ and take the union of allowed $w$ over that interval.

A separate preparation permits an auxiliary qubit in $|+\rangle$ to control $A_0 A_1$. Its X mean gives the real expectation of this product, exactly $c'$. This requires coherent access to the operations, a matched ensemble and an extra readout. [The instrument check](twinsectors.json) included 1,105 tilts and 17 reset settings. Its largest discrepancy was below $5.27\times10^{-9}$. No quantum instrument was inferred from the sleep recordings.
