# Can two receivers share the same strong pair correlation?

**Two 45° cosine tables with a single common outcome at A force a detectable change at BC.** Changing A's setting must change the probability of some joint event at B and C by at least $\sqrt2-1$, about 41.42 percentage points, for some choice of their settings. A copied [two-direction selector](../README.md) attains this minimum. Each receiver separately sees a fair sign.

This is a test of a proposed extension of Particle Love. It places no requirement on a source that gives A two separate outcomes, or on a three-party state whose two pair tables differ from the prescribed ones. It does not demonstrate a physical communication channel. B and C need access to their **joint** record to read the change.

[Question fixed before optimization](protocol.md) · [Constructive check](bounds.py) · [Linear programs](optimize.py) · [All results](results.json) · [Candidate comparison](../../../../../../simulator/candidates/README.md)

## A bound independent of the mechanism

Each setting $x,y,z$ is a bit. Each trial produces one sign each at A, B and C. Fix the two pair distributions AB and AC independently of the unused setting. Allow an arbitrary joint distribution for each setting triple. Write

$$
L=\max_{y,z}\operatorname{TV}(P_{BC|0yz},P_{BC|1yz}),\qquad
S_{AB}=\sum_{x,y}(-1)^{xy}\langle AB\rangle_{xy}
$$

and similarly for AC. Total variation is half the sum of absolute probability differences. Equivalently it is the largest change in the probability of an event. Use a common sign convention before any singlet reversal.

Group the eight terms of $S_{AB}+S_{AC}$ into four expectations, each evaluated on a single setting triple.

| $(x,y,z)$ | Product whose mean enters the sum | Pointwise upper bound |
| --- | --- | --- |
| 0,0,1 | $A(B+C)$ | $1+BC$ |
| 1,0,1 | $A(B-C)$ | $1-BC$ |
| 0,1,0 | $A(B+C)$ | $1+BC$ |
| 1,1,0 | $A(C-B)$ | $1-BC$ |

Each difference of two means of $BC$ is at most $2L$. Consequently

$$
S_{AB}+S_{AC}\le 4+4L.
$$

This argument needs no simultaneous values of a sign under incompatible settings. At $L=0$ it recovers the familiar no-signalling monogamy constraint. See [Toner](https://arxiv.org/abs/quant-ph/0601172) and [Pawłowski and Brukner](https://doi.org/10.1103/PhysRevLett.102.030403). We make no priority claim for the inequality or its use here.

## Exact minimum for the prescribed tables

Fix fair individual signs and $\langle AB\rangle=b(-1)^{xy}$, $\langle AC\rangle=c(-1)^{xz}$, with $0\le b,c\le1$. Then $S_{AB}=4b$ and $S_{AC}=4c$. The bound gives $L\ge m=\max(0,b+c-1)$. For $r=(-1)^{xy}$ and $s=(-1)^{xz}$, assign signs $i,j,k$ the probabilities

$$
P(i,j,k\mid x,y,z)=\frac{1+ijrb+iksc+jkrsm}{8}.
$$

The four possible numerators are nonnegative because $b+c-1\le m\le 1-|b-c|$. Summing out either receiver gives the required other pair. The triple moment vanishes. The BC correlation is $rsm$, which stays fixed for $y=z$ and switches between $m$ and $-m$ otherwise. Thus $L=m$, even without using a triple moment. When $m=0$ all proper marginals are independent of settings outside the marginal.

For the familiar mixture of the local 45° table and the coordinated table, $b=c=1/2+q(1/\sqrt2-1/2)$. The minimum change is $q(\sqrt2-1)$. This calculation concerns those two *specified* tables. It does not estimate a local fraction in nature.

## What the actual copying rule does

Give both receivers the two orthogonal axes as choices. Let A choose the sum or difference diagonal. The shared index selects the larger absolute projection of two isotropic directions onto A's axis. The selected vector has twice the uniform density times that absolute projection. In the plane of the axes the azimuth density is therefore $|\cos(\phi-\phi_A)|/4$. For B on the first axis and C on the second, integrate over the first and third quadrants. The probability of agreement changes from $1/\sqrt2$ to $1-1/\sqrt2$. Equal receiver axes always agree. Inverting both candidate vectors preserves selection, balances every sign and kills the triple moment. The copying rule attains the bound.

The [paired replay](../../../../../../simulator/candidates/sample.json) changed only the sender axis on each of four million input lists. The change in agreement was $0.413856\pm0.000246$ (one estimated simulation standard error). A finite sample can lie below the exact minimum for the distribution. The result rules out a repair that preserves both full pair tables and hides the setting from every subset. A viable extension must change a premise, for example which pair correlations survive a third interaction.

## Independent numerical challenge

[The optimizer](optimize.py) uses 64 free outcome probabilities, 16 auxiliary absolute differences and one maximum. It imposes the pair moments, normalization and individual means. It receives no prescribed BC probabilities. Per cell it minimizes the maximum change twice, with a free and a zero triple moment, then asks whether zero change is feasible. [A separate checker](bounds.py) sums the returned event probabilities directly.

All 225 cells agreed at $10^{-8}$ tolerance. The largest recorded discrepancy or feasibility residual was $1.45\times10^{-15}$ or less. Zero change was feasible in 120 cells and infeasible in 105. The proof covers the intervening contrasts. This is a numerical cross-check in the same project. No independent laboratory or human replication is claimed.

From the repository root with NumPy and SciPy installed, run

```sh
python3 -m foundations.local_dynamics.entanglement.connectivity.choice.coalition.optimize
python3 -m unittest foundations.local_dynamics.entanglement.connectivity.choice.coalition.test_coalition
```
