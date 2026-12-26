# Why a weak distinction between levels can dominate a clock

[Question](README.md) · [Test plan](protocol.md) · [Material derivatives](../scales.md) · [Calculation](odd.py) · [Full archive](response.json)

## Which symmetry would protect the clock?

The [original interaction](../scales.md) still gives a negative static clock ratio. In the proposed medium the local masses and strengths can change together. Binding responds because the same body energy depends on all these variables. The additional question is whether the environment can distinguish two almost degenerate levels.

Suppose the two states transform as a doublet, the only matrix selecting an orientation is $H=\eta\sigma_3$ and the environmental perturbation is a scalar under those changes of basis. A Hermitian response $V$ satisfying $V(UHU^\dagger)=UV(H)U^\dagger$ commutes with every diagonal unitary at diagonal $H$. Hence it is diagonal. Exchanging the states exchanges its entries and sends $\eta$ to $-\eta$. Analyticity at zero then gives

$$
 V(H)=a(\eta^2)I+b(\eta^2)H.
$$

Thus the difference vanishes at least linearly with conversion. A scalar environment can still give the wrong *coefficient*. An independent traceless Hermitian environment $Y$ defeats this argument immediately. The term $V=Y$ is covariant when both matrices transform, and its diagonal difference can stay finite at zero conversion. Basis covariance alone cannot exclude it. These are hypotheses about a possible microscopic origin. The original pole computation uses two channels and an interchange symmetry. It supplies no proof of a larger unitary symmetry or of a scalar environment.

## A strength at each end

Use the [previous calibration](../doublets.json) in each catalogue without a new fit. For level $i$ let $q_i$ be the row of derivatives of its mass with respect to the logarithms of the constituent masses and square roots of the bare strengths. The permutation $S$ exchanges the two neutral entries and exchanges the two strengths. Decompose each row into $q_i^\pm=q_i(I\pm S)/2$. At both the emitter and receiver use

$$
 q_i(t)=q_i^++t q_i^-,\qquad
 P_{si}(t)=q_s(t)W q_i(t)^T=P_0+tP_1+t^2P_2 .
$$

Here $t$ is a dimensionless coupling. For two equal disjoint shells of radius $a$ and separation $r$, $W$ has the original unrestricted eigenvectors and eigenvalues $N e^{-\mu r}[\sinh(\mu a)/(\mu a)]^2$, continued at zero. $N$ counts the scale coordinates. A positive $P$ gives a negative energy shift with the common factor $\gamma/r$. The force coefficient uses the extra weight $1+\mu r$. The common mode sees no change because $q_i^-$ sums to zero. At $t=0$ the two differential field directions are still present in the field energy. The earlier shared model projects the energy and sources to a smaller space.

For each individual emitter $s$ and receiving pair define the mean and beat coefficients

$$
 A(t)=\frac{P_{s1}+P_{s2}}{M_s(M_1+M_2)},\qquad
 B(t)=\frac{P_{s2}-P_{s1}}{M_s(M_2-M_1)},\qquad D=B/A .
$$

The leading universal pole has $A=B=1$. The stationary ratio test uses $|D-1|<0.01$. The mixture adds both unnormalized shifts before forming the ratio. Its error can hide a failure for an individual source. The nearest failure in either sign is obtained from the real roots of $A$, $B-0.99A$ and $B-1.01A$, with zero returned on an initial failure and the reported radius capped at one.

On the regular small-conversion branch the gap is linear to leading order. Under interchange, $W(-\eta)=S W(\eta) S$. The even to odd block is therefore $O(\eta)$ for smooth weights. The difference of the two even receiving derivatives is $O(\eta)$ while their odd difference can stay finite. An oriented source can carry a finite odd derivative as well. After division by the gap the three terms of $B$ are then $O(1)$, $O(t)$ and at most $O(t^2/\eta)$. The last is generically present at fixed finite separation. Its coefficient can vanish for special sources. This explains the square root scale of the tolerated differential coupling where that term dominates. Taking $t=\eta$ tests a possible order of suppression. It does not derive the coupling from a symmetry.

## How large is the effect?

The [signed calculation](response.json) isolates the quadratic contribution by averaging $B(t)$ and $B(-t)$ and subtracting $B(0)$. At $(r,a)=(30,8)$ with three charged species and the instantaneous internal kernel, reducing conversion from 0.001 to 0.0001 multiplied the maximum magnitude by 9.99986 at $t=0.1$, by 0.999986 at $t=\sqrt\eta$ and by 0.10064 at $t=\eta$. The last comparison subtracts nearly equal quantities. Both kernels met the [original intervals](protocol.md).

| Conversion | Radius about zero before the first 1% failure, same geometry and kernel |
|---:|---:|
| 0.01 | 0.529025 |
| 0.005 | 0.375041 |
| 0.001 | 0.168245 |
| 0.0001 | 0.053292 |

The largest difference after changing integration coordinates across the six catalogues at this geometry was $6.14\times10^{-9}$. This is a numerical sensitivity check. At 0.01 conversion the unrestricted ratio misses by 0.03547 for individual sources but only 0.0002975 for mixtures. At $t=\eta$ the individual discrepancy falls to $6.44\times10^{-6}$. **The distance matters.** At $(10,2)$ the radius is 0.008372 and the same $t=\eta$ still misses by 0.01298. At $(100,8)$ the radius reaches the cap.

The [switched-source experiment](receiver.md) changes the geometry to one shell and a point clock. It tests a transient relative to the stationary value of $B$ in that geometry. It cannot inherit a force or ratio measurement from this two-shell experiment.
