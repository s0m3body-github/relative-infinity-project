# Does the direction of the ion matter?

[All-direction protocol](directions-protocol.md) · [Certificate](directions.py) · [Exact margins and numerical inversions](emitter-directions.json) · [Underlying model](derivation.md)

The [initial comparison](emitter-shared.json) sampled a grid axis and a body diagonal. The laboratory fixes the direction of the velocity. A lattice generally gives a different direction for the momentum. Here is a bound covering the intervening orientations, under the same point-ion hypothesis and central speed inputs.

## The axial extremum

For each Cartesian component put $z_i=\sin^2(hp_i/2)$ and define

$$
R(z)=4z(1+cz)^2,\quad A(z)=(1-z)(1+3cz)^2,\quad H(z)=R(z)A(z).
$$

Write $u=(hm)^2$, $G=E/m$, $X=uG^2$ and let $\mathbf n$ be the direction of the velocity. The equations for the ascending branch are

$$
H(z_i)=X\beta^2 n_i^2,\qquad X=u+\sum_i R(z_i).
$$

For $c=0$ or $1/6$ and $0\le z\le1/10$, $R$ increases, $A$ decreases and $H$ increases. Indeed $R'\ge4$, $A\ge0.9$, $R<0.42$ and $|A'|\le1$. Define $F=R\circ H^{-1}$ on that image. Then $F(t)/t=1/A(H^{-1}(t))$ is increasing, with limit one at zero. Consequently

$$
X\beta^2\le\sum_i F(X\beta^2 n_i^2)\le F(X\beta^2).
$$

The upper expression is the axial case. The right side of the energy equation minus $X$ is nonnegative at $X=u\gamma^2$ and nonpositive by the axial solution. A root on the branch connected to rest exists between them. To see uniqueness there, $F'=1/(A+RA'/R')\le1/0.795$. Hence the derivative of the sum is below one for these speeds. This proves $\gamma\le G\le G_{\rm axis}$ for any orientation reaching that interval.

## A reproducible rational bound

Take $U=1.001\gamma$ for bismuth and $U=\gamma/(1-2\times10^{-9})$ for lithium. To prove $G_{\rm axis}\le U$, solve $R(z_U)=u(U^2-1)$ and check

$$
A(z_U)(U^2-1)>\beta^2 U^2.
$$

This places $H(z_U)$ above the required axial argument at $X=uU^2$. Both checks use only rational quantities, including $\beta^2$ and $U^2$. The [implementation](directions.py) brackets $z_U$ by 96 bisections and uses the upper endpoint for the decreasing factor. The largest $hm$ is worst. The bismuth bound allows an excited mass up to 420,001 electron masses and lithium up to 12,900. The largest pitches are $2^{-24}$ for $c=0$ and $2^{-20}$ for $c=1/6$. The inequality therefore covers every smaller positive pitch as well. This is a sufficient range chosen after seeing the two-ray study.

For lithium the squared measured product puts the shift between 0 and 1.6 parts per billion. The zero-covariance variance gives an error above 2 parts per billion. The whole predicted soft interval $[-2,0]$ passes the two-error screen. This certificate applies to the soft laser model. The [separate finite-recoil check](shared.py) on the two original directions uses free absorption frequencies and re-solves the speed. It changed the shift by at most 0.000542 parts per billion across the prepared cases.

For bismuth, the soft lifetimes for both coupling conventions lie between $\gamma\tau_0$ and $\gamma\tau_0(1.001)^5$. The certificate widens this interval by a relative rate allowance $10^{-7}$ and tests both ends with just twice the combined laboratory errors. Adding independent rest and cooler errors in quadrature can only widen that screen. The statement covers central inputs, with the published energy and mass brackets used for recoil. It does not marginalize over instrument systematics, spin alignment or unknown rest physics.

### Why the rate allowance is sufficient in this model

On the certified domain $G<1.421$, $\Delta<10^{-5}$ and $\Delta/M<3\times10^{-11}$. The ground energy bound in the [derivation](derivation.md) gives $\omega(k)<3.58\Delta$ since $\omega(p)/E_M(p)<0.72$. First use $\omega(k)\ge2|k|/\pi$ to bound each $|hk_i/2|$ by $3\times10^{-11}$. Then the sine expansion gives $|k|<4\Delta$, with relative photon phase, radial slope, direction (absolute vector error) and face interpolation errors below $10^{-18}$. These are analytical estimates, below typical floating-point resolution.

In the variables $(m,\mathbf p)$ the Hessian of $E$ has norm at most $3/M$ along the recoil segment. Its diagonal part before division by $E$ has entries 1 and $C_i^2+f_i f''_i$ of magnitude at most 1.75. Its other term is the outer product of a gradient of norm at most one. Taylor expansion along $(-\Delta,-\mathbf k)$ bounds the energy remainder divided by $\Delta$ by $3(1+16)\Delta/(2M)<8\times10^{-10}$. The velocity changes by less than $4\times10^{-10}$. Thus the positive radial derivative stays within $5\times10^{-10}$ of $D\ge0.29$ and the root differs from $1/(GD)$ by less than $2\times10^{-9}$ relatively. A crossing exists because the initial excess is positive and the upper momentum bound is strict.

The cubic frequency factor therefore changes by less than $7\times10^{-9}$ relatively, the inverse derivative by less than $2\times10^{-9}$ and the energy normalization by less than $3\times10^{-10}$. The same bounds hold at rest. Dividing the positive integrals still leaves a margin inside the stated $10^{-7}$. This estimate controls the numerical decision separately from the pointwise conservation test.

## Independent numerical route

For each transition and rule, [directions.py](directions.py) solved $K_i C_i=h E\,v_i$ in dimensionless lattice variables using component Newton iterations and a separate energy iteration for 8,192 directions. The largest component error was $4.45\times10^{-16}$ or less. The largest sine of the angle between momentum and velocity reached $1.89\times10^{-4}$ in the improved bismuth test. Every sample satisfied the axial bound within the frozen tolerance. The rational argument is what extends the result to unsampled orientations.
