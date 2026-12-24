# What fixes the rule for reversal?

Use a single ordering parameter $t$. At each location $x$ the two complex amplitudes $u,v$ move right and left at unit speed. A local linear coupling reverses them at rate $m$. A local phase depends on the density moving in the same direction with weight $d$ and on the opposite density with weight $1-d$. With $R=|u|^2,L=|v|^2$,

$$
i(\partial_t+\partial_x)u=mv-g[dR+(1-d)L]u,\qquad
i(\partial_t-\partial_x)v=mu-g[dL+(1-d)R]v.
$$

Units give $m=g=1$ away from a load. Complex phase, linear reversal, cubic interaction, one space dimension, a continuous amplitude and a constant signal speed are inputs. [The earlier two-direction argument](../README.md) motivates looking here. It does not imply these equations. The $d=0$ limit is the classical massive Thirring system up to conventions. The $d=1/3$ case has the familiar optical ratio between the two nonlinear terms. See [Aceves & Wabnitz on optical gap solitons](https://doi.org/10.1016/0375-9601%2889%2990441-6) and [Pelinovsky & Shimabukuro on the integrable case](https://arxiv.org/abs/1304.1748). We use these established equations as controls. Stability results for restricted solitary waves cannot be assumed for every preparation here.

## A local condition selects one interaction

Write $p_u=\mathrm{Im}(u^*\partial_x u)$ and similarly for $v$. The equations give conserved amount density $R+L$ with current $R-L$, momentum density $p=p_u+p_v$ and energy density

$$
h=p_u-p_v+2m\mathrm{Re}(u^*v)-g[(1-d)RL+d(R^2+L^2)/2].
$$

For static coefficients the energy flux is $-\mathrm{Im}(u^*\partial_t u-v^*\partial_t v)$. Substitution gives

$$
j_E=p-gd(R^2-L^2).
$$

If the same quantity carries energy and supplies momentum for **every** local preparation in these units, then $d=0$ wherever interaction is present. Balanced states alone cannot decide. The equality is an additional physical principle which already contains part of the desired relativistic structure. Checking this implication avoids selecting $d$ from laser residuals. The free dispersion has both energy signs. A positive conserved amount does not guarantee positive energy.

## Compare a clock that drifts with one at rest

Take $a=Q/4$ for integrated conserved amount $Q$, $s=\sinh y$, $G=\sqrt{1+s^2}$, $V=s/G$, $C=1+2ds^2$, $\alpha=aC$, $\xi=Gx-st$. A continuum profile on the positive clock branch $0<\alpha<\pi/2$ has

$$
\phi=\arctan[\tan(\alpha/2)\tanh(\sin\alpha\,\xi)],\quad
\phi'=\cos(2\phi)-\cos\alpha,\quad A^2=2\phi'/C,
$$

$$
\theta=\cos\alpha(sx-Gt)+4dsG\phi/C,\qquad
u=\sqrt{G+s}\,A e^{i(\theta+\phi)},\quad
v=\sqrt{G-s}\,A e^{i(\theta-\phi)}.
$$

Substitution uses $G^2-s^2=1$ and $A'/A=-\sin(2\phi)$. Integrating the density gives $4[\phi(\infty)-\phi(-\infty)]/C=4a$. At the centre $x=Vt$ the negative phase slope is $\cos\alpha/G$. The rest rate is $\cos a$. The numerical evolution only uses the profile to prepare the initial state and to compare the result. A clock here means a phase compared with a reference, sampled at the observed centre. The extra receiver in [the signal calculation](probe.py) has its own dynamics.

Integrating $p$ gives

$$
P=4as\cos\alpha+4(s+4dsG^2/C)(\sin\alpha-\alpha\cos\alpha)/C.
$$

Hence $M_i=(\partial P/\partial V)_{V=0}=4\sin a+16d(\sin a-a\cos a)$. The rest energy is $E_0=4\sin a$. At $d=0$ the moving branch has $E=G E_0,P=sE_0$ and relative rate $1/G$. This is a joint statement about that family of shapes. A general excited pulse can transport $Q$ and energy at different speeds.

## Which part of the process should an external load affect?

In a uniform static load, rescale space by $m$ and the field by $\sqrt{m/g}$ at fixed $Q$. The rest energy becomes $E_0(Q)=4m\sin(ga)/g$. The phase rate $m\cos(ga)$ is exactly $\partial E_0/\partial Q$. If $m(0)=g(0)=1$ and $U$ is the imposed dimensionless load, the first-order weight $W=\partial_U E_0$ obeys

$$
W/E_0=m'(0)+g'(0)(a\cot a-1).
$$

**Requiring all sizes to fall alike at $d=0$ forces $g'(0)=0$ within this ansatz.** The function $a\cot a$ varies with $a$. The common normalization $m'(0)=1$ fixes the field unit. Coupling only the reversal rate therefore gives $W=M_i$ and scales every rest phase together. Scaling both coefficients gives $W=4a\cos a$. These statements assume a slowly varying field, weak acceleration and motion along the stationary family. They supply no source equation for $U$. Finite error bars and a finite set of materials cannot enforce the exact identity.

## What an independent passing signal reads

For a distinguishable right-moving channel with unit-normalized shape $w$ add $-q|w|^2[dR+(1-d)L]$ to the energy and let $i(\partial_t+\partial_x)w=-[dR+(1-d)L]w$. The reciprocal phases on the two original channels have coefficients $qd$ and $q(1-d)$. A complete passive crossing gives the phase $2a[1+(2d-1)V]/(1-V)$ by integrating the travelling density along a ray. The signal moves at unit speed by construction.

For $d=0$ the integral is $Q/2$ even for a changing localized pattern that the ray overtakes completely. Along a right-moving boundary the amount on its left grows at density minus current, namely $2L$. Conversely the added phase of the pattern can be written as $q/2$ times the cumulative normalized probe density from $x$ to infinity. Its derivative along right-moving paths vanishes and along left-moving paths equals $q|w|^2$. Both components thus acquire the same final $q/2$ after full passage. The phase is insensitive to the internal rate. This receiver by itself cannot read the moving clock, a limitation that matters for the objective and observer split.
