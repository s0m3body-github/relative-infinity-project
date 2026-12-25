# Can an active measurement uncover a hidden phase at release?

**Prospective measurement test · 25 December 2026 UTC · Relative Infinity Project**

This is a new, deliberately invasive experiment on the [fixed interaction](hidden-state.md), after work on the passive clock and motion records. It uses no hidden difference port. The outcome of this pulse test is unknown at registration. OpenAI Codex contributed to the design. This ideal rotation has no claimed laboratory implementation.

## Why perturb the clock?

In the model each component obeys $\partial_t\rho_j+\partial_x J_j=0$, with $J_j=|u_j|^2-|v_j|^2$. Any localized time-independent density on the line has constant, hence zero, current in that component. Thus the current-dependent term vanishes on all such stationary solutions with real static mass. Even an entire family of stationary profiles and absolute frequencies cannot identify its coefficient by those data alone. This reasoning does not cover a circulating current on a ring, driven boundary flux, the stability spectrum or measurements of a response to probing.

## What to do instead

Use the resting profiles at angle 0.85, $m=1$ throughout, and the same fixed $\lambda=1/3$. In independently prepared copies apply at zero a common instantaneous rotation of the propagation directions in each component,

$$
(u_j,v_j)\longmapsto (u_j\cos b+v_j\sin b,\ v_j\cos b-u_j\sin b).
$$

Use $b=\pm\pi/24$ and zero. The pulse preserves pointwise power and can exchange energy and momentum with the device. Read the complex directional sums $U=\sum_j u_j$ and $V=\sum_j v_j$ at the origin. Define $Z$ as the change from the instant just after the pulse in $\log(U/V)$, minus the same change for a calibrated $p=0$ copy. The imaginary part is an unwrapped relative phase. Use $p=j/8$ for $j=0,\ldots,8$, including both signs of $h=\pm\sqrt{p(1-p)}$ at each interior occupation. Write $c_2=p+i h$. There are sixteen preparations. This receiver uses only the complex sums already present in the original protocol.

For total current $J=2|W(0)|^2\sin(2b)$ immediately after the pulse, predict

$$
Z(t)=2i\lambda J p(p+i h)t+O(t^2).
$$

The common transport, mass and total-power terms at release cancel against the calibrated preparation. The additional term acts on just component 2 and its current is $pJ$. The phase slope should resolve occupation. The log-amplitude slope should resolve the conjugate branch.

## Decisions fixed before testing

* At $t=1/512$ and $1/256$, require the complex quotient $Z/t$ to agree with the signed coefficient within 5% of its modulus on every nonzero preparation for both pulse signs. For zero pulse require $|Z|\le10^{-8}$. Also check that removing the interaction at the two conjugate half occupations and at unit occupation gives $|Z|\le10^{-8}$ under each signed pulse, using the corresponding zero-occupation control.
* At $1/256$ predict that all sixteen complex contrasts are mutually incompatible for one shared forecast with absolute error $10^{-6}$ **on each quadrature**, for either pulse sign. This is a task of forecasting the contrast of an actively probed copy. As an inverse measurement, bounded errors of the same size on each final contrast including calibration would then permit identifying the prepared state. It gives no automatic access to the state of a different trial.
* Use characteristic propagation at 512, 1024 and 2048 cells per unit with a wider box check and a separate Fourier evolution with fourth-order Runge–Kutta time stepping. Use four times the largest change from the finest characteristic result to the preceding grid, wider box or Fourier method, plus $2\times10^{-12}$, for each complex contrast. For a pair add the two allowances. A separation must exceed twice the error in at least one quadrature after allowances. Resolve the opposite verdict only outside the uncertainty margin. Retain all unresolved cases.
* Require decreasing grid changes or both changes below $2\times10^{-12}$, charge drift below $10^{-8}$ and both central directional amplitudes above a tenth of their post-rotation values throughout the sampled record. Report violations. The estimates are refinement diagnostics, with no rigorous continuum guarantee. A failure at either time stands even if a shorter pulse window would work.
