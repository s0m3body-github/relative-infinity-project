# Can motion respect the same constraint as a stationary clock?

[Results](README.md) · [Stationary count model](../derivation.md) · [Mass variations](shell.py) · [Received signal](pulse.py) · [Direct clock pairs](ray.py)

## What is new in the assumptions?

The stationary model assigns positive supply $\chi=C-D$ and demand $\psi=C+D$. A resting clock has rate $f=\chi/\psi$. Rulers have length factor $\psi^2$. The selected stationary work contains $-\nabla\chi\cdot\nabla\psi/(2\pi)$ in units $G=c=1$. At fixed particle count the matter part is linear in $\chi$. Integrating by parts and varying $\chi$ imposes $\nabla^2\psi=-2\pi\psi^5\epsilon$. On that constraint the total work is the exterior mass. Varying two freely moving fields independently would give a direction of negative gradient energy. We instead investigate motion **on** the constraint. This requires a new assumption about moving matter.

A sphere has area $4\pi R^2$. On a static slice of isotropic radius $\rho$, $R=\rho\psi^2$ and $\Gamma=dR/d\ell=1+2\rho\psi'/\psi$, where $\ell$ is radial proper distance. Differentiating $m=R(1-\Gamma^2)/2$ and applying the equation for $\psi$ gives $dm=4\pi R^2\epsilon\,dR$. This identity only needs the constraint on the slice. It also applies when the pressure profile is displaced from equilibrium at zero speed.

Label each layer by its enclosed particle number $a$. Use one increasing label $t$ throughout and write $d\tau=f\,dt$ on the comoving layer. A prime in this section denotes a derivative in $a$. The velocity variable $U=\dot R/f$ measures change of areal radius per local tick. The radial slope is $\Gamma=R'/B$ with $B\,da$ a comoving proper length. Take material energy per volume $\epsilon(n)$, pressure $p=n\,d\epsilon/dn-\epsilon$ and $w=\epsilon+p$. For smooth spherical motion without crossing layers, heating or outgoing radiation, assume

$$
n=\frac{\Gamma}{4\pi R^2 R'},\quad m'=4\pi R^2\epsilon R',\quad
\dot m=-4\pi R^2p\dot R,\qquad
\frac{f'}{f}=-\frac{p'}{w}.
$$

The first relation counts particles. The second extends the static energy law to moving layers. The third is pressure work between neighbours. The fourth assumes the relativistic perfect-fluid force law in the comoving slicing. For this barotrope $f$ is proportional to the inverse chemical potential, up to a common function of $t$. The comparison of physical tick counts eliminates that common choice. One cannot infer an absolute pace for $t$.

Consider the family $\Gamma^2=q+kU^2$, $q=1-2m/R>0$. Keep the stationary coupling $\kappa=1$ throughout. This new $k$ changes only the kinetic response. Try $1,q,1/q$. Each agrees with the quiet exterior at rest and has positive inertia. If the area derivatives transform by an ordinary local Lorentz boost, then $\Gamma^2-U^2$ is invariant. If the relation is required for **every** radial frame at fixed mass and area, only $k=1$ survives. In a boosted frame the residual is $(1-k)(U_{\rm new}^2-U^2)$. A relation specified only in a preferred material frame need not satisfy this test. The local boost and scalar nature of $m$ are assumptions. We have not derived Lorentz symmetry from the processing limit.

For $k=1$, equating the two mixed derivatives of $m$ gives $\dot\Gamma/\Gamma=-p'\dot R/(w R')$. Differentiating the mass relation, substituting the pressure work and extending by continuity through turning points gives

$$
\frac{\dot U}{f}=-\frac{m+4\pi R^3p}{R^2}-\frac{\Gamma^2 p'}{wR'} .
$$

This recovers the [Misner–Sharp equations](https://doi.org/10.1103/PhysRev.136.B571) in this sector. The enclosed mass can be initialized from the radial constraint and subsequently changed by local work. No instantaneous transmission of a new mass to infinity is used. At a vacuum surface the enclosed mass stays constant. This is a conditional continuum construction with conventional relativistic inputs. The numerical evolution below tests its linear radial reduction. It does not evolve a nonlinear collapse or a gravitational wave in three dimensions.

## The sign of the physical energy

For the variations use the original areal radius $r$ in units of surface radius as material label. Time uses the light crossing time of one surface radius, with unperturbed $f$ normalized at infinity. Absorb $4\pi R_{\rm surface}^2$ in $p,\epsilon,w$. Here primes denote derivatives with respect to $r$. Set $g=f'/f=(m/r^2+rp)/q$. For $R=r+\alpha\xi$, constant particle count gives $n/n_0=(\Gamma/\Gamma_0)/J$ with $J=(R/r)^2R'$. Let $v$ be the first variation of coordinate velocity. The linearized mass equation with regular centre gives $\delta m=-r^2p\xi$, $\delta\Gamma/\Gamma=g\xi$. Thus the total mass has zero first variation at the free surface.

With $c_s^2=dp/d\epsilon$ and $L=\xi'+(2/r-g)\xi$, twice differentiating $J\epsilon(n_0\Gamma/(\Gamma_0 J))$ and moving the $\delta^2m$ term to the left gives an integrating factor $f/\sqrt q$ equal to one at the boundary. The resulting second derivative of the surface mass is

$$
\int_0^1\frac{r^2f}{\sqrt q}
\left[
w c_s^2L^2-w(2g/r+g^2)\xi^2
-p(2\xi^2/r^2+4\xi\xi'/r)
+\frac{wk}{q f^2}v^2
\right]\,dr.
$$

The kinetic coefficient is positive outside a trapped surface. The compression term implies local characteristic speed $c_s/\sqrt{k}$. The restoring energy can still be negative for a mode of a particular star. A measured rate of change must therefore be distinguished from the energy of an unconstrained variation of the clock. The numerical fixed-count test integrates the full displaced mass at three decreasing amplitudes for four shapes. The moving-slice kinetic test sets $\xi=0$. At second order the background lapse suffices for $U^2$.

For an independent check, integrate the last pressure derivative by parts and use $\zeta=r^2\xi/f$. The result at $k=1$ is the [standard radial pulsation problem, equations 14–17](https://arxiv.org/pdf/gr-qc/0011093#page=2). We assemble one operator in $\xi$ with linear radius interpolation and the other in $\zeta$ with linear volume interpolation. Both use a regular centre, a free pressure boundary and diagonal quadrature for the inertia. Compare the four lowest eigenvalues on two meshes at 160, 320, 640 and 1,280 cells. Negative squared frequency denotes exponential growth. The negative entry in the signed Hz column is minus the growth exponent divided by $2\pi$.

## Objective trajectory and received ticks

Initialize a compact radial velocity in $|z|<1$, $z=(r-r_0)/0.1$, with $r_0=0.25$ or $0.75$. Use $(1-z^2)^5$ or its product with $5z$. Normalize the maximum absolute velocity to one radius per reference acoustic transit from $0.2$ to $0.8$. All reported signals are **derivatives at zero amplitude**. A small coefficient multiplies the initial velocity. The unit profile itself need not be a valid finite disturbance.

Write $y=M^{1/2}\xi$, $A=M^{-1/2}KM^{-1/2}$ for the shell inertia and force matrices. Leapfrog uses only adjacent entries. With $v_+=(y_{j+1}-y_j)/\Delta t$, the conserved half-step energy is $(v_+^Tv_+ + y_j^TAy_{j+1})/2$. Partition the cross term symmetrically at the middle bond to measure transfer. Track the sum of radial conjugate impulses including pressure and gravity. Radial scalar momentum is not a conserved Cartesian vector. Slight excursions above unit transmitted energy can occur with signed local binding energy. Reversing the full velocity state and reversing only the launch region are distinct controls. The early diagnostic is the far half's kinetic fraction before 95% of the light travel time. The continuum characteristics set the physical cone. A finite difference stencil has its own numerical cone.

Let $F=\delta\ln f=c_s^2 L$ up to a common slicing change, and $dT=|dr|/(f\sqrt q)$. In the comoving coordinates a radial test ray takes time $R'|dr|/(\Gamma f)$. At fixed emission label the first-order change in the logarithm of receiver proper interval per emitter proper interval is

$$
F_B(t+T)-F_A(t)+\int_A^B\partial_t(\xi'-g\xi-F)(t+T_{A r},r)\,dT .
$$

A common time-dependent shift of $F$ cancels between endpoints and propagation. We explicitly check a quadratic shift. The emitter sits at $0.5$ and the receiver at $0.8$ or $0.2$. The direct check evolves the same discretized background by normal modes, times finite tick pairs in both signs of the perturbation, and sends a second ray back immediately to the emitter. It halves both the amplitude and tick spacing, reconstructing the interval derivative on four meshes. Its finite-amplitude metric is used only for the zero-amplitude derivative. The independent computation shares the same spatial operator and matter law. An ideal transparent test signal and immediate retransmission are mathematical controls. A real stellar interior is opaque to ordinary light.

Resolution screens and measured errors are separate. The first signed test uses three times the sum of the time and space changes in both waveforms at the reference peak. The direct check instead examines convergence of the paired difference at its own reference peak. It requires the final mesh change to shrink and to be below one third of the contrast. The latter can remove common discretization errors. Neither screen is a certified continuum enclosure or an observational detection threshold.
