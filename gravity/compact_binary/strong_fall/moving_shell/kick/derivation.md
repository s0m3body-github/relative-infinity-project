# The clock, pressure and momentum from one action

## Material and empty calibration

An isolated spherical guide holds counterpropagating waves with wave action $J=1331/360$ and has tension $T=79/1000$. Use $G=c=1$, the apparatus rest coordinates, the static optical speed $e^{-2z}$ and clock rate $f=e^{-z}$. The proper circumference of a shell of coordinate radius $R_s$ is $2\pi\ell$, with $\ell=R_s/f_s$. The observer at the centre records emission and return on the same clock. A short arc between two material marks supplies a separate circumferential strain measurement. The equilibrium and boundary at large radius are those of the [matched stationary shell](../derivation.md#exact-subdivision-and-a-spherical-ray).

For this spherical realization the tangential wave and support stresses are uniform per solid angle and isotropic in each tangent plane. Opposed travelling components balance their tangential momentum. The total occupation and tension have the values above. This specifies the angular stress needed for the hemisphere balance. A single occupied equatorial ring would have a different source.

Choose the following radial field and shell actions. The field has positive kinetic energy and the local optical characteristic speed. The shell moves with the same local timelike clock.

$$S_f=\frac12\int dr\,dt_0\,r^2\left(e^{4z}z_{t_0}^2-z_r^2\right),$$

$$S_m=-\int dt_0\, f_s [J(D)/\ell+T(D)\ell]\sqrt{1-\dot R_s^2/f_s^4}
+\frac{\kappa\ell_*^3}{2}\int d\tau_s\left(\frac{dz_s}{d\tau_s}\right)^2.$$

Here $t_0$ is the asymptotic rest time, $\ell_*$ the initial proper radius and $\kappa=0$ or $1$. A surface moving with a settled profile samples constant $z_s$. Both values of the coefficient therefore have the same material action on that entire class of motions. A three-dimensional common-boost law would still have to supply the previously derived coasting inertia. The bare scalar kinetic term alone already fails its [lunar inertia test](../../README.md).

Put $x=(1-\sqrt{1-8T})/2$, $f=e^{-x}$, $R=f\sqrt{2J/x}$, $\rho=r/R$ and $t=t_0 f^2/R$. The initial $z$ is $x$ inside the wall and $x/\rho$ outside. The empty proper return is $2\sqrt{J/T}$ and the settled-to-empty ratio is $e_*=\sqrt{1-x}$. Let $J(D)=J(1+\epsilon D)$ and $T(D)=T-\epsilon xD/2$. The wave store at equilibrium has energy $j=J f^2/R=Rx/2$. One store gains $j\epsilon D$ and the other loses the same amount at first order. Their pressures have opposite signs. The prescribed internal program supplies opposite radial impulses to antipodal patches. Its net energy input starts at second order. The waveform is specified in settled time and can be programmed into local material clocks using the initial calibration.

## Independent variations of the wall and the field

Let $y=\partial_\epsilon R_s/R$, $a=\partial_\epsilon z_s$ at the moving wall and $b=a+xy$. Write $u=\rho\,\partial_\epsilon z_{\rm in}$ and $w=\rho\,\partial_\epsilon z_{\rm out}$ at fixed coordinates. Continuity gives $u(1)=a$ and $w(1)=b$. Quiet initial data and zero incoming radiation fix the first encounter. Before a disturbance has travelled from the wall to the centre and back, $u_\rho(1)=a'$. Primes on time functions use $t$.

Vary the common field value. The jump of $R_s^2z_r$ and the surface storage acceleration balance the wave source $2J(D)f_s^2/R_s$. Independently move the wall at fixed $z_s$. The material force is $J(D)f_s^2/R_s^2-T(D)$ and the field exerts $-R_s^2(z_{r,\rm out}^2-z_{r,\rm in}^2)/2$ to this order. The resulting equations are

$$\kappa a''+u_\rho-w_\rho=x[D-2(a+y)],\qquad
\mu y''=x(w_\rho-2a-y+D),\qquad \mu=x(1-x/2).$$

These are two equations from one action with one material pressure input. The first determines how the field responds and the second determines the shell recoil. With $D=0$, a stationary displacement has $a=-2xy/(1+2x)$ and restoring stiffness $x(1-2x)/(1+2x)>0$.

## Outgoing boundary and causal return

The exterior obeys $w_{tt}=V^2 w_{\rho\rho}$, $V=\exp[2x(1-1/\rho)]$. Introduce $d\xi=d\rho/V$ with $\xi(1)=0$ and $w=\sqrt V\,h$. Then $h_{tt}-h_{\xi\xi}=-Uh$, where $U=V^2(2x/\rho^3-x^2/\rho^4)$. Reset the time origin to pulse onset for the following null coordinates $p=t-\xi$, $q=t+\xi$. In the causal wedge

$$h(p,q)=b(p)-\tfrac14\int_p^q dv\int_0^p ds\,U((v-s)/2)h(s,v).$$

Here $U$ is evaluated at optical distance. The wall gradient is $w_\rho=-b'+xb-I(t)$ with $I(t)=\tfrac12\int_0^t U((t-s)/2)h(s,t)\,ds$. Even after specifying the outgoing speed there is a reflected tail from the varying exterior speed. A cut at optical distance $\xi_B$ receives zero impulse for $t<\xi_B$.

Emit the flash at original $t=0$. Its undriven reflection is at 1 and its return at 2. Start the pressure pulse at $1-l$, with $l=1/8$ or $1/16$, and use $D=30s^2(1-s)^2$ for $0<s=(t-1+l)/(1/16)<1$, zero elsewhere. Both pulses have area $1/16$. The exact inner solution for the first return is the incoming wall history minus its regular central reflection, $u=a(t-1+\rho)-a(t-1-\rho)$, using the original time in both $a$ and $u$ here. Each null leg contributes its integral of $\partial_\epsilon z$ along the unperturbed ray and the central clock contributes $-a(1)$. Expressed back in time since onset, the derivative of the return divided by the common **empty** reading is

$$e_*\left\{y(l)+\int_0^l a'(s)\left[\log\frac{4}{(l-s)(2-l+s)}-1\right]ds\right\}.$$

The apparent singularity at the upper endpoint is integrable. The proper strain between comoving marks on a short arc has derivative $a+y$. At the end of one pulse this local reading distinguishes the two specified materials before a return count is used. It would take an independent strain or material measurement to choose a physical value of $\kappa$.

## Where the momentum goes

Use the axial Cartesian momentum of the northern half and subtract the undriven run. The southern change is its negative by symmetry. Subtract the steady traction before integrating the drive impulse to a common time. The event shift then changes the first-order impulse only at second order. The material and field contributions of the derivative coupling at the wall cancel in their sum under a common translation of the wall and its field trace. Divide the linearized physical momenta by $R/(4 f^2)$ per unit drive amplitude. The field momentum density in unscaled variables is $-e^{4z}z_{t_0}z_r/(4\pi)$. Its first change contains the pre-existing radial gradient. The perturbing field transports momentum even at first order about this supported state. The body momentum is $\mu y'$. In the fixed half-annulus from the wall to $B$ the field carries $P_f=x\int_1^B (\partial_t\delta z)/V^2\,d\rho$. The integrated outward traction at its outer spherical cut is $J_B=-x\int \partial_\rho\delta z(B)\,dt$, with $\delta z=\partial_\epsilon z$.

Write $A,Y,\mathcal B,W(\rho)$ for the time integrals of $a,y,b,\delta z(\rho)$. With the spherical and equatorial surfaces both included, local momentum conservation gives

$$\mu y'+P_f+J_B=x(\textstyle\int D\,dt-A-Y)+x^2Y+
2x\left[W(B)/B-\mathcal B+\int_1^B W(\rho)/\rho^2\,d\rho\right].$$

The first term is the equatorial material traction. The $x^2Y$ term accounts for moving the inner edge of the old field stress. The remaining terms integrate the transverse field traction on the equatorial plane. An intermediate spherical cut enters the adjacent volumes with opposite sign. The calculation evaluates both $B=65/64$ and $33/32$. Through the central return the time since onset is at most $9/8$, so the inner field impedance at the wall still has its first-encounter form. [Integrated direct-field checks at both events](results/momentum.json)

## Finite error on the clock derivative

On the needed exterior $|U|\le 2x$ and $|U_\xi|\le L=6x+12x^2+4x^3$. For example, $V^3/\rho^4\le1$ follows from $6x<4$. With $d_0=2xl^2/4$, the null integral bounds $|h-b(p)|\le d_0\|b\|/(1-d_0)$. Thus $I=\mu\int_0^t b+\mathcal R$ with

$$|\mathcal R|\le\eta\|b\|,\qquad \eta=Ll^2/8+(2x)^2l^3/[8(1-d_0)].$$

Substitute into the two wall equations to form $X'=MX+cD+d\mathcal R$ for $X=(a,y,y',\int b)$ with an additional component $a'$ for positive storage. If $B_0$ bounds $|b|$ in the comparison system with $\mathcal R=0$, then the true state error satisfies $E\le l\|d\|e^{\|M\|l}\eta[B_0+(1+x)E]$. The computed coefficient of $E$ on the right is strictly below one in every certified run. Solve the inequality for $E$ and propagate it through the positive optical kernel. The comparison system uses rational time bins, degree-nine Taylor polynomials, a geometric remainder and outward dyadic arithmetic. Bernstein coefficients bound the state inside each bin. The logarithmic kernel is integrated to the endpoint with rational log enclosures. Subtracting its bin minimum bounds its covariance with the polynomial derivative. This encloses the exact first variation of the specified smooth radial law. The characteristic replay solves for the full tail and integrates the two rays, centre clock, density and traction independently. The tabulated values at the later central event use numerical convergence for momentum. A nonlinear remainder for kicks of finite amplitude is open. [Interval implementation](response.py) · [Independent characteristic solve](independent.py)
