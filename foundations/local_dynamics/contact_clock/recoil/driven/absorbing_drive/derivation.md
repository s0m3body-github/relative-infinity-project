# From sheet transmission to a clock return

## Inputs fixed before evaluating the second pulse

Use the quiet radius-$6L$ region from the driven clock study. In units $L=T=c=1$ the clock and its mirror start at $y=1,2$. Light from the central bank at $x=0$ encounters sheets at $x=\pm b$, $b=20/99$, then end masses at $x=\pm a$, $a=7/24$. Reflections terminate at the centre. The drive-off preparation contains the same resting material. The optical probe is negligible. The readout is the proper time between sending the flash at zero and receiving it back. The two drive pulses each deliver energy $E$ per end. The time density on $d=1/8$ through $d+w=3/8$ is the normalized beta density in $(t-d)/w$. The reference uses shapes $(5,5)$ and the forecast uses $(9,5)$. Both are nonnegative and have three continuous derivatives at the edges. The input file was fixed before either new clock calculation. Its SHA-256 is recorded in the results and regression test. [Protocol](protocol.json) · [Earlier field and clock assumptions](../derivation.md#the-gravitational-law-and-the-clock)

The optical input is Nair’s suspended-sheet transmission $\mathcal T=0.977\pm0.001$, with reported reflectance $\mathcal R<0.001$. The carrier is in the selected visible band. The chosen thin material has surface current equal to real conductance $\sigma$ times tangential electric field. Equal incident and transmitted media give amplitude conditions $t=1+r$ and $2r=-Z_0\sigma t$. With $g=Z_0\sigma$, the power fractions are
$$
 \mathcal T=\frac{4}{(2+g)^2},\qquad \mathcal R=\frac{g^2}{(2+g)^2},\qquad
 \mathcal A=\frac{4g}{(2+g)^2}.
$$
This fixes $g=2(\mathcal T^{-1/2}-1)$ and the internal and reflected energies per unit transmitted energy, $h=\mathcal A/\mathcal T=g$, $r=\mathcal R/\mathcal T=g^2/4$. The endpoints have no additional fitted coupling. A separately calculated range uses $h=(1-\mathcal T-\mathcal R)/\mathcal T$, $r=\mathcal R/\mathcal T$ directly. Its rectangle of allowed powers conservatively includes both measured limits. The range still assumes prompt local scattering and retention. Interpret power transport as a ray or cycle-averaged stress. Equal incoherent transverse polarizations realize this preparation while cancelling standing-wave transverse stresses. Each graphene sheet and its freely recoiling surrounding frame are treated as one compact body. A frequency-dependent, delayed or strongly driven film would have a different material law. [Nair et al., methods and conductivity](https://arxiv.org/pdf/0803.3718#page=2) · [Optical implementation](material.py)

## What must stay inside the drive

Write $F$ for the cumulative emitted fraction. Per side the source emits $(1+h+r)EF(t)$. A sheet retains $hEF(t-b)$ and receives momentum $(h+2r)EF(t-b)/c$. An end mass absorbs $EF(t-a)$, and the central catcher recovers $rEF(t-2b)$. Between centre and sheet the outgoing field contains $(1+h+r)E[F(t)-F(t-b)]$, between sheet and end it contains $E[F(t-b)-F(t-a)]$, and the returning light has $rE[F(t-b)-F(t-2b)]$. Returning light carries negative axial momentum on the positive side. Including the central face reaction balances the momentum there at every time. The negative side is the mirror image. Material work and the light energies sum to zero after subtracting the quiet state. These formulas are leading in recoil and include all in-flight energy.

For general integrated fraction $j=F(\lambda)$ let $\epsilon=E/(mc^2)$ for the sheet and $d_0=h+r$. A forward photon transmitted by the moving sheet keeps its lab energy. A reflected photon’s lab energy is multiplied by $D=(1-v)/(1+v)$. In units of the original rest mass, local four-momentum addition gives
$$
 p_+=1+2d_0\epsilon j,\qquad
 dp_-=-2r\epsilon (p_-/p_+)\,dj,\qquad
 p_-=(1+2d_0\epsilon j)^{-r/d_0}.
$$
Here $p_\pm=p^0\pm p^x$ and $D=p_-/p_+$. The sheet moves by $dX/d\lambda=(p_+/p_--1)/2$. The proper stored internal energy in units of $E$ is $(\sqrt{p_+p_-}-1)/\epsilon$. The second derivative of $(1+x)^s$ for $s=h/(2d_0)\in[0,1/2]$ bounds the shortfall from $hj$ by $(d_0j)^2\epsilon/2$. For both pulses the final bound is below $3.13\times10^{-16}$ in units of $E$ at the specified recoil. Elastic energy, heat and any electronic excitation retained inside the body all contribute to this rest energy.

Reception at $(2,y=1)$ can only see a source event at the sheet through time $2-\sqrt{1+b^2}=97/99$. The first absorption occurs at $1/8+b$. Their difference is $47/72$. A sheet moving outward increases the geometric distance. These bounds use the quiet geometry required at first gravitational order. An empty-arm time calibration sets the physical duration. The original force-proportional reservoir law ends its internal redistribution when the drive power becomes zero. Positive retained heat at that same event gives a clock-independent way of distinguishing the materials.

### A passive drive rules out the old rate law

The earlier actuator proposed excess energy $\eta a^3 E f(\tau)/b^2$ in each side reservoir. Test its interpretation as ordinary energy supplied by these optical ports. After the first sheet contact, the cumulative energy missing from the transmitted beam is at most $d_{\max} E F(\tau)$, with $d_{\max}=(1-0.976)/0.976=3/122$. This bound even leaves all the reflected energy available for storage. For the later-peaking pulse at its midpoint, the two sides of the comparison are $0.0596952 E$ requested at $\eta=1/64$ and $0.00328089 E$ available per sheet. Using the external impulse to set $E$ is conservative; normalizing the old contact to the incident power would increase its demand.

There is a finite counterexample for every $\eta>0$. On the rising side, $F(d+z)\le z f(d+z)$ by monotonicity. Set $z$ equal to the smaller of half the time to the peak and $\eta a^3/(2b^2d_{\max})$. This is an explicit positive time and the requested storage there is at least twice the maximum supply. The conditional conclusion applies to ordinary excess energy fed only from the stated ports. The original model allowed other internal currents. A curvature-only contribution to gravitational stress also need not equal a calorimeter reading. Minimal stress coupling is a separate, testable assumption in the clock prediction. [Rational witness at both shapes](results/forecast.json)

For very small strengths the mathematical witness can fall below the time or photon-count resolution of a real experiment. The midpoint example above uses a fixed, finite fraction of the full pulse and the published strength.

## Two optical contacts determine the echo

For a gap $x$ and envelope $f$ let $A_x[f]$ denote the previous absorbing two-ended clock response for two unit outgoing packets. Let $B_x[f]$ denote the elastic response for a **half-energy** packet on either side. Both include the freely falling receiving clock, the return photon path and the change in local proper time. Inside the retained order, energy deposition and impulses add even when absorption and reflection act on the same sheet. A transmitted ray follows the original path to $a$; an absorbed ray ends at $b$; a reflected ray turns at $b$ and ends at the centre. Thus
$$
 \frac{c^5}{GE}\Delta\tau[f]=A_a[f]+h A_b[f]+2r B_b[f].
$$
The factor of two converts the older elastic convention to one reflected unit. This superposition follows from the linear field and the additive change of material four-momentum at the contact. It avoids fitting a separate tidal moment. The same geometry is used for both clocks and all rays. Any independent curvature susceptibility of the material would be additional physics.

At both gaps the null intersections are strictly inside the returning arm for every emission. Each unit response reduces to a cubic in launch time plus a fixed logarithm. Its mean therefore uses four samples of the cubic and the moments of orders zero through three. The two moment lists are $(1,1/4,45/704,47/2816)$ and $(1,2/7,37/448,173/7168)$. The logarithms use rational outward bounds. An alternative calculation places every emission bin’s positive energy at its centroid. The error in the cubic mean is bounded by the maximum absolute second derivative in fractional pulse time divided by $8N^2$. The derivative is affine, so testing both pulse endpoints and the four allowed optical corners suffices. At 128 bins the bound is $9.603\times10^{-7}$ for either pulse.

For fixed $f$ the coefficients multiply nonnegative powers. Equivalently the result is $A_a-A_b+[A_b+\mathcal R(2B_b-A_b)]/\mathcal T$. Its extrema over the declared optical rectangle are found at its corners. For the paired forecast first difference the three kernels, then vary the same optical quantities once. Varying the material independently between the runs would overestimate their difference. [Exact kernels, intervals and packet test](forecast.py) · [Original integrated ray and receiver kernels](../derivation.md#the-gravitational-law-and-the-clock)

## Finite recoil and numerical checks

An independent calculation replaces each acceleration by a change between two coasting trajectories at its local event $(s,x)$. A unit-energy trajectory of velocity $v$ contributes density potential $H(t-s-R_y)/D_v$ and stress potential $v^2H(t-s-R_y)/D_v$, where $R_y=\sqrt{x^2+y^2}$ and $D_v^2=[x+v(t-s)]^2+(1-v^2)y^2$. This formula follows by intersecting the straight trajectory with the past cone. At $v=\pm1$ the denominators are $t-s\pm x$. Let $C(v,s,x)$ be its contribution to one side of the clock. A material acceleration with increments $de,dp$ contributes $de\,C+(dp-v\,de)C_v$. The program includes the creation and destruction of each photon leg at the same vertices. The direct calculation at zero recoil gives **−0.173373790679019** for the forecast. At $\epsilon=10^{-4}$ it gives −0.1733687282070. It uses neither the cubic formula nor its logarithms. [Independent worldline integration](direct.py)

For the finite error bound put $R=R_1$, $k=3-s$, $Y=(k^2-x^2)/(2k)$, $H=2-s-R$, $D=D_v$ and write $u\in[0,1]$. With angular brackets for integration in $u$, the exact one-sided functional is
$$
 C=2(Y-1)\langle D_{\rm light}^{-1}\rangle+
 (1+v^2)\left[-H\langle D_{\rm clock}^{-1}\rangle+
 (1-v^2)H^2\langle(1-u)D_{\rm clock}^{-3}\rangle+
 \frac{H}{R(R+vx)}\right].
$$
On the light leg use $y=1+u(Y-1)$ and $t-s=3-s-y$. At the clock use $y=1$ and $t-s=R+uH$. All vertices here have $0\le x\le1/3$, $0\le s<1$, $0<H\le1$ and $1<Y\le3/2$. For material $|v|\le\epsilon\le10^{-3}$, $D\ge0.99$; for light $t-s\pm x\ge2/3$. Changes at emission time labels satisfy $|\Delta x|\le\epsilon$, $|\Delta s|\le2\epsilon$, $|\Delta v|\le\epsilon$. These follow from the cumulative sheet impulse bound $(h+2r)E/c$, from the outer absorber’s $dX/d\lambda=\epsilon F$ and from the width $1/4$ of the drive. Between pulses no further kicks enter this superposition.

Interpolate the vertex variables linearly over path parameter $z\in[0,\epsilon]$. The code bounds $C,C_v,C_z,C_{vz}$ by the product rule and positive denominator bounds, before integrating. Their absolute bounds for the material are 4.061, 3.853, 20.068 and 85.420. For each photon $|C|<7.51$, $|C_z|<50.53$. The outer event changes by at most $\epsilon(|C_z|+|C_{vz}|+|C_v|+|(C_{\rm photon})_z|)$. At the sheet $de/(E\,dj)=h+r-rD$ and $dp/(E\,dj)=h+r+rD$. The reflected energy changes by at most $2r\epsilon E\,dj$ from its stationary value. Bounding both source halves and the central recapture gives an absolute coefficient error of **$328.287\epsilon$**. At the frozen ratio the error is below $3.283\times10^{-10}$. For the difference of two pulses twice this bound suffices. The material-calibration range is much wider. This bound is for finite recoil within linear gravity and the specified compact material model. [Rational derivative and energy enclosures](recoil.py) · [Reproduced clock and energy records](results/forecast.json)
