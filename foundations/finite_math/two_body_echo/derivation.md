# What can be removed from a weak two-body calculation?

## The physical inputs

Assume a static, isotropic, weak spherical field with the Newtonian mass calibrated from its pull. Geometry determines local clock rate and light speed, and couples universally to the source and its recoil. In positive-potential notation write the lapse as $1-U$ and the ruler factor as $1+kU$. The GR value is $k=1$. The smooth spherical continuation from the finite weak field is an assumption. Take two isolated, nonoverlapping spherical bodies, transparent to a negligible probe pulse, with ideal central clocks and an instantaneous central transponder. Ignore external tides, spin and incoming free radiation. Prepare both centres at rest in one initially static, asymptotically inertial chart. Their radial profiles remain fixed at zeroth order during the flight. Support stresses, weak self-binding corrections to the source and motion-induced changes in the first-order metric enter at higher order under these preparations. [Underlying field and ray-leg equations](../../../gravity/budget_exchange/README.md)

Let $a=GM_A/c^2$, $b=GM_B/c^2$. Introduce a formal common small parameter multiplying every geometric mass and keep its linear coefficient. Choose a fixed length unit $r_*$ for logarithms. For each radial mass distribution define

$$
M=\int dm,\qquad H=\int\frac{dm}{r},\qquad J=\int\log(r/r_*)\,dm.
$$

Here $dm$ is a geometric mass length, so $M$ for the two bodies is $a$ or $b$. For shells these expressions are finite sums. The observable is the proper time $\tau_A$ between emission and reception on A. The initial proper centre separation $L$ is measured along the static slice by calibrated rods. A common time coordinate with light length $ct$ is used only to compute the two intersections.

## A mass and two interior moments

The potential integrated along the centre-to-centre ray from a shell of radius $r$ and mass $m$ is $m[1+\log(L/r)]$ at this order. The part inside the shell is $m$, and the exterior gives the logarithm. Summing both bodies gives $I=(a+b)[1+\log(L/r_*)]-J_A-J_B$. The initial accelerations along A to B, divided by $c^2$, are $b/L^2,-a/L^2$. The round-trip coordinate correction at matched proper $L$ is $2I-a-2b$. It includes the displacement of B at reflection and of A at reception. Converting to the emitting clock subtracts $2L(H_A+b/L)$. Thus the linear correction to $c\tau_A-2L$ is

$$
e_A(L)=2(a+b)\log(L/r_*)-2(J_A+J_B)-2LH_A+a-2b.
$$

Interchanging A and B gives $e_B$. The spatial contribution $2kI$ to the round-trip light path cancels the conversion from coordinate to initial proper separation. Both the resolved ray calculation, with independent segment boundaries, and the moment calculation give this result for either emitter. The cancellation holds on the assumed spherical branch for every $k$. [Resolved calculation and compact prediction](echo.py)

The pair needs $a,b,H_A,H_B,J_A+J_B$ to reproduce both initial accelerations and both echoes over all allowed $L$. These five physical coordinates are identifiable. The two accelerations at one separation give both masses. Two A echoes at different separations give its clock slope and the common log offset. One B echo then gives $H_B$. There are independently variable interiors with fixed mass because the functions $1/r$ and $\log r$ on radii 1, 2 and 4 are affinely independent. This is a rank statement for these continuous responses. If bodies must be freely interchangeable, store $M,H,J$ per body, along with support metadata to check separation.

Across three new preparations at $L-h,L,L+h$, the second difference cancels every constant and linear term, including the flat light time. Keeping the same emitting body and a stable delay across trials gives

$$
c\,[\tau_A(L-h)-2\tau_A(L)+\tau_A(L+h)]
=2(a+b)\log[1-(h/L)^2]
$$

at first order. The initial relative acceleration measured in the middle trial gives $a+b=-L^2\ddot L/c^2$ to this accuracy. Two distinct separations cannot cancel an arbitrary constant and slope simultaneously with nonzero weights. At half spacing, the coefficient per total geometric mass lies in $[-0.575364144904,-0.575364144903]$. At the 182.8 mg combined mass of the gold experiment the ideal clock contrast would be about $-2.61\times10^{-40}$ s. That apparatus measured force between opaque, driven bodies. The uniform error bounds below refer to the displayed weak coefficient. Nonlinear two-body evolution and a direct clock observation remain open.

## An echo from the tide on a finite path

The same clock can be described without specifying a reference potential or a clock outside the apparatus. On the initial axial line write $x=0$ at the emitter and $x=L$ at the mirror. Let the dimensionless positive potential be $U(x)$ and write $T=U''$ for the axial tide, the spatial change in free-fall acceleration divided by $c^2$. Both endpoints must accelerate according to $c^2 U'$ there. This is exact at this order for point probes, for the spherical-body model above and for its response to a smooth external vacuum field across each sphere. A static weak field during the flight and the initial proper-distance preparation are essential. Transverse deflection affects the light time at higher order in this geometry.

Adding the two light legs and the emitting clock gives the first-order light-length correction

$$
e=2\int_0^L[U(x)-U(0)]\,dx+L^2[U'(L)-2U'(0)].
$$

The last terms are the displacement of the mirror at reflection and of the receiver at reception. Write $U(x)=U(0)+xU'(0)+\int_0^x(x-s)T(s)\,ds$. Substitution cancels both $U(0)$ and $U'(0)$ and leaves

$$
\boxed{e=\int_0^L [L^2+(L-x)^2]T(x)\,dx.}
$$

A jump in $U'$ at a thin shell contributes the jump times the same weight. For each hollow shell the interior tide vanishes, the exterior contributes $2m/s^3$ at distance $s$ from its centre, and the surface contributes a gradient jump $-m/r^2$. Direct integration of these three pieces independently reproduces the central echo from either end. If intervals bound the tide in each bin, multiply their endpoints by the positive integrated bin weights and sum. With uniform uncertainty $|\delta T|\le d$, the resulting error is at most $4L^3d/3$ in light length, attained by a constant tide error. This gives a resolution criterion independent of the number of bins. The tide itself can include influences originating outside the apparatus. An external constant tide $Q$ adds $4QL^3/3$ to a single record and $8QLh^2$ to the three-release difference at fixed source masses. In such a field the central relative acceleration also includes $c^2 QL$. The mass-only relation assumes the independently controlled external tide is negligible. [Local tidal weights, two recoils and independent leg calculation](tides.py)

There is an exact GR check for a constant positive tide parameter $Q=H^2$. Use light units and a central freely falling observer in de Sitter space. In proper radial distance the lapse is $\cos(Hx)$. Release a mirror initially at rest at proper separation $L$ when the central pulse leaves. In the radial de Sitter hyperboloid the outgoing null ray has $X_2=1/H$, $X_0=X_1$. With $u=HL$ the mirror follows $(HX_0,HX_1,HX_2)=(\sinh v,\sin u\cosh v,\cos u\cosh v)$, where $v$ is its proper time times $H$. Intersection occurs at areal radius $\tan(u)/H$. The static null travel time from the centre to that event equals the time back. For $0\le u<\pi/4$ this gives

$$
c\tau=\frac{2}{H}\operatorname{atanh}(\tan(HL))=2\int_0^L\sec(2Hx)\,dx.
$$

Its first correction is $4QL^3/3$, as in the finite-path calculation. For $4QL^2<1$ the remaining positive light length is at most $(8/5)Q^2L^5/(1-2QL^2)$, from $1+z^2/2\le\sec z\le 1/(1-z^2/2)$ on $0\le z<1$. The code also encloses the exact GR result to any requested positive width. Compute the reciprocal cosine coefficients $c_n$ in even powers from the finite product recurrence. Inductively $|c_n|\le1$ because $\sum_{k\ge1}1/(2k)!\le(1/2)/(1-1/12)<1$. After order $n$ the integrated tail is bounded by $2L(4QL^2)^{n+1}/[(2n+3)(1-4QL^2)]$, which tends to zero geometrically. For $L=3,Q=1/270$ the linear light length is $92/15$ and the higher-order correction is bounded by $1/175$. This curvature example supplies an independent nonlinear benchmark with no fitted clock calibration. A full evolving two-body field still requires its own bound. [Exact Fermi coordinates, Klein and Collas](https://arxiv.org/abs/0912.2779) · [Outward-rounded result](results/comparison.json)

## Finite descriptions at specified precision

- **Two representative shells.** With $x=1/r$, fixing the mass and $H$ fixes the mean of $x$. The mass-normalized $J$ is the expectation of the convex function $-\log x$ in the chosen units. For $x$ supported in $[u,v]$, it lies between the function at the mean and the secant between $u,v$ evaluated there. Move the upper endpoint of the secant from the mean to $v$ and retain the same mean. This gives every allowed $J$ with at most two positive masses. Its derivative in the varying endpoint is bounded by $M(\bar x-u)/(2u^2)$ since $f''(x)=1/x^2$. Bisection with rational intervals reaches any positive log-moment tolerance. One shell gives the Jensen equality case.
- **A filled centre.** Suppose a support radius $R$ and a physical bound $M([0,r])\le Cr^3$ are supplied. Move each bin mass to its outer edge. For a core of radius $d$, the lost central potential is at most $Cd^2/2$, and the excess log moment is at most $Cd^3/3$. These follow by integrating the cumulative mass against $1/r^2$ or $1/r$. For an outer bin $[x,y]$ of mass $m$, add $m(1/x-1/y)$ and $m(y-x)/x$ to the corresponding bounds. The binding error is at most $M\,\delta H$ because its symmetric kernel is half the minimum of the two inverse radii. Use $d=R2^{-j}$ and outer radius ratio at most $1+2^{-j}$. The outer errors are at most $2^{-j}H$ and $2^{-j}M$, with $H\le M/R+CR^2/2$. All widths shrink, so any positive tolerance takes finitely many bins and arithmetic steps. A uniform ball independently gives $H=3M/(2R)$, $J=M[\log(R/r_*)-1/3]$, and binding $3M^2/(5R)$. Without a central regularity bound or an independently known hollow core, total mass alone gives no uniform bound on $H$ over all profiles.
- **A bit count.** Supply the masses, admissible baseline range, support bounds, units and a tolerance $\epsilon$ for the linear echo coefficient. Round each $H$ to a step $\epsilon/(4L_{\max})$ and the joint $J$ to a step $\epsilon/4$ after enclosing it to width $\epsilon/4$. Compute the baseline log contribution to width $\epsilon/2$. The worst total error is at most $\epsilon$ for either clock. For two unit mass *coefficients* on radii 1 to 8, $L_{\max}=64$ and $\epsilon=10^{-6}$, fixed-length integer fields of 28, 28 and 24 bits suffice. This 80-bit upper bound excludes the shared inputs, algorithms and the requested baseline. An error in the independent masses or baseline propagates separately. GR can use the identical encoding. [Integer encoder](echo.py) · [Profile bounds and constructive replacement](radial.py)

An error bound on a duration is different from the probability of a different observed tick. In a readout with tick width $q$ and an independently uniform offset modulo $q$, an error at most $\epsilon$ changes a rounded result with probability at most $\min(1,\epsilon/q)$, using matching duration units. With an unknown fixed offset the difference can straddle a threshold. The physical clock resolution and available resources are protocol inputs. [Relative Infinity criterion](../relative_infinity_research_notes.md#4-observational-equivalence-the-central-criterion)

## Where binding and interior motion reappear

Consider bodies with total rest-mass coefficient one. In the first put $1/6$ at radius 1 and $5/6$ at radius 4. In the second put $2/3$ at radius 2 and $1/3$ at radius 8. Both have $H=3/8$ and $J=(5/3)\log2$ in these units. With the same companion all the first-order records above coincide. At radius 3 the masses enclosed are $1/6$ and $2/3$. The inward accelerations differ by a factor of four there.

Their Newtonian self-binding magnitudes $B=\tfrac12\sum_{ij}m_i m_j/\max(r_i,r_j)$ are $13/96$ and $7/48$. If the constituent rest masses are held fixed this changes the exterior geometric source mass at the next order. There is a compact rule for building it. Join radially nested blocks in outward order and add $B_{\rm inner}+B_{\rm outer}+M_{\rm inner}H_{\rm outer}$. The cross term counts each new pair once, so the join is associative. As an independent GR check, adjoining a spherical dust shell of rest mass $\mu$ at rest at radius $r$ changes the interior mass parameter $m$ to $m+\mu\sqrt{1-2m/r}-\mu^2/(2r)$ on the ordinary branch $\sqrt{1-2m/r}>\mu/r$. Its weak expansion gives the same binding term. The update has derivative between zero and one on this branch, so nested outward square-root intervals stay bounded over a finite number of shells. This check covers instantaneous spherical dust. Electromagnetic, nuclear and stressed material binding require their own source law. [Binding and junction calculation](radial.py) · [Israel’s thin-shell formalism](https://doi.org/10.1007/BF02712210)

## Which physical rule selects the exterior law?

Assume an isotropic translation-invariant weak potential $K(s)$ per additive mass, Euclidean spherical area weights at this order, and a common potential reference. Require that redistributing a point mass uniformly onto an inner sphere of radius $R$ preserve the potential at every exterior radius $r$. Changing the integration variable from angle to separation gives the shell average $[2rR]^{-1}\int_{r-R}^{r+R}sK(s)\,ds$. This is an assumption about the physical indistinguishability of two sources.

On a finite equally spaced grid take $p(s)=sK(s)$ piecewise affine between represented radii. Integrating across one shell of one grid spacing by two trapezoids gives the mean $[p_{i-1}+2p_i+p_{i+1}]/(4r_i)$. Equating it to $K_i$ forces $p_{i-1}-2p_i+p_{i+1}=0$. Two boundary values now fix every entry. Thus $K=A+B/r$, which passes the larger shell tests as well. If the second differences have magnitude at most $d$, subtract the line through the endpoints and apply the discrete maximum principle with barriers $\pm d\,i(N-i)/2$. The resulting potential error is at most $d\,i(N-i)/(2r_i)$ on nodes 0 through $N$. A quadratic perturbation attains the bound. [Finite proof and checks](kernel.py)

A finite table by itself allows any kernel at the nodes. An exactly flat potential on two exterior nodes forces $B=0$ everywhere on a connected grid if spherical redistribution is exact throughout. A force cut off at a finite physical radius therefore needs a change in the law at its boundary. Force interchange alone is weaker than potential interchange. For example $K(s)=s^2$ gains a constant $R^2$ under spherical averaging while preserving its exterior force. The lead pendulum constrains a vacuum consequence of the inverse-square branch. The eclipse tests its optical coupling. Neither experiment determines a universal microscopic length. [Measurements](measurements.md)
