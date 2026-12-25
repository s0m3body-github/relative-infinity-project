# Recoil, clock rates and the momentum of a photon

[Findings](README.md) · [Frozen tests and evidence](runs.md)

Use electron masses, reduced electron Compton lengths and $\hbar=c_{\rm light}=1$. The lattice defines a frame and a set of axes. Throughout, $c$ is a dimensionless stencil coefficient. The field stores transverse modes with additive translation label $\mathbf k$ in the first Brillouin zone. Define

$$
s_i=h k_i/2,\quad f(s)=\sin s(1+c\sin^2s+d\sin^4s),\quad K_i=2f(s_i)/h,\quad
C_i=f'(s_i),\quad \omega=|\mathbf K|.
$$

The energy and spatial phase of one excitation are different inputs to recoil. All studies use $d=0$ except the fourth [speed control](limit-protocol.md). A finite range spatial difference can implement the trigonometric polynomial. A positive energy branch alone does not specify a causal field evolution.

## From an excited ion to a laboratory clock

The first calculation puts the atom on the continuum mass shell. The excited mass is $M_*=M+\Delta$, the speed vector $\mathbf b$, the Lorentz factor $\gamma$ and $x=\Delta/M_*$. Write $\mathbf r=\mathbf k/\Delta$, $y=\omega/\Delta$, $\mathbf n=\mathbf K/\omega$ and $D=1-\mathbf b\cdot\mathbf n$. Subtract the photon energy and crystal momentum from the initial energy and momentum. Imposing the final mass $M$ gives

$$
F=y-\mathbf b\cdot\mathbf r+\frac{x}{2\gamma}(|\mathbf r|^2-y^2)-\frac{1-x/2}{\gamma}=0.
$$

Require positive final energy. The independent solver in [flight.py](flight.py) uses the unsquared difference, rationalized to avoid cancellation. With $u=|\mathbf r|$ its radial derivative is $dy/du-\hat{\mathbf r}\cdot\mathbf v_{\rm final}$. At a simple physical root the squared equation has this derivative multiplied by $E_{\rm final}/E_{\rm initial}$.

For isotropic dipoles use the shell density $d^3k/(E_{\rm initial}E_{\rm final}\omega)$ times energy conservation and a squared matrix element proportional to $M M_* B$ times the squared frequency in the interaction. This normalization and the weak-emission exponential survival are assumptions. The electric link average is $B=\frac12\sum_i(1-n_i^2)C_i^2$. The magnetic face average replaces $C_i^2$ by $\prod_{j\ne i}C_j^2$. Each tends to one. The comoving prescription uses $\gamma\omega D$, and the laboratory-only control uses $\omega$. At a low root with $C_i>0$ the first choice gives, in units of the unrecoiled rest width,

$$
\frac{d\Gamma}{\Gamma_0}=(1-x)\frac{d\Omega_n}{4\pi}
\frac{y^3 B D^2}{|\partial_y F|\prod_i C_i}.
$$

Replace $D^2$ by $\gamma^{-2}$ for the control. This is a lab-time rate. Applying time dilation again would double count the effect. The projected-recoil control uses $\mathbf K$ in place of $\mathbf k$ in the atom's recoil. That changes the momentum law.

In the continuum the root is $y_0=(1-x/2)/(\gamma D)$, with derivative $D$. Integrating over the cosine of the polar angle gives $\langle D^{-2}\rangle=\gamma^2$ and $\langle D^{-4}\rangle=\gamma^6(1+b^2/3)$. The recoiling rest normalization is $(1-x)(1-x/2)^3$. Dividing by it gives $1/\gamma$ and $\gamma(1+b^2/3)$ respectively. At speed 0.6 the same two clocks that agree at rest run at 0.8 and 1.4 of their rest rate. Compare the established moving-atom result of [Boussiakou, Bennett and Babiker](https://arxiv.org/abs/physics/0111013). A transformed coupling and relativistic atomic dynamics already supply ingredients of SR here.

For the first spatial correction put $t=(h\Delta/2)^2$, $\lambda=1-6c$, $A=\sum_i n_i^4$ and $B_3=\sum_i b_i n_i^3$. For the electric vertex,

$$
r_i=yn_i+\lambda t y^3 n_i^3/6+O(t^2),\qquad
B/\prod_i C_i=1+\lambda t y^2 A/2+O(t^2).
$$

The shell gains $\lambda t(-y^3 B_3+xy^4 A/\gamma)/6$. Expanding both the shifted root and its derivative yields a fractional change

$$
\lambda t y_0^2\left[\frac A2+\frac{6B_3-7xy_0 A/\gamma}{6D}\right]+O(t^2).
$$

At $b\le0.6$ the bound $\omega\ge(2/\pi)|k|$ and convexity of the ground energy force $u\le1/(2/\pi-b)$, since the initial energy excess at fixed momentum is at most $\Delta$. Even at the largest He⁺ gap and Bohr pitch this keeps every $|s_i|<0.16$. The positive photon radial slope there exceeds 0.98 for the original law, while the component of final velocity along the outgoing ray is at most $b/(1-x)$. This gives one crossing. The same small-angle bound works for the two longer cubic symbols with $d=0$. The bismuth speed requires a separate high-frequency test.

The [stationary exterior](../../../../simulator/world.py) supplies a lapse $L$. In the local inertial limit used here the remote rate is $L/\gamma$, and the geometric mean of the two opposite collinear frequencies divided by the recoiling rest frequency is $L$. This checks the use of one local clock and one distant clock. It assumes the exterior and does not source it.

## How a ground-state emission channel opens

For a continuum ground ion of energy $E$ and speed $\beta$ let $s=h|\mathbf k|/2$, $r=\omega/|\mathbf k|$. For $r<1$, emission requires

$$
\mathbf b\cdot\hat{\mathbf k}=r+\frac{s(1-r^2)}{hE},\qquad E>\omega.
$$

For $r\ge1$ a massive particle cannot supply the energy. For $r<\beta$, the required minimum $hE$ at fixed $s$ increases with $r$, since the numerator of the derivative of $(1-r^2)/(\beta-r)$ is $1+r^2-2\beta r>0$. With the shortest difference $r\ge2/\pi$. For $s\ge\pi/2$ this gives the face-centre lower bound immediately. Below that radius $r\ge t=\sin(s)/s$ by taking the smallest axial ratio. When $0.70<\beta<0.72$ and $t<\beta$ one has $s>1.3$. The derivative of $s(1-t^2)/(\beta-t)$ is negative because

$$
(t-\cos s)(1+t^2-2\beta t)>(1-t^2)(\beta-t).
$$

Indeed $t\ge2/\pi$, $\cos s<0.268$, $1-\beta^2>0.48$ and $\beta-t<0.084$. At the face with the ion along the axis the bound is attained with positive final energy. Thus the first accessible pitch over directions is

$$
h_*=\frac{(\pi/2)(1-4/\pi^2)}{E(\beta-2/\pi)}.
$$

Above it a sign change supplies the extra on-axis solution. This argument concerns a ground body. The separate finite-gap survey checks the actual transitions. A nonzero phase space does not establish a nonzero matrix element at those momenta. Neither an atomic form factor nor a hard-photon rate was fitted.

For $c=1/6$ the second derivative is $-3\sin^3(s)/2$ on the positive half zone. Concavity bounds $f(s)/s$ below by $7/(3\pi)$, faster than either ion. For $c=1/3$ the second derivative changes sign once from positive to negative. The minimum of the ratio lies at an endpoint, giving $8/(3\pi)$. For the fourth control, with $z=\sin s$, the positive series for $\arcsin z-z-z^3/6$ is at most $(\pi/2-7/6)z^5$. Thus its phase speed is at least one. Axial bounds extend to the norm by weighting squared ratios with $k_i^2/|\mathbf k|^2$.

### Why changing light alone has a cost

On a periodic even axial branch that is differentiable at the zone edge, the derivative there vanishes. If the branch starts at zero and the group speed is bounded by one, integrating the derivative to the edge gives $\omega(\pi/h)<\pi/h$. A sufficiently energetic continuum particle can then radiate kinematically. This statement requires arbitrarily high material momentum and nonzero coupling would be needed to infer an actual loss. The argument does not cover every finite dynamics.

For our separable laws $v_i=C_i K_i/\omega$, so the maximum speed is the maximum axial derivative. Its square is $(1-z)(1+3cz+5dz^2)^2$ with $z=\sin^2s$. Interior extrema solve $-25dz^2+(20d-9c)z+6c-1=0$. The normalized orbital diagnostic $|\hat k\times\mathbf v|$ measures the rate of change of $\mathbf x\times\mathbf k$ divided by $|\mathbf k|$ for a narrow packet at fixed $\mathbf k$. It tests continuous rotational symmetry. An actual angular momentum balance must include any structure that supports the field. Group velocity alone gives no front-velocity theorem.

## Put matter and light on the same lattice

Now give the ion $E_M(p)=\sqrt{M^2+\omega(p)^2}$. For $c=0,1/6$ the increasing concave axial function vanishes at zero and acts on shortest distance modulo the zone. If the sum of two distances exceeds the half-zone, split the half-zone into two smaller lengths and use monotonicity. Otherwise use concavity directly. In both cases the axial function is subadditive. The Euclidean triangle inequality then gives

$$
\omega(p)\le\omega(p-k)+\omega(k).
$$

The derivative of $\sqrt{M^2+r^2}$ is strictly below one for finite $r$ and $M>0$. It follows that

$$
E_M(p)-E_M(p-k)<\omega(k)\quad (k\ne0\ {\rm modulo\ the\ zone}).
$$

This rules out ground-state emission even with wrapping. Iterating the triangle inequality also excludes any finite set of emitted photons with positive total energy in this elastic channel. The proof assumes no other momentum or energy reservoir. For the excited state the same argument gives $\omega(k)\le\Delta/(1-\omega(p)/E_M(p))$ by bounding the change of the final mass shell up to $\omega(p)$. This confines the tested transitions to soft photons. The convex control violates subadditivity at small mass.

### Speed, clocks and the measurement

Along an axis or body diagonal let $l=1$ or 3 equal nonzero momentum components, $z=\sin^2(hp_i/2)$, $R=4lz(1+cz)^2$ and $A=(1-z)(1+3cz)^2$. For the initial mass $m$,

$$
G=E_m/m=\sqrt{1+R/(hm)^2},\qquad
\beta^2=A R/((hm)^2+R).
$$

On these rays the speed has one interior maximum. For $c=0,1/6$ the decreasing factor $A$ has increasing negative logarithmic derivative, whereas the logarithmic derivative of the second factor is positive and decreasing. A speed above the maximum excludes the preparation. We take the lower momentum solution below it. The upper branch and arbitrary fixed lattice orientations are additional possibilities. Light and matter share the band, but the boost identity $G=\gamma$ fails at finite pitch. Indeed $G^{-2}=1-\beta^2/A\le1-\beta^2$.

At first order in the gap the internal energy change at fixed momentum is $\Delta/G$. Conservation gives the soft photon frequency $\Delta/[G(1-\mathbf b\cdot\mathbf n)]$. Hence the normalized geometric mean of opposite laser frequencies is $\gamma/G$. This is the lithium comparison. It uses the ratio of opposite frequencies to fix speed as in the [original experiment replay](../../../../synthesis/relativity/parity/clocks.py). For the recoil check, a rest absorption frequency $\omega_0$ fixes the squared mass change $2m\omega_0$ since $\omega(k_0)=\omega_0$. Solve

$$
2E_m(p)\omega+\omega^2-\left[\omega(p+k)^2-\omega(p)^2\right]=2m\omega_0
$$

for each beam and reimpose the measured ratio. The possible impact of rest-line conventions is distinct from experimental error.

For bismuth retain the previous density, set the comoving frequency convention to $G\omega D$ and include the actual final group velocity in the Jacobian. The radial integrand is proportional to $u^2yBD^2(E_{\rm initial}/E_{\rm final})/|dy/du-\hat k\cdot\mathbf v_{\rm final}|$ with the same $1-x$ factor. At low gap the angular average becomes $\gamma^2/G^3$ relative to rest. The alternative vertex $\gamma\omega D$ gives $\gamma^4/G^5$. Cooler error propagation differentiates the soft factor along the ascending speed branch. We compare exact finite-gap quadratures with the soft approximation before using that error model. Neither vertex has been derived from a microscopic gauge action.

## Virtual photons and stress

Follow the two-particle light-front benchmark of [Brodsky, Hwang, Ma and Schmidt, section 3](https://arxiv.org/abs/hep-th/0003082). Take electron mass one and photon mass zero, electron longitudinal fraction $x$ and $a=1-x$. Define $D_i=K_i C_i$ here, and $P(k)=a^2+|\mathbf K(k)|^2$ in two transverse dimensions. Our proposed regularization of the spin-flip overlap uses

$$
I(b,q)=\frac{xa}{\pi}\int_{\rm zone}
\frac{D_1(k+bq\hat e_1)-D_1(k)}{q\,P(k)P(k+bq\hat e_1)}\,d^2k .
$$

In units $\alpha/\pi$ the three insertions are $I(a,q),xI(a,q),aI(-x,q)$. In the forward limit the weights become $x,x^2,-x^2$ times $W_h=(a^2/\pi)\int D'_1/P^2$. The second and third cancel by construction. Integration by parts gives $4D_1^2/P^3$ in place of $D'_1/P^2$, since the surface term vanishes. Direct finite transfers test the signs. At zero pitch $W=1$, giving $1/2,1/3,-1/3$.

To isolate the logarithmic cutoff error put $\lambda=1-6c$. At small transverse momenta, $K_i=k_i-\lambda h^2k_i^3/24+\cdots$, $C_i=1-\lambda h^2 k_i^2/8+\cdots$, $D'_1=1-\lambda h^2 k_1^2/2+\cdots$. In $\mathbf K$ coordinates the Jacobian adds $\lambda h^2|\mathbf K|^2/8$. The angular average of their product is $1-\lambda h^2|\mathbf K|^2/8+O(h^4|\mathbf K|^4)$. Integrate inside a disk of radius a small fixed constant divided by $h$. The fourth order remainder contributes $O(h^2a^2)$. Outside the disk use bounded $D'_1$ in the original coordinates and $|\mathbf K|\ge(2/\pi)|k|$ to get the same bound, including the missing continuum tail. Thus

$$
W_h=1-\frac{\lambda}{4}h^2a^2\ln(1/(ha))+O(h^2a^2),\qquad
\int_0^1 xW_h\,dx=\frac12-\frac{\lambda}{48}h^2\ln(1/h)+O(h^2).
$$

Here $\int_0^1 x(1-x)^2\,dx=1/12$. The improved derivative cancels the displayed logarithm while leaving a finite $h^2$ correction. The two-dimensional integral borrows QED dynamics and longitudinal weights. It tests a common derivative across two observables. It supplies neither a gauge-complete theory nor a dynamical source of spacetime curvature.
