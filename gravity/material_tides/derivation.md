# Finite surface work and tidal gravity

## What the drop can resolve

Measure the body’s radius $R$ in its rest frame. The material surface moves by a small normal displacement $f(\mathbf n)$ with units of length. Choose a real harmonic basis with $\int Y^2\,d\Omega=1$. The constant part maintains volume and the degree-one part describes translation. For an initially stress-balanced liquid, the quadratic work of changing its area at fixed volume is

$$
E_s=\frac{\sigma}{2}\int \bigl(|\nabla_S f|^2-2f^2\bigr)\,d\Omega,\qquad
F_l=l(l+1)-2=(l-1)(l+2).
$$

Expanding the volume of $R+f$ gives $R^2\int f=-R\int f^2$ to this order. Substitution in the area gives the displayed subtraction. More generally, a local rotationally invariant quadratic work on a scalar displacement and its first angular derivatives has only the $f^2$ and $|\nabla_S f|^2$ terms after integration. Zero work for a rigid translation fixes their ratio. One coefficient remains. Allowing angle-dependent material, curvature elasticity, higher derivatives or deformation of internal layers restores extra freedom.

Pick a finite angle $\theta$ and write $\eta=1-\cos\theta$. Compare the squared difference of the two surface displacements on this ring, divided by $\eta$, and subtract $2\langle f^2\rangle$ to zero the degree-one work. Averaging over orientations multiplies a degree-$l$ mode's mean square by

$$
D_l(\eta)=2\left(\frac{1-P_l(1-\eta)}{\eta}-1\right).
$$

The addition identity for a spherical harmonic gives the cross term $P_l(\cos\theta)$. Since $P_l(1)=1$, this is a polynomial of degree $l-1$. Its constant coefficient is $F_l$. For a signal through degree four, four nonzero separations $h,2h,3h,4h$ with weights $4,-6,4,-1$ recover that coefficient exactly. The sum of absolute weights is 15. If each normalized work reading has absolute error at most $\delta$, the resulting error is at most $15\delta$. Degree five already gives a counterexample for four samples. The range of shapes belongs in the protocol.

Every angular average here can also be evaluated on finitely many rational directions. Through degree four the products to average have degree at most eight in rotation entries. In an Euler rotation use two positive 20-point azimuth rules and a positive nine-point tilt rule. In each azimuth average over the signed permutations of $(1,0),(3/5,4/5),(5/13,12/13)$. These symmetries kill every nonconstant Fourier term through order eight except the cosines of orders four and eight. Choose the three orbit weights so that the mean of $1,\cos4\phi,\cos^2 4\phi$ is $1,0,1/2$. For the tilt, integrate even powers of $z=\cos\beta$ through eight with moments $1/(2j+1)$ on the symmetric nodes $0,\pm7/25,\pm3/5,\pm4/5,\pm24/25$. Its sine is rational at every node. The exact azimuth averages make the surviving expressions even in $\sin\beta$ by simultaneous half-turns of both azimuths. They are polynomials in $z$ of degree at most eight. This gives 3,600 orientations per ring, or 180 for a zonal input. Choosing $\cos\theta=24/25,12/13,4/5,3/5$ also makes every contact direction rational. Interpolating these unequal rings gives weights $625/216,-2197/1008,5/16,-5/189$. The implementation checks the represented zonal modes by direct pair readings. These counts give a sufficient evaluation protocol. [Positive rational rules](cubature.py) · [Exact checks](../../simulator/test_material_tides.py)

A physical finite-range interaction has a different constraint. Put a common positive, normalized contact measure on $0\leq\eta\leq1$, allowing the polynomial endpoint at zero. Then

$$
\begin{aligned}
D_2 &=4-3\eta,\\
D_3 &=10-15\eta+5\eta^2,\\
D_4 &=18-45\eta+35\eta^2-\tfrac{35}{4}\eta^3.
\end{aligned}
$$

Only the first three moments of that measure enter, whatever its fine structure. For $z_j=\int\eta^j\,d\nu$, choose the monic quadratic $p=x^2-u x+v$ orthogonal to $1,x$. With positive variance its two Gaussian nodes lie in $[0,1]$. For a measure on more than two points, fewer than two sign changes in its support would give a linear or constant multiplier with a one-signed, nonzero integral against $p$, contradicting orthogonality. For two supported points the polynomial vanishes at both. Integrating the two linear interpolation functions gives the weights. Each weight also integrates the square of its interpolation function because their difference is a multiple of $p$. Hence both weights are positive. Dividing any cubic by $p$ proves exactness. Zero variance gives one repeated node. For example, a uniform distribution on the hemisphere in $\eta$ is identical on these three modes to two equally weighted nodes $(1\pm1/\sqrt3)/2$. With the total normalization known, the three stiffnesses recover the three moments by triangular elimination. A single node cannot represent positive variance. A literal positive distribution and a signed numerical interpolation therefore face different experimental tests. [Exact moment solver](surface.py)

For stable measured modes a positive distribution obeys two sign tests. On the allowed hemisphere,

$$
D_3-\tfrac52D_2=-\tfrac52\eta(3-2\eta),\qquad
D_4-\tfrac92D_2=-\tfrac74\eta(18-20\eta+5\eta^2).
$$

Both right sides are strictly negative for $\eta>0$. The fluid inertia derived below gives $f_3/f_2\le\sqrt{30/8}$ and $f_4/f_2\le3$ for the resonant frequencies. The local interaction attains the upper endpoints. The positive-contact family can lower either ratio. This is the direction tested by the first tin specimen.

## What motion this work predicts

For a uniform, incompressible, irrotational fluid at small amplitude, the regular velocity potential for $\xi_l(t)Y_l$ is $(R/l)\dot\xi_l(r/R)^lY_l$. Integrating its kinetic energy gives modal inertia $\rho R^3/l$. The surface density sheet $\rho\,\xi_lY_l$ generates the exterior potential stated below. Writing $g=GM/R^2$, keeping the background surface displacement and adding an external gravitational tide with surface potential $U_l$ gives

$$
\frac{\rho R^3}{l}\ddot\xi_l+
\left[\sigma F_l+\rho gR^2\left(1-\frac3{2l+1}\right)\right]\xi_l
=\rho R^2 U_l .
$$

Laboratory drop self-gravity is negligible. The levitation field and the Earth's acceleration can distort the equilibrium and the measured peak. With those effects neglected, $f_l^2=lF_l\sigma/(3\pi M)$ for mass $M$. The finite interpolation gives the same frequencies as Rayleigh's free-drop calculation. Initial displacement, velocity, forcing and the observation duration are needed to predict a time series. A rational implicit midpoint step exactly conserves $v^2+\omega^2 x^2$ for a stable unforced mode. The phase per step is $2\arctan(\omega\Delta t/2)$. Integrating the elementary inequality $0\le z-\arctan z\le z^3/3$ bounds the phase error after $N$ steps by $(\omega T)^3/(12N^2)$. For general initial shapes through degree $L$ there are $(L+1)^2-4$ real shape amplitudes and as many velocities once volume and origin are fixed. An axisymmetric three-mode experiment needs just three amplitudes and their velocities. [Finite evolution](surface.py) · [Rayleigh's original calculation](https://www.jstor.org/stable/113738)

## What a clock can read outside

For a weak, slowly varying source, compare two clocks held at fixed positions in the body's frame. Use a common weak-field coordinate time, matched zero point and known kinematic corrections. With the convention $V=+GM/r$ the induced contribution to their fractional rate difference is $-(\delta V_A-\delta V_B)/c^2$. A real clock moving with the surface also samples the background potential change $-g\xi$. With the direct tide included, its surface potential signal is $(1+k_l-h_l)U_l$, where $h_l=g\xi_l/U_l$ and $k_l=\delta V_l(R)/U_l$.

For a uniform sphere,

$$
\delta V_l(r)=\frac{3g}{2l+1}\left(\frac Rr\right)^{l+1}\xi_l .
$$

For density jumps $\Delta\rho_i$ at radii $a_i$, each displaced interface instead contributes its own exterior multipole. At the outer surface

$$
\frac{\delta V_l(R)}g=\frac3{2l+1}\,
\frac{\sum_i \Delta\rho_i(a_i/R)^{l+2}\xi_{li}}
     {\sum_i \Delta\rho_i(a_i/R)^3}.
$$

Take equal positive jumps at $R/2$ and $R$. Give both models one unit of the same small surface displacement. Moving the inner interface by one such unit instead of zero adds exactly $1/30$ of that unit to $\delta V_2/g$. The total mass, static surface gravity and visible outer shape agree. This is a kinematic source counterexample. Predicting which internal motion a forcing actually produces needs a material law. [Layer calculation](solid.py)

There is a separate, assumption-light control for exterior precision. Let $B$ bound the total variation of the signed mass change inside radius $a<r$. Since $|P_l|\le1$, truncating the Newtonian potential after degree $L$ incurs at most $(GB/r)(a/r)^{L+1}/(1-a/r)$. Add the two endpoint bounds for a differential clock and divide by $c^2$. For error at most $10^{-3}GB/r$ one needs at most degree 10 at $r=2a$ or 369 at 50 km above a radius of 1,738 km. This is worst case. The much shorter lunar model below uses evidence about forcing and material. The bound concerns potential values and fixed exterior clocks. Taking gradients, evaluating inside matter or following radiative changes requires a corresponding bound for that observable. [Rational tail certificate](surface.py)

## Uniform elastic matter and a single near–far contrast

A uniform, isotropic, incompressible solid has a different static work law. For $x=r/R$ write the radial displacement as $\xi(a x^{l-1}+b x^{l+1})Y_l$. Incompressibility fixes its tangential coefficient on each power $x^j$ to $(j+2)/[l(l+1)]$ times the same radial amplitude multiplying $\nabla_S Y_l$. The static shear equation $\mu\nabla^2\mathbf u=\nabla p$ admits these two regular radial powers, with the harmonic gravitational force absorbed into pressure. For unit surface displacement, $a+b=1$. Vanishing tangential surface traction gives $2(l-1)a/l+2(l+2)b/(l+1)=0$, fixing $a=l(l+2)/(2l+1)$. The elastic pressure is $2(2l+3)\mu b \xi x^l/(lR)$. Combining it with the radial strain gives the normal restoring traction $(\mu\xi/R)D_l^{s}$,

$$
D_l^{s}=\frac{2(l-1)(2l^2+4l+3)}{l(2l+1)},\qquad
s_l=\frac3{2l+1},\qquad
h_l=\frac{1}{1-s_l+D_l^{s}\mu/(\rho gR)},\qquad k_l=s_l h_l .
$$

The gravitational surface restoring term is positive for $l\ge2$. The shear energy is nonnegative, so the static displacement on this sector has a unique driven solution for positive rigidity. At zero rigidity the surface readout remains determined. Algebraically this agrees with the classical homogeneous Love solution at every degree. [Independent formula and numerical elastic study](https://doi.org/10.1093/mnras/stw491) · [Exact reduction](solid.py)

Now permit a weak, real, degree-one material perturbation along a supplied unit vector $\mathbf p$ on a spherical background. Use the same frequency for the input tide and output response. To first order, rotation covariance allows one map from degree two to degree three for a given vector. The symmetric traceless cubic made from a trace-free quadrupole and one vector is unique. Equivalently, if $H_l$ is a harmonic homogeneous Cartesian polynomial then the degree-raising projection of $(\mathbf p\cdot\mathbf x)H_l$ is $(\mathbf p\cdot\mathbf x)H_l-|\mathbf x|^2(\mathbf p\cdot\nabla H_l)/(2l+1)$. The retained response to known tide maps $U_2,U_3$ at the surface is

$$
\delta V_3=k_3^0 U_3+\lambda\Pi_3[(\mathbf p\cdot\mathbf n)U_2],
\qquad
\delta V_2=k_2^0 U_2+\tfrac75\lambda\Pi_2[(\mathbf p\cdot\mathbf n)U_3].
$$

For a given degree, the mass moment conjugate to the surface forcing in reversible work is $(2l+1)R\,\delta V_l/(4\pi G)$ in angular integral normalization. The up and down projections are adjoints with the ordinary angular inner product. Equality of mixed work derivatives supplies the factor $7/5$. All matrix entries can be evaluated by finite Cartesian contractions. One scalar therefore fills the entire $7\times5$ map and its reciprocal, provided the contrast axis, spherical background, linear regime and in-phase response are supplied. An unknown axis, several independent angular patterns, dispersion or a phase lag add material information. Other harmonic degrees are outside this projection. Nothing in the finite count fixes $\lambda$ or converts it to a mantle temperature. [Polynomial matrices and normalization](angular.py)

The Earth tide explains a degeneracy. At exact near-side alignment, $\Pi_3[xP_2(x)]=(3/5)P_3(x)$. Differentiating a unit tide direction supplies two equal terms for the quadrupole and three for the octupole. Thus small direction changes give mixed/native ratio $(2/5)d/R$, where $d$ is the Earth–Moon distance. Distance variations give $(3/5)(3/4)d/R=(9/20)d/R$ from the $d^{-3}$ and $d^{-4}$ forcing laws. The two numbers are close and $d/R$ is large. After the static field absorbs the permanent bulge, a directional interior can look very much like one enhanced ordinary octupole in the actual lunar orbit. The dated measurements test how much of that difference survives. [Orbit and clock readouts](measurements.md#the-spacecraft-and-clock-observables)

## Deriving the material coefficient from shear work

The coefficient has a physical meaning on the uniform elastic reference. Specify a small fractional modulus perturbation $\delta\mu/\mu=c(x)\,\mathbf p\cdot\mathbf n$, where $x=r/R$. The density and static shape are held fixed. The variation of the tidal compliance under a stiffness change is $\delta K^{-1}=-K^{-1}\delta K K^{-1}$. Its measured cross term therefore needs the work of the perturbation on just the two *unperturbed* tidal displacement fields. Internal displacements introduced at first order are already accounted for by this stationary-work identity. The physical inputs are the reference stiffness, the near-side direction and the radial distribution of shear contrast.

Choose $\mathbf p$ as the polar axis to evaluate the scalar. Let $H_l(\mathbf x)=x^l P_l(n_z)$ in Cartesian coordinates measured in units of $R$. For unit radial displacement at the surface the two-power solution gives the polynomial vector

$$
\mathbf u_l=\frac{a}{l}\nabla H_l+
 b\left[-\frac{2H_l\mathbf x}{l+1}
       +\frac{l+3}{l(l+1)}\,x^2\nabla H_l\right].
$$

Write $\epsilon_l$ for its symmetric strain. The bilinear modulus variation is $2\mu R\int x^2 c(x)n_z\,\epsilon_3:\epsilon_2\,dx\,d\Omega$. Divide by $\int P_3 n_z P_2\,d\Omega=4\pi(3/35)$ to obtain the angularly projected work. With $q=\mu/(\rho gR)$ the external coefficient is

$$
\boxed{\displaystyle
\lambda=-q\,h_2 k_3^0\int_0^1 W(x)c(x)\,dx,\qquad
W(x)=80x^3-\frac{754}{5}x^5+\frac{2544}{35}x^7 .}
$$

The rational coefficients follow by integrating Cartesian monomials of the two strains. Independent spherical-component quadrature gives the same values. Removing the odd material perturbation and squaring a single mode recovers its known normal traction. Interchanging the input and readout yields exactly $7\lambda/5$ for the reverse coefficient. These checks cover normalization, elastic work and sign. [Polynomial strain and finite work](shear_work.py) · [Independent checks](../../simulator/test_material_tides.py)

There is one observable radial average. With $y=x^2$,

$$
W=x^3\left[80(1-y)^2+\frac{46}{5}y(1-y)+\frac{66}{35}y^2\right],
\quad \int_0^1W\,dx=\frac{83}{21},\quad
\int_0^1 xW\,dx=\frac{38}{15}.
$$

Thus every depth $0<x\le1$ has positive weight. A positive measured $\lambda$ requires a negative weighted near-side modulus perturbation. An infinity of different profiles can have exactly the same moment. For a finite measurement protocol, divide the radius into $N$ equal shells and measure $c$ once at each midpoint. If $|c(x)-c(y)|\le B|x-y|$, weight each reading by the exact rational integral of $W$ on its shell. The absolute error on the work integral is at most $(83/21)B/(2N)$. A bounded readout error $\delta$ contributes at most $(83/21)\delta$. Multiplication by $q h_2 k_3^0$ gives the tolerance on the exterior response. Substructure of unrestricted amplitude between finitely many samples could evade those samples. The smoothness or variation bound must come from the physical problem.

For the homogeneous reference calibrated on GRAIL $k_2$, a linear-depth contrast $c(x)=Ax$ gives $\lambda=-0.006876 A$. Using the observed order-zero octupole and the reconstructed range-rate transfer yields $A=-0.00889\pm0.00181$ from its quoted error alone. For any bounded profile on this reference, the nominal response requires $\sup |c|\ge0.00570$. The sign and minimum magnitude follow without choosing a temperature law. The magnitude depends on the assumed reference Moon and orbit operator. Only the degree-two calibration and the imposed material profile enter a forward calculation. The independently supplied background of the layered comparison has a different spherical response. [Forecasts, controls and sizes of the inferred contrasts](measurements.md#what-the-inferred-shear-contrast-means)
