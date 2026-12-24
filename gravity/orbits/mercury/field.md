# Mercury's perihelion from the general finite edge equation

On both project meshes the leading local vacuum equation selects a Schwarzschild exterior on the smooth, static, spherical branch. The calculation uses every interior edge type of the original four-dimensional equation. The radial shell action and the MESSENGER result supply no equations or fitted coefficient in this derivation. Existence and convergence of a globally solved finite mesh with the Sun as a source remain open. [General field equation](../../field_equations/hajduch_finite_gravity.md) · [Earlier spherical reduction](../../static_fields/hajduch_spherical_vacuum.md) · [Exact calculation](field_limit.py)

## Extracting curvature from the edge balances

Take the two regular tilted Freudenthal meshes used in the vacuum study, with its shorter time step, cell volume $V=1/4$ before scaling, all 24 four-simplices per cell, and all 15 independent edge directions. Set the cosmological constant to zero and take a vacuum patch outside the source. The original edge equation uses $K=\sin\delta$ around a rotation hinge and $K=\sinh\delta$ around a boost hinge. In a regular vacuum patch carrying finite smooth curvature, each deficit is of order $\ell^2$ at mesh scale $\ell$. Since both responses have unit slope at zero, their difference from the Regge deficit starts at order $\ell^6$. The leading curvature calculation therefore uses the flat edge Jacobian of the **general** law. This expansion is in mesh spacing. The spacetime curvature supplied as an unknown at a point can include the full nonlinear dependence on the metric.

At a mesh event use an orthonormal, freely falling frame. For local vertices $\ell X,\ell Y$, the short geodesic squared interval is

$$
q_{XY}=\ell^2\eta(Y-X,Y-X)-\frac{\ell^4}{3}R(X,Y,X,Y)+O(\ell^5).
$$

This follows by integrating the normal-coordinate metric $g_{ab}(x)=\eta_{ab}-R_{acbd}x^cx^d/3+O(|x|^3)$ on the unperturbed straight segment. A variation of the flat segment with fixed endpoints has zero first variation. Smoothness over a normal neighborhood and bounded curvature derivatives are assumptions. Miller studied the related weighted residual for Regge calculus. [Miller, *Regge Calculus as a Fourth Order Method*](https://arxiv.org/abs/gr-qc/9502044)

For each oriented edge $d$ at the origin the solver translates every incident simplex so the edge starts at the same event. It forms the above curvature term for all ten simplex intervals and multiplies by the simplex Jacobian. Adding the contributions gives $L_d(R)$, the coefficient of $\ell^2$ in the edge balance. The six bivector components of $X\wedge Y$ give 21 symmetric quadratic columns. Their one algebraic redundancy is the four-form, which vanishes on a simple bivector. The columns span all 20 independent algebraic curvature components. The program builds these columns before computing any Ricci contraction. [Simplex Jacobian and signature checks](../../vacuum_wave/certificate.py) · [Edge assembly](field_limit.py)

Let $D_{d,ab}$ map a symmetric metric perturbation to $d^a d^b h_{ab}$, with both off-diagonal terms included. Exact rational arithmetic on each tilt gives

$$
 -2D^\mathsf{T} L(R)/V=\operatorname{pack}(G^{ab}(R)).
$$

The right side comes from an independent Ricci contraction in signature $(-+++)$, with a factor two for off-diagonal entries. The map has rank ten. The raw equations still have five independent nonzero responses on Ricci-flat input. Merely sampling geodesic distances generally fails them. Let $B$ be the edge Jacobian for a uniform correction $b_d\ell^4$ to each edge type. Its rank is five, $BD=0$, and its kernel is exactly the ten metric directions. For **every** Ricci-flat input the program solves $Bb=-L(R)$ on a five-dimensional complement and verifies all 15 corrected equations. For nonzero $G^{ab}$, projecting with $D^\mathsf{T}$ proves no such correction can remove the residual. Smooth variations of the local correction enter one order later. [Computed ranks and spherical equations](data/field.json)

This is a local consistency and solvability result at the first curvature order. It assumes a smooth metric limit with the tested tangent stencils or their frame transforms. It supplies neither the global gluing and boundary solution nor an inverse stability estimate over Mercury's orbit. Cell scale is numerical. The known growing modes of the unrestricted meshes and the failure of inherited intervals on a sourced subdivision still apply. The laboratory timing error or the numerical tolerance of the orbital integrator cannot bound these field errors. [Mesh stability](../../vacuum_wave/README.md) · [Subdivision counterexample](../../static_fields/hajduch_spherical_vacuum.md#what-happens-when-an-edge-of-the-four-dimensional-solution-is-split)

## Solving the spherical vacuum equations

Use areal radius $R$, a static time $t$ normalized by a distant stationary clock, and $ds^2=-N^2c^2dt^2+dR^2/s+R^2d\Omega^2$. Both $s$ and $N$ are unknown positive functions. In an orthonormal frame take 1 radially outward. Write $A=R_{0101}$, $B_t=R_{0202}=R_{0303}$, $C_r=R_{1212}=R_{1313}$, and $D_s=R_{2323}$. Comparing radial and tangential planes gives

$$
 A=(sN''+s'N'/2)/N,\quad B_t=sN'/(RN),\quad C_r=-s'/(2R),\quad D_s=(1-s)/R^2.
$$

On both meshes the three independent projected balances are $2C_r+D_s=0,\ 2B_t-D_s=0,\ A+B_t-C_r=0$. Their one-dimensional vacuum kernel is $(-2,1,-1,2)$. The first equation gives $(R(1-s))'=0$. Set the constant to $2m$, with $m=GM_\odot/c^2$ fixed by the Newtonian far field. The second gives $(\log N^2)'=(\log s)'$. The distant clock sets $N^2=s=1-2m/R$. Substitution satisfies the third equation. The exterior solution holds for $R>2m$ up to the material boundary and under the smooth-branch assumptions above.

There is a direct check at the order Mercury measures. Keep $s$ fixed and change the squared lapse to $L=s+k(m/R)^2$. The radial balance becomes $2B_t-D_s=-2k m^2(1-m/R)/(R^4 L)$. Every nonzero $k$ with $L>0$ fails already at this order. The mass calibration and linear field alone would have admitted it. [Executable counterexample](orbit.py)

## From the exterior to an orbit

Integrating the radial ruler relation to normalized isotropic radius $r$ gives $R=r(1+m/(2r))^2$. In $u=m/r$ the squared lapse is $1-2u+2u^2+O(u^3)$, and the spatial scale squared is $1+2u+O(u^2)$. Thus the dimensionless post-Newtonian parameters are $\beta=\gamma=1$. This result uses no Mercury coefficient.

Take the general law's test-particle action, the sum of proper lengths, in this smooth exterior. In units $c=1$, let $j=R^2d\phi/d\tau$, and let $z=1/R$. The radial energy equation gives $z''+z=m/j^2+3mz^2$, with primes now denoting azimuthal derivatives. Inserting a Kepler ellipse $z=(1+e\cos\phi)/p$ into the correction gives a resonant cosine term and a forward shift $6\pi m/p$ per radial cycle to first post-Newtonian order. Here $p=a(1-e^2)$ is a length. This is the excess angle between successive closest approaches relative to inertial directions in the plane.

Using JPL's approximate J2000 elements $a=0.38709927$ au, $e=0.20563593$, the solar mass parameter and a representative 0.2408467-year period gives **0.1035173 arcsec per orbit**, or **42.9806 arcsec per Julian century**. The all-orders Schwarzschild integral on the same representative turning radii gives 42.98058 at the displayed precision. Its rational remainder bounds arithmetic for fixed inputs. Replacing the radial period by the catalogued sidereal period, and interpreting fitted Keplerian elements as turning-point labels, are sufficient at the quoted 42.98 precision. A high-precision comparison uses the dated range measurements. Park et al. infer $42.9799\pm0.0009$ for the solar gravitoelectric term and $575.3100\pm0.0015$ for the total advance along Mercury's mean orbit plane, in arcsec per century. These fitted contributions share data. [JPL elements](https://ssd.jpl.nasa.gov/planets/approx_pos.html) · [JPL physical periods](https://ssd.jpl.nasa.gov/planets/phys_par.html) · [JPL solar mass](https://ssd.jpl.nasa.gov/astro_par.html) · [Park et al., Table 3](https://fileserver-az.core.ac.uk/download/pdf/83235115.pdf#page=6) · [Dated range test](README.md)
