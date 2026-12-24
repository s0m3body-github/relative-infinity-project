# Does a material gyroscope follow the same geometry as light?

After correcting for reference motion, Gravity Probe B reported a north–south drift of **−6601.8 ± 18.3 milliarcseconds per year** relative to inertial space. Using the published orbital period, Earth’s monopole and quadrupole, and torque-free parallel transport, the smooth Hajduch exterior predicts **−6608.01 mas/yr**. Its signed residual is **−6.21 mas/yr**, or **−0.34** reported standard errors. GR evaluated with the same geometry gives the same answer. The mission’s detailed GR value is **−6606.1 mas/yr**, with a signed residual of **−4.3 mas/yr**. A finite bound-matter action now derives torque-free spin transport under the physical hypothesis that each constituent and its binding use the clock and light metric. [Material derivation and independent free-fall test](material/README.md) [Everitt et al., joint result and four gyroscopes, Table II](https://arxiv.org/abs/1105.3456) · [Measured flight period, Shestople et al.](https://doi.org/10.1088/0264-9381/32/22/224017) · [Executable comparison](records.py)

## What fixes the coefficient?

Use geocentric nonrotating coordinate axes, a weak static potential \(U=GM/r>0\), coordinate velocity \(\mathbf v=d\mathbf x/dt\), and \(\mathbf g=\nabla U\), directed inward. At first post-Newtonian order the project’s smooth spherical metric gives \(g_{00}=-1+2U/c^2\) and \(g_{ij}=(1+2\gamma U/c^2)\delta_{ij}\), with \(\gamma=1\) from the curvature solution. Geodesic motion gives \(\dot{\mathbf v}=\mathbf g\) to the order needed. The initial gyroscope axis points toward IM Pegasi. Its accumulated deflection in the orbital plane is the north–south readout. The previously studied west–east drift reverses sign with Earth’s angular momentum. The geodetic term survives for a nonrotating Earth. [Project curvature solution](../mercury/field.md) · [Flight readout axes](https://inspirehep.net/files/ed750b3415a09e55686b66baab034604) · [Earlier west–east calculation](../../static_fields/finite_gravity_candidate.md)

Let \(S^\mu\) be a spin vector orthogonal to the four-velocity \(u^\mu\). For a torque-free, freely falling material axis, assume \(DS^\mu/d\tau=0\). Orthogonality gives \(S^0\simeq\mathbf v\cdot\mathbf S/c\). Inserting the metric in the connection gives
\[
c^2\dot{\mathbf S}=(1+\gamma)(\mathbf v\cdot\mathbf S)\mathbf g
-\gamma(\mathbf g\cdot\mathbf S)\mathbf v-\gamma(\mathbf v\cdot\mathbf g)\mathbf S .
\]
The spatial rest spin is \(\mathbf s=(1+\gamma U/c^2)\mathbf S-\mathbf v(\mathbf v\cdot\mathbf S)/(2c^2)\). Differentiate this expression using the same orbit. The symmetric terms cancel, leaving
\[
\dot{\mathbf s}=\boldsymbol\Omega\times\mathbf s,\qquad
\boldsymbol\Omega=(\gamma+\tfrac12)\,\mathbf v\times\mathbf g/c^2 .
\]
The spatial metric supplies \(\gamma\). Transforming to the moving rest spin supplies the other half. A sufficient stronger matter assumption is a symmetric, locally conserved stress tensor universally coupled to this connection. At pole–dipole order the torque-free angular momentum equation is \(DS^{\mu\nu}/d\tau=p^\mu u^\nu-p^\nu u^\mu\). Choosing the momentum centroid gives \(p^\mu=mu^\mu+O(S^2)\) at linear order in spin. This supplies parallel spin transport for the small test rotor. The finite rotor derives conservation from vertex variations. Its smooth completion gives the momentum-centroid limit, while a finite rotor in a tide exhibits a measurable-in-principle torque. [Constituent action and limits](material/derivation.md) [Adler on the assumptions behind GP-B](https://doi.org/10.1088/0264-9381/32/22/224002) · [Pole–dipole spin equations](https://academic.oup.com/mnras/article/308/3/863/973826)

## A finite counterexample for the local budget

On a short interval let \(b=\boldsymbol\Omega\,\Delta t/2\). The finite update
\[
\mathbf s'=\mathbf s+\frac{2[b\times\mathbf s+b\times(b\times\mathbf s)]}{1+b\cdot b}
\]
is an orthogonal rotation, acts locally, and has an exact rational implementation for rational inputs. The rotation angle is \(2\arctan |b|\) and its first-order rate is \(\boldsymbol\Omega\). For one fixed generator the angular error per step is at most \(2|b|^3/3\), from the integral for the arctangent. If the generator varies, it must also be resolved along the orbit. [Finite update and arithmetic bounds](transport.py)

Now add \(\lambda\,\mathbf v\times\mathbf g/c^2\) to the generator only for material spin. In the static field the source-rest observer supplies the velocity convention and the local gradient supplies the other vector. The update still preserves the norm exactly. Lifting a rotated spatial rest vector as \((0,\mathbf s')\) in the new comoving orthonormal frame preserves \(u\cdot S=0\). In the test-spin approximation the same initial worldline, clock counts, light paths and spin-odd response persist at every \(\lambda\), while the north–south drift changes. At \(\lambda=-3/2\) it vanishes for \(\gamma=1\). GP-B gives \(\lambda=-0.00141\pm0.00415\) from the measured error alone when the metric and orbit inputs are held fixed. No GP-B drift entered the prediction at \(\lambda=0\). A rotor with metric length and binding-area actions selects zero extra coefficient from its total orbital angular momentum. A derivation of universal matter coupling from the computational law remains open. [Twist of the actual constituents](material/derivation.md) [Executable norm, reversal and rate checks](../../../simulator/test_geodetic_drift.py)

## Which orbital radius belongs in the prediction?

Li et al.’s GPS-derived short-period mean **semimajor axis** is about 7018.0 km, bracketed by 7017.9–7018.2 km in their figure. Shestople et al. report the flight **period of 97.65 min**. Both come from the orbit determination, independently of the measured gyroscope drift. We use the period as the primary input because a quadrupole-distorted polar orbit has several distinct mean radii. Earth’s \(GM=398600.435507\) km³/s² comes from DE440. The calculation uses \(R_E=6378.1363\) km, \(J_2=0.00108263\), and a Julian year. [GPS semimajor axis, Li et al., Fig. 4](https://einstein.stanford.edu/RESOURCES/presentations/tech_reviews/sdarticle.pdf) · [Flight period, Fig. 8 and section 5.3](https://doi.org/10.1088/0264-9381/32/22/224017) · [JPL constants](https://ssd.jpl.nasa.gov/astro_par.html) · [IERS numerical standards](https://iers-conventions.obspm.fr/content/tn36.pdf)

For a nearly circular polar orbit define \(r_0=\langle r\rangle\), \(j=J_2(R_E/r_0)^2\), and \(\mu=GM_E\). Adler and Silbergleit’s equations 55 and 59 give an orbit-averaged drift magnitude equal to the spherical answer at \(r_0\) times \(1-9j/8\). The circular angular rate at the same mean radius receives the factor \(1-3j/8\). Equivalently, if \(r_K=[\mu(T/2\pi)^2]^{1/3}\), the period implies \(r_0=r_K(1-j/4)\) at this order. The signed drift at fixed measured period is therefore
\[
-(\gamma+\tfrac12)\frac{\mu}{c^2 r_K}\frac{2\pi}{T}
\left[1-\tfrac12 J_2(R_E/r_K)^2\right].
\]
The code encloses the arithmetic for this specified formula using rational bounds on \(\pi\) and an integer-bisection cube root. Rounding the printed period by ±0.005 min moves the drift by ±0.56 mas/yr. That is a last-digit sensitivity, without a statistical interpretation. [Adler and Silbergleit, polar-orbit average](https://arxiv.org/abs/gr-qc/9909054) · [Period calculation](transport.py)

A second calculation integrates the Cartesian \(J_2\) force and accumulates \(\mathbf v\times\mathbf g\) along the orbit. It adjusts equatorial radius and transverse speed so the spacecraft reaches the pole after a quarter of the measured period with zero radial speed. Reflection completes an exactly symmetric orbit of this model. It gives **−6608.0113 mas/yr**, mean radius **7022.814 km**, and mean osculating semimajor axis **7018.114 km**. The latter falls inside the tracking figure’s bracket. Halving the maximum integration step reproduces the quoted digits. Using 7018 km directly as a circular radius would give −6626.01 mas/yr. [Numerical orbit and two integration steps](data/orbit_check.json) · [Independent force integration](orbit_check.py)

The size of that difference can also be calculated. In the stationary polar orbit, the virial relation gives \(\langle v^2\rangle=(\mu/r_0)(1-3j/4)\) at first order, since the orbit average of \(P_2(\cos\theta)\) is \(1/4\). Averaging the osculating relation \(1/a=2/r-v^2/\mu\) gives \(\langle a\rangle=r_0(1-3j/4)\) to the same order. Interpreting the plotted value as this average gives **−6608.24 mas/yr**. The period-based calculation avoids requiring a precise definition of the filtering used for the figure. Mission eccentricity, inclination, higher geopotential moments, exact guide-star projection and observation weighting enter a full flight reduction. The **1.91 mas/yr** difference from mission GR measures the scale of the discrepancy between the two calculations. It cannot be assigned to any one omitted effect from these inputs.

## The measured drift

| Corrected north–south estimate | mas/yr |
| --- | ---: |
| Gyroscope 1 | −6588.6 ± 31.7 |
| Gyroscope 2 | −6707.0 ± 64.1 |
| Gyroscope 3 | −6610.5 ± 43.2 |
| Gyroscope 4 | −6588.7 ± 33.2 |
| Published joint estimate | **−6601.8 ± 18.3** |

The mission corrected for the guide star’s north–south proper motion of \(+27.3\pm0.1\) mas/yr and a solar geodetic contribution of \(+7.3\pm0.3\) mas/yr. Its joint uncertainty combines statistical, model-sensitivity and systematic covariance. Only the joint estimate is scored. This study uses the published reductions. NASA also catalogs the two-second Level 2 collection and its orbit-determination data. [Mission measurement, Tables II–III](https://arxiv.org/pdf/1105.3456) · [Transcribed records](data/gyroscopes.csv) · [NASA Level 2 collection ASGR-00002](https://nssdc.gsfc.nasa.gov/nmc/dataset/display.action?id=ASGR-00002)

~~~sh
python3 -S -m unittest simulator.test_geodetic_drift
python3 -S -m simulator check --case gpb-geodetic-drift --table
python3 -m gravity.orbits.geodetic.orbit_check --out build/lunar-attitude/orbit_check.json
~~~
