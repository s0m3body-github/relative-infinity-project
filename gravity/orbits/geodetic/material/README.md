# How bound matter moves in the geometry of light and clocks

Two masses and the stress holding them together suffice for the gyroscope considered here. Give both the local geometry already used to calculate light paths and clock intervals. Varying the material action then determines how the centre falls and how the spin turns. The spin is the angular momentum of the moving parts **including the binding stress**. For a small freely falling body with negligible external torque this gives the usual geodetic drift, with no adjustable spin coefficient. Extending the same metric coupling to every form of matter remains a physical hypothesis. [Constituent derivation](derivation.md) · [Earlier family of spin-only alternatives](../README.md)

Clock comparisons measure energy differences. A shift in the energy of every internal level of one material leaves its clock frequency unchanged, yet a spatial gradient of that shift changes the force on the whole body. An exact two-cell example preserves both the clock and light readings while producing different free-fall accelerations. MICROSCOPE measures precisely this type of difference. [Clock-preserving counterexample](derivation.md#which-part-follows-from-the-computational-clock-law) · [Earlier eclipse measurements of the light geometry](../../../solar_deflection/README.md)

## Two measurements of the matter law

| Published observable | Hajduch with common metric coupling | Standard reference | Measurement | Hajduch minus measurement | Reference minus measurement |
| --- | ---: | ---: | ---: | ---: | ---: |
| Gravity Probe B, corrected north–south drift, mas/yr | −6608.01 | −6606.1 | −6601.8 ± 18.3 | −6.21 (−0.34σ) | −4.30 (−0.23σ) |
| MICROSCOPE, Ti minus Pt acceleration ratio, units of $10^{-15}$ | 0 | 0 | −1.5 ± 2.3 statistical ± 1.5 systematic | +1.5 (+0.55σ) | +1.5 (+0.55σ) |

The two experiments test different responses. Gravity Probe B tracked the orientation of four spinning quartz rotors against IM Pegasi. Its published joint drift includes corrections for star motion and solar precession. The Hajduch calculation uses the measured 97.65-minute orbital period, Earth’s monopole and first-order quadrupole, and the spatial curvature coefficient from the project exterior. GR on that same approximate orbit gives −6608.01 mas/yr. The table uses the mission’s more detailed GR result, a difference of −1.91 mas/yr between calculations. No gyro reading sets a parameter. [Everitt et al., Tables II–III](https://arxiv.org/abs/1105.3456) · [Shestople et al., flight period](https://doi.org/10.1088/0264-9381/32/22/224017) · [Independent orbit integration and error budget](../README.md#which-orbital-radius-belongs-in-the-prediction)

MICROSCOPE measured the electrostatic accelerations needed to keep concentric proof masses in equilibrium in Earth orbit. Its primary observable is $\eta=2(a_{\rm Ti}-a_{\rm Pt})/(a_{\rm Ti}+a_{\rm Pt})$. The mission calibrated miscentring and instrumental couplings, modelled gravity gradients and thermal responses, and handled transient glitches. The independently weighed outer Ti and inner Pt cylinders were 0.300939 and 0.401706 kg. The rest-frame metric derivative gives each cylinder’s passive mass, and momentum in a boosted frame gives its inertia. Their masses cancel separately in the predicted acceleration. Universal monopole motion gives a zero difference. The suite compares the published joint estimate with a combined uncertainty of $\sqrt{2.3^2+1.5^2}=2.746$ in the displayed units. Both theories have identical predictions here. [Touboul et al., final measurement](https://doi.org/10.1103/PhysRevLett.129.121102) · [Experiment, reductions and uncertainties](https://arxiv.org/abs/2209.15488) · [Pooled measurements](data/microscope_joint.csv)

The same material transport gives a companion check for Earth’s rotation. With $x^0=ct$, the stationary metric term is $g_{0i}=-H_i$ in the project’s signed light travel cost. Its antisymmetric connection turns the resting material axis with $\boldsymbol\Omega=-(c/2)\nabla\times\mathbf g_0=(c/2)\nabla\times\mathbf H$. The earlier spherical-current calculation gives **−39.220 to −39.219 mas/yr** on the west–east axis, compared with **−37.2 ± 7.2** measured and **−39.2** for mission GR. The central signed residuals are −2.02 and −2.00 mas/yr. The material calculation still assumes the stationary mass-current field used for light. The experiment combined the two axes using covariance, so this second component and the four individual gyros are controls on the pooled comparison. [Stationary rotating-source model and independent inputs](../../../static_fields/finite_gravity_candidate.md) · [Both axes for all gyroscopes](../data/gyroscopes.csv) · [Adler and Silbergleit, spin in the weak rotating metric](https://arxiv.org/abs/gr-qc/9909054)

## What happens inside the rotor?

Two exact finite rotors have different speeds and binding fractions. Both have inertial mass $E/c^2$. Both give the same gravitational mass when the geometry acts on the entire closed body.

| Unit endpoint mass and radius | Slower rotor | Faster rotor |
| --- | ---: | ---: |
| Endpoint chord speed in units of $c$ | 0.2654 | 0.6335 |
| Total rest-frame energy | 2.22804 | 4.22537 |
| Energy carried by the binding strip | 0.15364 | 1.64057 |
| Weight divided by inertia, complete action | 1 exactly | 1 exactly |
| Keep the binding energy and omit its spatial stress | 1.06559 | 1.24549 |

The last row predicts different accelerations for the two model bodies. It exposes the role of stress even when all energy has been counted. The numerical speeds were chosen to give exact rational lengths and areas. Real quartz and the flight alloys enter through the closed-body, small-size limit. The calculation does not determine their microscopic material parameters. The derivation also checks electromagnetic binding in four stationary hydrogen states using the project’s previously integrated Coulomb wavefunctions. [Exact rotor and Coulomb results](data/calculations.json) · [Weight, inertia and boundary terms](derivation.md#the-same-action-supplies-weight-and-inertia)

A finite body can turn even while its centre follows the common free-fall law. In a field that stretches along one direction and compresses along another, mirror-image inclinations give opposite torques with the same acceleration. Halving the radius at fixed internal speed and endpoint mass reduces the torque by a factor of four. Solving for the next endpoint positions directly gives the same first-order effect as varying the whole rotor’s orientation. The same Newtonian tidal moment recovers the Earth–Moon figure torque used in two existing laser-ranging cases. [Finite-body calculation and lunar comparison](derivation.md#a-finite-body-in-a-varying-field)

![Two rotor orientations in a tidal field and the exact torque curve compared with independently evolved endpoints](data/tidal_torque.png)

The arrows show the differential acceleration after removing the shared acceleration of the centre. Circles on the torque curve come from solving for the endpoints. The dashed curve gives the analytic half-radius prediction. [Figure source](figure.py)

## Following a small gyroscope around an orbit

Use an exactly spherical Schwarzschild exterior as a benchmark, with $u=GM/(rc^2)$ at areal radius $r$. In the local static tetrad let a tangent vector have components $(t,x,y,z)$ along time, outward radius, orbital tangent and orbit normal. The metric connection along a circular geodesic per unit azimuth is
$$
A(t,x,y,z)=(-\sqrt u\,x,\ -\sqrt u\,t+\sqrt{1-2u}\,y,\ -\sqrt{1-2u}\,x,\ 0).
$$
It follows from $g_{tt}=-(1-2u)$, $g_{rr}=(1-2u)^{-1}$ and $g_{\phi\phi}=r^2$ on the equator. The material four-velocity is in the kernel of $A$. On the spatial rest plane $A^2=-(1-3u)I$. For $N$ equal sectors use the Lorentz map $(1-hA/2)^{-1}(1+hA/2)$, $h=2\pi/N$, on the material tangent chart. Reconstruct the constituent momenta from the endpoint and binding actions at each sector, join the adjacent cuts, and read the rest-frame angular momentum from the vertices. Each sector uses one internal rotation step and recentres its tangent chart on the next cut. At fixed internal speed the rotor size and internal period may be scaled together to fit that step. This experiment takes the compact-body limit across the width of the rotor. The calculation in the varying field above resolves the width explicitly. [Orbit implementation](orbit.py) · [Circular holonomy benchmark, Rothman, Ellis and Murugan](https://arxiv.org/abs/gr-qc/0008070)

At $u=3/25$ the continuum angle relative to the original direction after one revolution is exactly 72°. The material readout gives 76.10356°, 73.04588°, 72.26276° and 72.06577° for 12, 24, 48 and 96 sectors. For $\kappa=\sqrt{1-3u}$ the finite unwrapped angle is $2\pi-2N\arctan(\pi\kappa/N)$. Its absolute discretization error is bounded by $(2\pi\kappa)^3/(12N^2)$ from the integral of $1-1/(1+x^2)$. Integer roots, Machin's formula and the first omitted alternating arctangent term enclose the arithmetic. On the specified branch their bisections or decreasing series terminate at any positive requested precision. The tabulated bounds cover the specified circuit only. [Refinement results and numerical momentum mismatches](data/calculations.json)

At Earth’s compactness, even a small error closing a coordinate rotation can dominate the physical drift. A 4096-sector raw circuit gives a spurious **−1.375 million mas/yr**. Subtracting the same finite rotation at $u=0$ gives **−6608.0090**. This subtraction uses a calculable flat-space control. Its relative error against $2\pi(1-\kappa)$ is at most $(\pi/N)^2$ by bounding the arctangent derivative between its two arguments. At $2^{27}$ sectors the raw rate is −6608.0142 and the flat-referenced rate is −6608.01293 mas/yr. The large-$N$ calculations use the exact repeated-map angle. Both include the earlier first-order fixed-period $J_2$ correction. Mixed higher-order Earth terms lie outside this approximation. Rounding the independently reported flight period alone moves the prediction by about ±0.56 mas/yr. [Orbit calibrations](../README.md#which-orbital-radius-belongs-in-the-prediction) · [Finite flight enclosures](data/calculations.json)

## The 32 published MICROSCOPE segments

The archive contains both estimators (ADAM and M-ECM), their statistical errors, the in-phase $x$ and quadrature $z$ components, the instrument and spin mode, and the thermal, quadratic and total segment systematics. Values are in units of $10^{-15}$. The final statistical column of the systematic tables repeats the ADAM uncertainty. The main measurement uses the Ti–Pt instrument (SUEP). The Pt–Pt instrument (SUREF) measures a same-composition control. The joint Pt–Pt result is $0.0\pm1.1$ statistical $\pm2.3$ systematic. Both pipelines process the same segments. [Source tables 6, 7, 10 and 11 and equations 15–19](https://arxiv.org/pdf/2209.15488) · [Segment data](data/microscope_segments.csv)

| Segment fit, inverse statistical variance | SUEP, 19 Ti–Pt | SUREF, 13 Pt–Pt |
| --- | ---: | ---: |
| ADAM $x$ | −1.79 ± 2.20 | −0.55 ± 1.01 |
| M-ECM $x$ | −1.15 ± 2.55 | −0.73 ± 1.15 |
| ADAM $z$ | +1.38 ± 2.20 | +1.54 ± 1.01 |
| M-ECM $z$ | +1.34 ± 2.55 | +3.09 ± 1.15 |
| ADAM $x$, $\chi^2$ about the mean / degrees of freedom | 27.35 / 18 | 47.97 / 12 |
| ADAM $z$, $\chi^2$ about the mean / degrees of freedom | 48.54 / 18 | 152.74 / 12 |

These diagnostics use statistical errors from the printed rows. The errors on the table means exclude the shared systematics. The corresponding ADAM-weighted mean systematic allowances are 1.45 and 2.22. The paper quotes its own weighted segment estimates of −1.8 ± 2.2 and −0.4 ± 1.1. Our Pt–Pt reconstruction from the printed rows differs slightly and shows appreciable segment scatter, especially in quadrature. The primary Ti–Pt score uses the mission’s global solution, which fits the combined observations and supplies its own uncertainty. Each published flight result enters the suite once. [Reconstruction and mode splits](records.py) · [Numerical diagnostics](data/calculations.json)

A concrete alternative is an additional material force from a varying electromagnetic strength. Set $\Phi=-U$, $\partial\ln\alpha/\partial(\Phi/c^2)=\kappa_E$ around Earth and $Q_A^e=\partial\ln m_A/\partial\ln\alpha$. Varying $-m_A(\alpha)c^2d\tau$ gives the leading acceleration factor $1+\kappa_E Q_A^e$. The published alloy fractions and the Damour–Donoghue semiempirical response give $Q_{\rm Ti}^e-Q_{\rm Pt}^e=-0.001936$. If this is the only anomalous force, the measured sign and amplitude give $\kappa_E=(0.775\pm1.418)\times10^{-12}$, including measurement errors in quadrature. The nuclear response model, near-unity mass prefactor, and assumption of one variable constant are additional inputs. A common acceleration cancels from the composition contrast. The earlier solar test constrains a specified solar coupling. [Composition and instrument](https://arxiv.org/abs/2209.15488) · [Damour and Donoghue, Eq. 76](https://arxiv.org/abs/1007.2792) · [Solar coupling and its retirement](../../../solar_free_fall/README.md)

## Reproduction and remaining physics

Run from the project root using standard Python. The archived table extraction additionally uses Poppler's pdftotext. The authors’ PDF for the extraction has SHA-256 b5616529ea9fa33deed012fcdaa8442f147a6e1940f5ec7d4a60c9f878c58112. The two-station torque cross-check also uses the existing lunar study environment. [Author PDF](https://arxiv.org/pdf/2209.15488) · [Table extractor](microscope_tables.py) · [Implementation tests](../../../../simulator/test_material_transport.py)

~~~sh
python3 -S -m unittest simulator.test_material_transport simulator.test_geodetic_drift
python3 -S -m simulator check --case gpb-geodetic-drift --table
python3 -S -m simulator check --case microscope-material-fall --table
python3 -S -m gravity.orbits.geodetic.material.study --out build/material-transport/replay
curl -fL https://arxiv.org/pdf/2209.15488 -o build/material-transport/replay/microscope.pdf
python3 -S -m gravity.orbits.geodetic.material.microscope_tables build/material-transport/replay/microscope.pdf build/material-transport/replay/microscope_segments.csv
build/lunar-rotation/env/bin/python -m unittest gravity.orbits.lunar_echo.attitude.test_physics
build/exchange-detuning/env/bin/python -m gravity.orbits.geodetic.material.figure --out build/material-transport/replay/tidal_torque.png
~~~

The derivation explains geodesic motion and spin transport for compact, closed matter whose local action uses one metric. A five-dimensional computational law that forces those couplings for all constituents, including quantum spin and nuclear binding, remains open. A finite, self-gravitating material evolution also needs a solution of the field equations with this source and a stability or refinement estimate for its observable. These are independent of the agreement of the two present flight measurements with GR. [Ranked foundations audit](../../../../foundations/local_dynamics/README.md) · [Weak source and stability problem](../../../compact_binary/README.md)

The subsequent field study derives equality of the weak tensor monopoles for sectors connected by momentum exchange. It also constructs a physical clock that preserves local recoil while changing free fall, and a proper-time update that removes this force on a worked branch. Seattle’s pendulum reversal and the Stanford rubidium comparison test two further material pairs. [Field derivation and free-fall observations](../../../material_universality/README.md)
