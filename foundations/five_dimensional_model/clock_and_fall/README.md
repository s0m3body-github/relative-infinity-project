# Can one local direction determine both a clock rate and free fall?

In a stationary spherical field, Hajduch’s existing exchange law admits a description using three spatial dimensions and a local capacity normalized to one. The direction perpendicular to space tells us how a released body starts to move. To compare two clocks, follow the signal and accumulate the changes in that direction between them. Inside a hollow shell the direction is upright everywhere. A body released there stays put, yet an outside clock can receive fewer ticks when the shell is tighter. The calculation below obtains both readings from the shell’s material energy and radius. Two terrestrial experiments test the relation between the readings in a weak field.

The author’s time-and-gravity arrow also suggests a material process that is sensitive to direction. A circular wire and a spherical shell distinguish central clock load from pull. The Stanford tungsten phases test an explicit directional response on the same nine measured runs. [Ring geometry, measured phases and the full placement bound](direction.md)

The [joint electric and gravitational work study](charged_pair/README.md) derives a balanced charged equilibrium from the logarithmic work. The observer test gives different mass arrangements with identical axial clocks and tidal readings, then predicts the contrast between two off-axis receivers.

## What goes into the law

Measure each radius $R$ by the circumference of a sphere divided by $2\pi$. Let $D=dR/d\ell$ be the change in that radius per unit length measured by a radial ruler. On the increasing-area branch of a spherical spatial embedding, $D$ is the vertical component of the unit normal. It can be specified by rulers without observing an extra direction. Let $f_A/f_B$ mean the number of cycles emitted by a supported clock at A and received per cycle of an identical supported clock at B in steady operation. The outer clock fixes the unit. [Flamm’s spherical construction](https://www.jp-petit.org/papers/cosmo/1916-Flamm-en.pdf) · [Project clock protocol](../../../gravity/static_fields/hajduch_spherical_vacuum.md)

Use the project’s exactly composable link. Neighbours whose log rates differ by $z$ store work $Cz^2/2$, with reciprocal conductance $1/C=1/\rho_i-1/\rho_j$ in an empty shell interval of isotropic radii $\rho_i<\rho_j$. Variation at an empty node conserves flux $q=Cz$. The project’s ruler law gives $R=\rho e^x$ and $d\ell=e^x d\rho$, where $x=q/\rho$. Thus $q/R=xe^{-x}$, $D=1-x$, and the supported rate in this normalization is $f=e^{-x}$. The source strength $q$ has units of length. These are assumptions about exchange and rulers. Giving empty capacity the value one fixes a unit. [Finite link work and its subdivision proof](../../../gravity/compact_binary/strong_fall/moving_shell/derivation.md#exact-subdivision-and-a-spherical-ray) · [Exponential exterior](https://arxiv.org/abs/1805.03781)

For matter, assume a closed test body has inertial mass equal to its total rest energy divided by $c^2$, and all its processes accumulate the same local rate. Its action per outer time is $-mc^2 f\sqrt{1-\dot\ell^2/(c^2 f^2)}$. Variation at release gives $a_{\rm release}=-c^2\,d\ln f/d\ell$, the acceleration seen by the local supported ruler and clock, with outward positive. In an empty spherical interval the two readouts reduce to

$$
a_{\rm release}=-\frac{c^2}{R}(1-D),\qquad
\ln(f_{\rm in}/f_{\rm out})=D_{\rm in}-D_{\rm out}.
$$

A subdivision inserts the same $D$ with opposite signs in adjacent drops. The count survives every finite subdivision exactly. At a thin material surface the clock rate is continuous and the one-sided ruler slopes can differ. Sum the drops **inside each vacuum region**, then exponentiate once. In GR the corresponding vacuum clock transfer multiplies $D_{\rm in}/D_{\rm out}$ on each region and the release is $-c^2(1-D^2)/(2RD)$. A rule using only the two centre inclinations predicts a tight-to-wide count ratio of one. [Closed-body inertia and its assumptions](../../../gravity/compact_binary/strong_fall/moving_shell/derivation.md#can-motion-supply-the-missing-mass) · [Static shell reference](https://arxiv.org/pdf/1606.06292)

There is a limit to taking the drawing literally. At the empty centre of four planar sources, a natural extension of the ruler law gives two positive spatial curvatures and one negative one. A smooth sheet in flat Euclidean four-space cannot produce that sign pattern. The same obstruction occurs in an exact, statically balanced reference solution. [Four-source counterexample and error bound](shape.md)

## Can maintaining the wall use capacity at the clock?

In Hajduch’s proposal, computation occurs where an energy pattern undergoes physical change. A truly empty part of the cavity contains no energy and hosts no process. A marked position there describes a possible clock placement. Putting an atom there adds its own mass and energy, and its cycles can now count as ticks. A light pulse sent from the clock also carries energy through each region it crosses. [Author's process model](../five_dimensional_process_model.md)

Hajduch proposes that maintaining the wall’s material patterns occupies some of the capacity the central clock needs for a transition. Compare two static, uniform shells with the same total mass and different radii. In the smaller shell the wall’s patterns are closer to the atom. The exterior observer counts its pulses against an identical clock held at the same exterior radius in both preparations. The two candidate laws below calculate the wall’s contribution at each clock. Both assume ordinary stationary light transfer and a common first-order clock sensitivity. The calculation neglects the gravitational effect of the clocks and the light. Applying it to clocks and pulses of specified energy would require estimating that effect. [Static relativistic cavity, Eq. 18](https://arxiv.org/html/1606.06292v1)

Suppose each mass element of the wall adds a load proportional to a smooth, isotropic function $K(d)$ of its distance $d$ from a clock. In the weak field, take the fractional slowing to be proportional to the sum. Require the exterior clock’s load to stay fixed as the shell changes radius for every choice of exterior clock radius $B$. The average of $K$ over a shell of small radius $R$ about its centre is

$$K(B)+\frac{R^2}{6}\left(K''(B)+\frac{2K'(B)}{B}\right)+o(R^2).$$

The linear term vanishes because opposite surface directions cancel. The mean square of each directional component is one third. Independence from shell radius forces $(B^2K'(B))'=0$ for every $B>0$. Thus $K=A+C/d$. Requiring the contribution of a single source to vanish at infinity sets $A=0$. The coefficient $C$ still needs a physical calibration. The argument describes additive loads at first order. How a change at the wall affects the atom’s next transitions remains open, as do the contributions of other forms of energy and the clock’s response at larger loads.

Park a second clock nine tenths of the way from the centre to the wall. Measure all lengths in units of the wide-shell radius, and set the central load of that shell to one. For shell radius $R$ and station radius $r>0$, the area fraction between source distances $d$ and $d+\mathrm{d}d$ is $d\,\mathrm{d}d/(2Rr)$ over $|R-r|<d<R+r$. The inverse-distance load is exactly $1/\max(R,r)$. For an alternative positive scalar load proportional to $1/d^2$, averaging gives $\ln[(R+r)/|R-r|]/(2Rr)$ away from the surface, and $1/R^2$ at the centre.

| First-order shell load | Wide centre | Wide, nine tenths to wall | Tight centre (half radius) | Fixed friend, wide → tight |
| --- | ---: | ---: | ---: | ---: |
| Inverse distance | 1 | 1 | 2 | 0.5 → 0.5 |
| Inverse distance squared | 1 | 1.635799 | 4 | 0.274653 → 0.255413 |

Let $\epsilon$ be the fractional slowing at the wide centre relative to infinity. In steady operation the central pulses received per outer cycle are $1+\epsilon(L_{\rm friend}-L_{\rm centre})+O(\epsilon^2)$. Tightening the shell changes this count by $-\epsilon$ for the inverse-distance load and approximately $-3.01924\epsilon$ for the inverse-square load. Both use a friend at twice the wide radius. In GR, fixing the exterior gravitational mass fixes the entire static exterior, and every supported test clock in the empty cavity has the same gravitational rate. These shell counts are theoretical predictions. The separate terrestrial measurements below test the weak clock gradient. Reproduce the load enclosures with `python3 -S -m foundations.five_dimensional_model.clock_and_fall.capacity`. [Finite calculation](capacity.py) · [Station and surface checks](../../../simulator/test_clock_and_fall.py)

## Two preparations of the hollow shell

Hold the outer station at areal radius $B$. Compare thin, static shells of radius $B/4$ and $B/2$. Count central pulses per fixed number of outer cycles. Release a test body, initially at rest, at $3B/8$. It lies outside the tight shell and inside the wide one. The centre, clock, probe and signal have negligible backreaction. The shell includes the energy of its supports and is transparent to the timing signal.

First match the magnitude of the measured outer release acceleration, $h=|a_B|B/c^2=1/40$, in both preparations. This sets $q/B=he^{-h}$ in Hajduch and $q/B=h/(\sqrt{1+h^2}+h)$ in GR. Each model keeps its exterior mass fixed between the two runs. All subsequent readings use finite stations.

| Observable | Hajduch | GR |
| --- | ---: | ---: |
| Central ticks per outer cycle, tight shell | 0.9196758962 | 0.9198930005 |
| Central ticks per outer cycle, wide shell | 0.9740095208 | 0.9740299674 |
| Tight count divided by wide count | **0.9442165365** | **0.9444196085** |
| Probe release, tight shell, in units of $c^2/B$ | −0.1859075810 | −0.1858968428 |
| Probe release, wide shell | 0 | 0 |

The signed count-ratio difference is **−0.0002030719471**, or about 203 fewer tight-shell ticks per million wide-shell ticks. It is a forecast for an ideal compact shell. At fixed areal radius and weak mass length, writing $s=q/R$, Hajduch’s rate minus the Schwarzschild rate starts at $-s^3/6$. Comparing at a common coordinate radius instead would describe different physical spheres.

For a second preparation specify the total proper material energy, $Gm/(Bc^2)=1/40$, and the two held radii. Now the outer pull is a prediction. With $u=Gm/(Rc^2)$, varying the existing stationary shell energy $e^{-x}[mc^2+Rc^4 x^2/(2G)]$ at fixed $m,R$ gives $u=x-x^2/2$. The GR junction gives $q/R=u-u^2/2$. For the tight shell, Hajduch predicts **0.9219733316** central ticks per outer cycle and an outer release of **−0.02433382861** in units of $c^2/B$. GR gives **0.9221679352** and **−0.02433498718**. The wider shell has different binding energy. Its outer pull changes even with the same proper material energy. The preparation prescribes the energy and support at each radius. A microscopic law stabilizing the shell’s matter remains an input to be derived. [Material work and relativistic junction](../../../gravity/compact_binary/strong_fall/moving_shell/stress/derivation.md#what-fixes-the-radial-inertia-of-the-shell)

The solver encloses $x$ starting with $[0,1]$ and applying $x\mapsto s e^x$ at most 48 times on $0\leq s<1/e$. The branch solution stays inside each outward-rounded interval. For the reported tight-to-wide clock comparisons their internal widths are below $10^{-18}$. The replay prints outward decimal endpoints at 17 places. The bound concerns evaluation of the specified physics. [Shell solver](shell.py) · [Independent link, sign and refinement checks](../../../simulator/test_clock_and_fall.py)

## Readings already measured on Earth

Supply the independently determined signed local acceleration and predict the fractional clock gradient with unit coupling, $g/c^2$ in each paper’s sign convention. A higher supported clock ticks faster. All entries below are in $10^{-19}$ per **centimetre**. The signed residual is prediction minus observation. GR gives the same local relation. The test uses each experiment's total uncertainty, with a one-standard-uncertainty acceptance criterion for each published reduction.

| Laboratory and readout | Measured gradient | Hajduch and GR | Signed residual in quoted errors |
| --- | ---: | ---: | ---: |
| Boulder, 14 spatial frequency maps | −9.8 ± 2.3 | −10.900 | −0.48 |
| Boulder, two regions over 92 hours | −12.8 ± 2.7 | −10.900 | +0.70 |
| Madison, 14 blinded runs | −12.4 ± 0.7 statistical ± 2.5 systematic | −10.907 | +0.57 |
| Madison, four height differences from those runs | −11.9 ± 2.6 | −10.907 | +0.38 |

Bothwell et al. give the NGS evaluation at their Boulder laboratory as −9.796 m/s². Their map reduction before the final differential systematic corrections gives −10.0 ± 1.2 in the table units. After correction it gives the first row. The second row reuses the apparatus and data. The paper offers the detailed experimental records on request. [Bothwell et al., Figs. 3–4 and Methods](https://doi.org/10.1038/s41586-021-04349-7) · [NGS free-fall survey, Table 2](https://geodesy.noaa.gov/library/pdfs/NOAA_TM_NOS_NGS_0077.pdf#page=18)

Zheng et al. give independently measured gravity of −9.803 m/s² in Madison. Reweighting the fourteen published run gradients by inverse variance gives −12.36241, with reduced $\chi^2=1.16157$ on 13 degrees of freedom. Scaling the statistical error by its square root gives 0.73391. Apply the reported shared systematic error of 2.5 once. A weighted fit through zero to the four published height differences gives −11.93150, recovering the second reported central value. The two reductions in a laboratory share data and are scored separately. A change of 0.0005 m/s² in either gravity input moves a prediction by less than 0.00056 in table units. [Zheng et al., Fig. 3 and Methods](https://doi.org/10.1038/s41467-023-40629-8) · [Authors’ Fig. 3 data, CC BY 4.0](https://zenodo.org/records/8184043) · [Original CSV](Fig3.csv) · [Executable reduction](clocks.py)

The laboratory clocks support the local clock-to-fall relation at the reported precision. The compact-shell difference remains unmeasured. With closed coasting matter, the same log-clock work predicts zero Earth-minus-Moon differential fall and passes the original lunar laser test. In the Stanford tungsten experiment the weak-field extension passes the six wide phases. At 4.31 cm the upper narrow-arm phase stays above +0.02641 rad throughout the reconstructed 5 mm placement ball. The top of the measured two-error interval is +0.01298 rad. The stable material response beyond the coasting assumption and the local dynamics establishing a nonspherical field still need a physical law. [Lunar derivation and later echo controls](../../../gravity/compact_binary/strong_fall/README.md#earth-and-moon-with-the-composable-clock-law) · [Stanford data, sign and finite bound](ring/README.md)

## Reproduce from the project root

```sh
python3 -S -m foundations.five_dimensional_model.clock_and_fall.shell
python3 -S -m unittest simulator.test_clock_and_fall simulator.test_moving_shell
python3 -S -m simulator check --case boulder-strontium-clock-gradient --json
python3 -S -m simulator check --case madison-strontium-clock-gradient --json
```

The full replay passed 861 implementation tests and retained all 231 preceding case reports in each preparation. The two new experiments bring the total to 233. [Source-data checksum, shell output digest and paired verdicts](replay.json)

The Stanford splitter correction gives common outgoing momenta for both clouds. The 8.95 cm upper narrow-arm phase misses. The two measured changes under biased path occupation agree with the shared weak-field phase rule. [Physical assumptions, data and calibration gap](ring/timing/README.md)
