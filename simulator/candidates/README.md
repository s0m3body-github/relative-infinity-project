# Which simulations can we rule out?

**Hajduch’s thesis motivates a search over physical mechanisms.** A proposed limit on local change, a hidden update order and an extra connection between distant regions are three separate hypotheses. Here we specify what each example can change in a record. The observations used in building these comparisons are already known. [Two future expansion cases](../../cosmology/expansion_rate/acoustic/reservation.md) remain reserved.

[Prior choices](protocol.md) · [Results](comparison.json) · [Four million paired trials](sample.json) · [Three-detector bound](../../foundations/local_dynamics/entanglement/connectivity/choice/coalition/README.md) · [Verification](verification.json)

| What we kept fixed | What we varied | Decisive record |
| --- | --- | --- |
| Signal speed and transverse separation | Moving matter and longitudinal length | A second arm separates two explanations of the same echo |
| Orbital coefficients of a static sphere | Ruler | The second bending coefficient differs |
| Two directions and one selection bit | Number of paths | Interrupting one connection reveals redundancy |
| Two strong correlations using the same outcome | Every joint distribution compatible with them | A joint reading of the other detectors must change |

## How to prune a family

1. Name the state, shared dynamics, preparations, allowed interventions and observation map. Declare which calibration inputs, constants and special cases are supplied. Declare a cost **before** comparing results.
2. Express the predictions in common measurable parameters with their range of validity. Reject candidates outside the agreed constraints. Leave a missing prediction open. Keep a passing control and a failed control.
3. For identical responses within that interface, prefer a candidate only if every specified resource is no larger and at least one is smaller. A missing cost blocks this comparison. Keep tradeoffs. A new measurement, failure mode or attached instrument can reopen an elimination.
4. Freeze the surviving mechanism and score unseen source groups once. Keep the [development history](../register-audit.md), including the alternatives that failed.

This ranks explicit candidates. There is no enumeration of all programs compatible with a finite data set. A result about one interface earns no general removal of a physical assumption. See the [five physical checks](../programme.md#tests-of-a-microscopic-interaction) and the [dependency inventory for these comparisons](inventory.json).

## Can a speed limit determine clocks, length and simultaneity?

[Signal chase](kinematics.py) · [Ion inputs and signs](audit.py) · [Earlier clock reductions](../../synthesis/relativity/parity/clocks.py)

Use a laboratory clock and length unit, $c=1$, and signed laboratory velocity $|v|<1$. Assume isotropic straight light paths in this chart, a unit transverse separation independent of velocity and a unit rest length. A transverse light leg obeys $t^2=1+(vt)^2$. Relative to the rest clock the tick rate is $f=\sqrt{1-v^2}$. Restoring units, $v^2+(c\,d\tau/dt)^2=c^2$ is also the flat relativistic interval rearranged. The light clock gives a construction for one device.

For a moving longitudinal length $\ell$ the two leg times are $\ell/(1-v)$ and $\ell/(1+v)$. **Imposing equal round-trip times in the two orientations** forces $\ell=f$. Requiring a material clock to track the light clock is a further physical assumption. Set the distant display to the midpoint of the local emission and return readings. Its offset per moving unit is $-v$. The resulting coordinates

$$
X=(x-vt)/\ell,\qquad T=ft-vX
$$

invert by changing $v$ to $-v$. The calculation checks the inverse and the individual leg readings at rest and at both signs of 0.1, 0.6 and 0.9. The midpoint prescription fixes a convention. Resetting a distant display by itself cannot change a local reunion count.

At $v=0.6$, compare readings on the material clock. The two perturbations multiply one quantity by $1+0.01v^2$.

| Preparation | Longitudinal return | Transverse return |
| --- | ---: | ---: |
| Matched clocks and rulers | 2 | 2 |
| Uncontracted longitudinal arm | 2.5 | 2 |
| Changed material rate only | 2.0072 | 2.0072 |
| Changed longitudinal length only | 2.0072 | 2 |
| Changed distant display only | 2 | 2 |

A common speed bound permits every row. The open task is to derive the material and ruler responses for independently constructed bodies and moving clocks from their interactions.

### How tightly does one actual clock constrain the model?

Take a common material rate $f_m=f(1+\chi v^2)$ and retain the original light propagation and Doppler geometry. For parallel and antiparallel frequencies $p,a$ and rest frequencies $r,s$ assume $p/r=f_m/(1-v)$ and $a/s=f_m/(1+v)$. Their ratio fixes the speed independently of this common factor. Their geometric mean measures $1+\chi v^2$.

[Botermann et al., Table I](https://arxiv.org/pdf/1409.7951#page=4) supply $(p,a,r,s)=(777210326.98,384225534.98,546455143.0,546474960.7)$ MHz with widths $(1.25,1.6,0.43,0.43)$ MHz. Propagating those four errors independently gives $v=0.33837722$ and $\sqrt{pa/(rs)}-1=+1.4745\pm2.3003$ parts per billion. At that central speed the two-width screen gives

$$
-2.731\times10^{-8}<\chi<5.306\times10^{-8}
$$

with the displayed endpoints rounded outwards. The [machine record](comparison.json) keeps the actual endpoints and prediction-minus-observation residuals. The zero coefficient passes and both 1% controls fail. This reduction reuses the clock data. It cannot determine the rod response, a synchronization convention or a generic preferred frame.

## What can a static clock select?

Use the [clock and ray derivation](../../gravity/orbits/radial/derivation.md) in the distant-clock coordinate with isotropic radius and $u=GM/(rc^2)$. Write $f=1-u+d u^2+\cdots$ and $h=1+u+e u^2+\cdots$. The static metric coefficients give $\beta=d+1/2,\ \gamma=1$. The bending term at order $(GM/(bc^2))^2$ is $\pi(4+e-d)$ for impact parameter $b$.

The transfer $g(x)=(1-x/2)/(1+x/2)$ equals the **inverse square** of the receding Doppler factor $k(x/2)$. Rapidity adds in the product. The reciprocal symmetry makes $\log g$ odd. Normalization and the postulated additive load then give $d=1/2$ for every fixed split. The two-check control has $d=1/4$. The [Park et al. reduction](https://doi.org/10.3847/1538-3881/aa5be2) with the Cassini constraint gives $\beta-1=(-2.7\pm3.9)10^{-5}$. Only the control misses the two-width screen. This reuses existing tracking information.

The reciprocal ruler has $e=1-d$, the harmonic ruler $e=1/4$. For the transfer family the bending coefficients are $4\pi$ and $15\pi/4$. The lower bound $2\exp(1)GM/c^2$ on the reciprocal critical impact follows immediately from $\operatorname{artanh} y\ge y$. The scientific question is what physics imposes the load and ruler. In the ideal continued exterior an inward subcritical ray has no turn and reaches the zero of the rate only at infinite distant time. A material surface can truncate the exterior, reflect or emit. Neither the area minimum nor that delay specifies collapse or image brightness.

[The coefficient map](search.py) leaves the other eight [post-Newtonian parameters](https://arxiv.org/abs/1403.7377) unspecified. Moving sources, preferred-frame effects and radiation need dynamics. A static fit supplies no binary-pulsar or wave prediction.

## How many connections are needed?

[Prepared network](links.py) · [Resource comparison](search.py) · [Original selector](../../foundations/local_dynamics/entanglement/connectivity/choice/README.md)

Prepare two common isotropic directions, a sender, an ordinary three-edge path and optionally one or two one-edge paths at pair creation. Each edge carries one bit forward per step. A selects the direction with larger absolute projection and sends its index along every path. B uses the first arrival by the decision deadline. If none arrives B selects locally. Each observer receives one sign. The program can audit the paths separately. A step is an update count, pending a physical clock model.

The comparison requires the coordinated 45° mean sign product at step one, before the singlet sign reversal. The costs count extra paths, bits launched including late ones and first arrival in the intact preparation. The cut removes one extra path if present.

| Extra paths | Cost vector | Ordinary | After a cut |
| ---: | --- | ---: | ---: |
| 0 | (0, 1, 3) | 0.5 | 0.5 |
| 1 | (1, 2, 1) | $1/\sqrt2$ | 0.5 |
| 2 | (2, 3, 1) | $1/\sqrt2$ | $1/\sqrt2$ |

One path dominates two for the ordinary task. Delivery is identical for either bit and every prepared list, so no sign can distinguish the extra copy. Permit a cut and the equivalence disappears. Both remain for investigation because the protocol specifies no required answer after a cut. A reliability requirement would further restrict this set.

A direct edge is local on the assumed graph. It carries an influence after the setting choice across a distance ordinary space cannot cover by the deadline. The [Delft experiment](https://arxiv.org/abs/1508.05949) motivates the causal question. This model supplies extra adjacency, an order, synchronized steps, ideal shared directions and concealed endpoint state. It has no derivation of link formation, energy and momentum accounting, reuse, or compatibility with relativistic observations. An observer with access to the directions and index could test which remote axis selected the larger projection. The no-signalling checks cover only the stated outputs.

### Why test more than two detectors?

* With independent settings and Bell-local factorization, CHSH is at most 2. The [shared selection protocol](https://arxiv.org/abs/quant-ph/0507120) gives $E(a,b)=a\cdot b$. Hence $|S|\le\|b_0+b_1\|+\|b_0-b_1\|\le2\sqrt2$ for unit axes. The geometry and selection law supply this ceiling. A one-bit path alone allows $A=r,\ B=r(-1)^{xy}$ with a fair hidden sign $r$. Both signs are individually fair yet CHSH reaches 4. See the [review of Bell correlations](https://arxiv.org/abs/1303.2849).
* Copying the selected index preserves each pair law while exposing the setting to the combined receiver record. The [joint bound and 225 checks](../../foundations/local_dynamics/entanglement/connectivity/choice/coalition/README.md) show exactly when any repair preserving both specified pair tables is impossible.
* Inversion of the two shared directions kills the three-sign mean. A separate positive control for X/Y settings sends two setting bits to C. Given fair independent A and B signs, C emits their product times $(-1)^{m/2}$ for an even number $m$ of Y settings, and times an independent coin otherwise. Exhaustion of all eight settings gives $XXX-XYY-YXY-YYX=4$ and unchanged proper marginals. The extra parity law is an independent input. Reproducing this table leaves general multipartite dynamics open.

### Simulation check

The [sampling code](sampling.py) used 16 separately seeded streams and common inputs across interventions. With four million lists, the mean products (one estimated standard error) were $0.499691\pm0.000433$ locally, $0.707222\pm0.000353$ with A selecting and $0.706979\pm0.000354$ with B selecting. The triple product was $-0.000049\pm0.000500$. The [record](sample.json) retains sums and second moments for the **paired** difference of agreement indicators. All matched sign products agreed with the original code. These are implementation checks.

## Where to compare a proposed law

| Method | What to bring to the comparison |
| --- | --- |
| [Effective field theory](https://arxiv.org/abs/hep-th/0701053) and [Lorentz tests](https://arxiv.org/abs/0801.0287) | Derive the leading operators, symmetries, frame and scale in the relevant matter and photon sectors. A computational mesh has no measured pitch. A physical lattice requires matching and a continuum error bound. |
| [Preferred-frame gravity](https://arxiv.org/abs/1802.04303) and [pulsar constraints](https://arxiv.org/abs/1311.7144) | For an Einstein–æther or low-energy Hořava comparison identify the dynamical field, its couplings, wave speeds and binary response. A program's update order alone predicts none of these. |
| [Minimum description length](https://arxiv.org/abs/math/0406077) | Specify a code for the law, parameters at required precision, preparation, apparatus and residuals. This comparison uses direct resource counts. It makes no shortest-program claim. |
| [Computational mechanics](https://arxiv.org/abs/cond-mat/9907176) and [quantum memory](https://arxiv.org/abs/1102.1994) | Fix the process, accessible past, admissible actions, memory type and prediction loss. A minimal predictor for those records need not be a unique microscopic law. |

[Collins et al.](https://arxiv.org/abs/gr-qc/0403053) illustrate how high-scale symmetry breaking can survive in low-energy observables through radiative corrections. [Groot Nibbelink and Pospelov](https://arxiv.org/abs/hep-ph/0404271) illustrate symmetry restrictions on allowed operators. A universal percent-level estimate for every finite update rule would require assumptions these examples do not establish.

## Replay

From the repository root, the first two commands use the standard library. The paired replay and [joint optimization](../../foundations/local_dynamics/entanglement/connectivity/choice/coalition/README.md#independent-numerical-challenge) also need NumPy and SciPy.

```sh
python3 -S -m simulator.candidates
python3 -S -m unittest simulator.candidates.test_candidates cosmology.expansion_rate.acoustic.test_reservation
python3 -m simulator.candidates.sampling
```

[Verification record](verification.json) separates the new tests, archived controls and historical replays. Both preparations retain 132 joint passes, 83 joint misses, 33 reference-only and 13 candidate-only passes. The stage-survival run matched all 261 archived case digests. The ideal preparation matched 258. The three [known arithmetic differences](../lab/arithmetic.md) remain visible. The 19 study checks include archive verification, with existing filter, receiver and refinement flags preserved. None of the seven existing interventions receives removal credit. See the [held-out protocol](../../cosmology/expansion_rate/acoustic/reservation.md) for what would qualify as new evidence.
