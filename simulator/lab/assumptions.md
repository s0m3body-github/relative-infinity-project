# What changes if we remove a law?

The first [assumption matrix](specs/matrix.v1.json) records at least one reason to revisit each of the 261 historical comparisons. It covers both preparations. The [definitions](specs/assumptions.v1.json) distinguish laws, apparatus, initial conditions, calibrations, fits, limits, exceptions and decision criteria. The [review receipt](assumption-review.json) records 121 definitions across the register and the study contracts.

Start with the **33 cases where only the calibrated reference passes**. Each has a specific challenge in the matrix. The [priority register](../../synthesis/counterexamples/README.md#first-priority-for-research) gives the underlying measurements and older failures. The same experiments can appear in more than one case. A reason to retest a prediction establishes neither mathematical necessity nor a unique physical cause.

## Read the matrix

```sh
python3 -S -m simulator.lab matrix --reference-only
python3 -S -m simulator.lab matrix second-width.v1
python3 -S -m simulator.lab cases hydrogen-extra-width
python3 -S -m simulator.lab plan second-width.v1 simulator/lab/index.py
```

Each row links a physical proposition to named cases and explains how the observable depends on it. The case view adds the measurement, independent calibration, criterion, source and past verdict for each preparation. It also retains the original [inventory](../../synthesis/consolidation/world/relational/inventory.json) under `dependencies`. Only two historical IDs belong to that smaller inventory.

| Assumption | Observable | Test of the link |
| --- | --- | --- |
| Second equal radiative width | Hydrogen and helium-ion 2p lifetimes | Change only the rate sum. Keep the ordinary current and all four readings. |
| Fixed delay transferred from two pulsars | B1913 and J1757 decay | Keep the fitted delay common and the conservative masses independent. |
| Half of the stress returning after a mode cycle | White-dwarf eclipse timing and spectroscopic gravity | Keep the half-share separate from the later quarter-share forecast. |
| Absolute 2p light calibration | Optical integral in two hydrogen calculations | Repeat both scales with the 100 eV training data fixed. |
| Source geometry | Atom phase and mechanical responses | Recheck source positioning for each apparatus. A common sensitivity to placement leaves the field law open. |

The planner returns three independent lists. A file may occur in two of them.

* `scientifically_mapped` records explicit experimental contract inputs, case IDs and declared physical assumptions.
* `software_mapped` records Python modules and the endpoints of dependency edges, including modules with no importers.
* `awaiting_scientific_classification` retains **all** changes outside the scientific graph. A software match leaves this list unchanged.

The narrower `unmapped` list contains inputs absent from both graphs. In the [review](assumption-review.json), the index itself was known to software and pending scientific classification while `unmapped` was empty. Review provider candidates separately. A study may pin a file without declaring every effect of that file on every historical measurement. An empty cell always leaves a question open.

## Controlled interventions

The [mechanical clock memory](../../foundations/present/launch/memory/switch/README.md) adds [eighteen definitions](specs/assumptions.v12.json). The branch starts with two launches of matter at the same central phase. It reaches the reciprocal receiver, calibration, energy transfer and two-arm alternatives. Use `python3 -S -m simulator.lab plan spring-contact.v12` to follow the affected records. The archived work failures and the [original equal-time error](../../foundations/present/launch/memory/switch/finite.md) are regression controls.

The [moving receiver](../../foundations/present/launch/memory/switch/transit/README.md) adds [ten definitions](specs/assumptions.v13.json). Follow `timing-moments.v13` through the two kinetic arms, a transverse momentum readout and an internal mode. Dependencies include earlier instruments used for comparison. The [apparatus inventory](../../foundations/present/launch/memory/switch/transit/inventory.json) identifies what operates in each case.

The [collective field tests](../../quantum/electron_current/radiation/moving/transport/stress/clock/collective/README.md) add [fourteen definitions](specs/assumptions.v8.json). Keep the single unsplit calibration when changing the internal transfer, and keep the relative-mode cost when equating the variations of two levels. Compare an absolute pin and cut links before crediting a common pole. A successful rest response leaves the speed of light and current exchange open. The optical comparison uses two existing reductions.

The [source and receiver study](../../quantum/electron_current/radiation/moving/transport/stress/clock/collective/signals/README.md) adds [eleven definitions](specs/assumptions.v9.json). It tests whether one could remove the independently imposed change in clock rate. A material derivative couples each level to the emitted field, conditional on a prescribed exterior, two-level projection, a calibrated gain, an external time reference and fresh binary memories. Keep inactive gates, both held sources, two independent propagators, the short-distance miss and the unphysical negative pulse. The [later actuator control](../../quantum/electron_current/radiation/moving/transport/stress/clock/collective/signals/operation.md) changes only the applied history in the shell preparation. Its higher peak rate and energy cost are extra assumptions. It has separate [run records](../../quantum/electron_current/radiation/moving/transport/stress/clock/collective/signals/runs.md) and no impact on the historical score. No physical law has been removed on identical inputs.

The [autonomous shell](../../quantum/electron_current/radiation/moving/transport/stress/clock/collective/cavity/README.md) adds [thirteen definitions](specs/assumptions.v10.json). Parent contracts preserve the earlier switch, stationary and diagonal comparisons. The new launch replaces a prescribed history by an initial velocity and optional correlated field, with an explicit stiffness calibration. The finite flow changes the equilibrium profile and adds complementary inertia. Keep the kinetic energy placement test, two-percent detuning on the prescribed drive, five-percent spring control, missing recoil work and every probe. The receiver uses the full even sector and a new calibrated rotation. The sign reversal compares a single field and preparation with different physical readouts. None of these alternatives removes an earlier law on identical inputs.

The [local shell](../../quantum/electron_current/radiation/moving/transport/stress/clock/collective/local/README.md) adds [fourteen definitions](specs/assumptions.v11.json). The inherited contracts track controls and alternatives. The local law replaces a collective support by anchored faces. A common drive is calibrated on one source and transferred without equalizing work. A second copy and port alignment replace a wave-specific rotation. Keep the two [failed](specs/scale-uniform.v1.json) [normalizations](specs/scale-transfer.v1.json) alongside the corrections. The current [comparison](../../quantum/electron_current/radiation/moving/transport/stress/clock/collective/local/comparison.md) tests whether the field driving the two clocks can also produce their mechanical response. It adds conditional mathematical coverage with no change in measured score, verified physical removal or independent empirical transfer.

The [binding and receiver experiments](../../quantum/electron_current/radiation/moving/transport/stress/clock/dressing/README.md) add [ten definitions](specs/assumptions.v7.json). The charged-pole calibration stays fixed when the neutral exchange supplies the binding term. Test the original interaction and the recalibrated interaction with its binding variation frozen separately. For the receiver, a transient can persist in the limit of small amplitude. Keep the four extra clock cycles needed by the tested gradual preparation in its cost.
The [microscopic actions and static clock test](../../quantum/electron_current/radiation/moving/transport/stress/transverse/maxwell/action.md) add [six definitions](specs/assumptions.v6.json). A renormalizable Dirac–Maxwell action fixes the stress in its stated operator basis. The scalar doublet permits additional responses on both masses and the contact. The two numerical studies hold the contact curvature coefficient at zero and keep the metric volume factor. These mathematical checks add no measured case or verified removal.

The [pressure comparison](../../quantum/electron_current/radiation/moving/transport/stress/transverse/README.md) adds [ten definitions](specs/assumptions.v4.json). Replace the scalar curvature insertion at fixed flat poles, with and without the extra kinetic subtraction. Keep the transverse stress distinct from the pressure integral and from the spectral test. The three-dimensional fermion control changes the dimension, forces and operator basis together.

The [radial experiment](../../gravity/orbits/radial/README.md) adds [ten definitions](specs/assumptions.v3.json). The two rulers share the same central load, asymptotic calibration and clock. The observable fixes weighted distance. Each model independently determines the coordinate radii for the two neighbouring stations. The replacement compares nine paired preparations, including the two-check control. The underlying curvature and the supported-body work comparison have separate premises.

The [clock extension](../../quantum/electron_current/radiation/moving/transport/stress/clock/README.md) adds [twelve definitions](specs/assumptions.v2.json). Use their full versioned names. The three clock comparisons hold the flat poles, source profiles, times and packet inputs fixed. They retain the signed difference of the independently fitted inertias.

The [intervention code](interventions.py) runs named alternatives on identical inputs. Use the simulator environment for the full historical providers. The project cluster runs the comparisons inside [architecture review](../../rip_queue/studies/architecture-review.json).

```sh
python3 -m simulator.lab intervene second-width --remove
python3 -S -m simulator.lab intervene boost-vertex --replace-with uniform-lab
python3 -S -m simulator.lab intervene boost-vertex --replace-with lab-vertex
python3 -S -m simulator.lab intervene volume-contact --remove
python3 -S -m simulator.lab intervene scale-conversion.v2 --replace-with fixed-conversion.v2
python3 -S -m simulator.lab intervene radial-inverse.v3 --replace-with radial-harmonic.v3
python3 -S -m simulator.lab intervene minimal-scalar-stress.v4 --replace-with improved-scalar-stress.v4
python3 -S -m simulator.lab intervene scalar-pole --remove
python3 -S -m simulator.lab equivalences
```

The report lists affected measurements and studies, comparisons, limitations and any affected IDs still lacking a complete implementation. For example, removing the scalar pole lacks replacement dynamics. It returns the affected studies and no computed prediction. The frozen contact has a central comparison only. The other responses remain untested. No intervention can award simplification credit.

### Fresh removal on measured data

Removing the second equal width doubles the predicted lifetime. The replacement uses [the current calculation](../../quantum/electron_current/radiation/hydrogen.py). The length-form reference, observed lifetimes and error criterion remain fixed. Positive margin means the residual lies inside two quoted errors.

| Case | With second width, ns | Ordinary current alone, ns | Smallest remaining margin, ns | Outcome |
| --- | ---: | ---: | ---: | --- |
| Hydrogen, two foils and gas | 0.79810756 | 1.59621511 | 0.00078489 | GAP → PASS |
| Helium ion, quench observation | 0.04984973 | 0.09969946 | 0.00013246 | GAP → PASS |

Both preparations reuse these readings. The result reproduces a known exclusion of the equal extra channel at fixed ordinary coupling. It leaves unequal channels and changes to the ordinary current open. The original gaps stay in the historical score.

### Equivalence register

| Candidate choices | Indistinguishable observation | Distinguishing intervention | Evidence |
| --- | --- | --- | --- |
| Full field and omitted finite self terms | Longitudinal balance | Measure the transverse projection at $z=0.25$. | [Maxwell tensor](../../quantum/electron_current/radiation/moving/transport/stress/transverse/maxwell/tensor.md) |
| Half-coupled metric and no perturbation | Linear interval shift at its zero | Resolve either absolute level shift or move the transfer to a flank. | [Bound interval](../../quantum/electron_current/radiation/moving/transport/stress/transverse/maxwell/clock.md) |
| Universal rescaling and a distance selected on a single clock | One mean-normalized beat slope | Use the same held source and distance for the other composition. Compare both level forces. | [Neutral receiver and finite distance](../../quantum/electron_current/radiation/moving/transport/stress/clock/response/README.md) · [Dependencies](specs/assumptions.v5.json) |
| Comoving emission and laboratory uniform emission with an imposed rate | Soft lifetime, rest split and pooled opposite beams | Keep a direction tag and count the positive hemisphere | [Fresh continuum calculation](../../quantum/electron_current/radiation/moving/observations.md) |
| Minimal scalar coupling and curvature coefficient 1/2 | Flat preparation and forward mass normalization | Measure signed splitting near transfer 2.59951690178 | [Archived continuum and ring checks](../../quantum/electron_current/radiation/moving/transport/stress/README.md) |
| Common and frozen conversion | Flat poles and free dispersion | Compare the held phase and acceleration of each level in the same gradient | [Release and support](../../quantum/electron_current/radiation/moving/transport/stress/clock/clock.md) |
| One clock, reciprocal and harmonic rulers | Static orbital and light coefficients at leading post-Newtonian order | Three circumferences at equal clock-weighted distances or bending at the next order | [Radial controls](../../gravity/orbits/radial/runs.md) |
| One transfer with reciprocal ruler and two checks with harmonic ruler | Entire static optical index at the same mass | Material orbital response with the Mercury calibration | [Optical degeneracy](../../repo/publication/clock_case/README.md) |
| Minimal and improved planar scalar stresses | Pole positions, total mass and pressure integral | Resolve the leading transverse stress at small momentum transfer | [Both pole controls](../../quantum/electron_current/radiation/moving/transport/stress/transverse/scalar.md) |
| Two different Thirring charges with equal tidal coefficient | Proper-time limit and leading tidal rate response on the same prescribed field | Compare normalized weak translation at the same range or add a second, untuned frequency | [State, apparatus, calibration and scope](../../cosmology/emergent/clock_fourth_checks.md#physical-dependencies-and-scope) · [Rational sign proof](../../cosmology/emergent/clock_fourth.md) |

The proposed direction, binding, clock and radial measurements have no new laboratory scores here. The Mercury comparison uses an existing reduction. The uniform control packages an imposed time law with a rule for directions. A smaller count of labels cannot price those ingredients. The comparison also leaves energy, duration and reuse unpriced. The earlier finite-mass and high-frequency calculations are outside the continuum substitution.

## Changing an assumption

1. Preserve every issued definition. A short name such as `scalar-pole` always means `scalar-pole.v1`. A changed proposition needs a new file such as `assumptions.v2.json`, a new digest in [the catalogue](catalogue.py) and an explicit `scalar-pole.v2` reference in a new contract. Keys within an assumptions file are unqualified. The file supplies the version.
2. Keep the [issued matrix](specs/matrix.v1.json) and its digest. For a successor issue a new matrix, update the active selection and check exact case membership and reference-only controls in both preparations. The [workflow](../../.github/workflows/structure.yml) checks published versioned files for edits, moves and deletions.
3. State which inputs are being held fixed and write an adverse test. Implement the alternate law explicitly. List every affected claim still lacking an adapter. Require signed residuals, numerical resolution at the decision boundary and the full cost of the new inputs.
4. Distinguish a fresh numerical calculation, a provider replay that may reuse archived inputs, and verification of stored trajectories. Preserve earlier failures and test the same joint predictions before recommending a removal.
