# Can an unfinished exchange survive until the next event?

**Completed 18 December 2026.** [Results and follow-up control](results.md) · [Archived numerical audit](data/readback.json). The [previous counterexample](integer.md) was a reversible wave calculation that made no exchanges at all. These studies ask whether a limited memory changes that outcome, whether two observers agree on the readings and whether the same material rule survives different instruments. All branches remain experimental. The [existing measurement and parity results](shared-runs.md#frozen-baseline) stand.

## Collection after suspension

The [shared scheduler](https://scheduler.invalid/#studies) holds 3,269 numerical jobs and nine automatic evaluations. One further job depends on all nine evaluations. [Machine-readable handoff](overnight.json) lists the exact revision, study, evaluation and pilot IDs. No pilot enters a study average. Use the nodes for calculations and submit through the scheduler. There is no session process to keep alive.

| Study and implementation | Jobs including evaluation | Evaluation ID |
| --- | ---: | --- |
| [carry](carry.py) | [385](https://scheduler.invalid/?study=dcc7a8edf9584a68890595abab5eaa36#studies) | `b8bf38eca11447df9fd5e82d9ba5e096` |
| [units](units.py) | [385](https://scheduler.invalid/?study=8948d2634bfd4660bfd14f5e8ce3e2a9#studies) | `1316c0e7d790490280cf45025f42ac3a` |
| [stagger](stagger.py) | [385](https://scheduler.invalid/?study=ec0dedd36e6e42e68529111d445d45d7#studies) | `aee34b4baba84571bbdb1d1c9406995e` |
| [halves](halves.py) | [385](https://scheduler.invalid/?study=d9e7094dad3f4f9b9b15c062d1ad0f57#studies) | `2e934446955944e0a88fa8542ec5c3ab` |
| [walk](walk.py) | [361](https://scheduler.invalid/?study=f1076deb5300409d854ee83473ed7083#studies) | `c85c2739120245319d24e2530c9adfa5` |
| [clockfall](clockfall.py) | [406](https://scheduler.invalid/?study=16de753105cc408dbca3fce9122df803#studies) | `67980a13f3b943768e3984c09653285c` |
| [turn](turn.py) | [385](https://scheduler.invalid/?study=1bc0aca7e3e142fc9749c3a7f8e601a8#studies) | `8fa082489fc047f0b13a2a0da2c357d6` |
| [frames](frames.py) | [385](https://scheduler.invalid/?study=8c6e083f54f64eb793ddf50c8ab4f041#studies) | `3daf19b9d8334bab91d828d096c68ed5` |
| [constituents](constituents.py) | [201](https://scheduler.invalid/?study=d2231d4588b04ccdb631c41ba0e0d810#studies) | `4c052e39f00d4ad0a3fa72c073532cc9` |

Start with [the comparison](compare.py) on revision `e6c30446143429d2b8211811de5a84afa376d75b`. Its receipt checks nine IDs, pinned revisions, completed steps and counts of upstream receipts. It records the hash of each parent bundle. From the project root, check status first and fetch completed evidence into `build/brain-compute/results`.

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client status 6b59c20247624cbfb23c43214193d257
python3 -S -m rip_queue.client fetch 6b59c20247624cbfb23c43214193d257
jq -r '.studies[].score' gravity/material_universality/exchange_clock/capacity/overnight.json |
while read -r receipt
do
    python3 -S -m rip_queue.client fetch "$receipt"
done
```

Open `files["review.json"].data.studies` in the comparison and `files["readings.json"].data` for the individual evaluations. Inspect every adverse result. Retrying a failed attempt can change an ID. Check dependencies and pins before reusing a comparison. The [scheduler guide](../../../../ansible/README.md) describes replay by revision. A preliminary frame pilot briefly used the older boost name. The original boost code and recipes are restored byte for byte. Use `capacity-frames` for the new passive transformation.

Brain passed 19 tests and exercised eight reductions with small serialized inputs in [verify.py](verify.py). The later [material pilot](test_constituents.py) checks explicit isotope mass sums and the zero-cycle reference. The [selection test](test_compare.py) forces a good training rule to lose on reserved evidence. These checks cover implementation behavior. Full-size results and scientific interpretations remain pending at dispatch.

## What counts as an improvement?

Use the same ramps, three wave parameters, independent A and B preparations and A minus B as in the [flux study](shared.md#independent-flux-check). Keep the 512-interval, eight-fractional-bit right-first failure as a positive control for a frozen wave. Keep the directly rounded rotation as a forward control and left first with all bits exposed as the reversible control. A perfect inverse does not suffice.

For each field experiment and precision separately, [compare.py](compare.py) chooses a reversible rule using only 64 and 128 intervals and offsets 0, 2/16 and 5/16. Exclude free counter bits, site marks, any wrap or rewind error and any group whose mean activity vanishes. Activity measures the largest change from input over the three preparations, so a nonzero value can still hide an inactive individual preparation. Report all candidates. Minimize the largest group RMS of the visible signal. Keep the declared order on ties. Compare this fixed choice against left first on the remaining coarse offset 8/16 and independently on all 256 and 512 cases. Require strict improvement on both and reapply the diagnostics there. Do not select again on the reserved cases.

This screen prioritizes propagation accuracy. Before crediting a mechanism also inspect flux, superposition, hidden signal, both detector biases and, where available, channel exchange and frame dependence. Inspect paired mean squared-error differences and Monte Carlo standard errors within each study. A selected extremum carries selection bias. Layouts, offsets, rules and some studies reuse random draws. No statistical independence across them is assumed.

## Six signal studies

Each real message has one signed word with $b+4$ bits, $b$ in 8, 12, 16, 20, 24. Baseline units span $[-8,8)$ with spacing $2^{-b}$. Integer values are represented in binary64, with nearest-even rounding unless specified. Count and wrap overflow, and reverse all shear sequences on the stored words. Coefficients, geometry and temporary arithmetic remain supplied separately. No bound on the state of the universe follows.

* **Carry** uses 32 geometries per shard. The donor and aperture see the nearest multiple of 1, 4 or 16. The receiver adds a rounded increment to the entire word. Its low bits survive until the high reading changes. This can accumulate fractions of a visible step. An increment smaller than half a full-word step can still disappear. The full word includes the residue once. The hidden squared amplitude is a discrepancy diagnostic, since the total square includes a cross term.
* **Units** uses 20 geometries per shard. Change encoding before either source arrives. Test inverse square roots of the two edge lengths with common or asymmetric gains, binary gains and two quantizations of the shear multipliers. The latter still use the real ratio of the two encoding gains. Compare after decoding.
* **Stagger** uses 16 geometries per shard. A two- or four-bit moving counter costs the same number of amplitude bits. Decrement it before a reverse step. Compare a free four-bit phase and one or two eight-bit marks per crossing as separately costed controls. Replay the same marks across the three preparations.
* **Halves** uses 20 geometries per shard. Replace the two outside rounded kicks by $[z]$ and $[2z]-[z]$, evaluated on the respective donors. Only an unchanged donor guarantees the combined increment $[2z]$. Reverse the assignment on rewind. Test both orders, alternating diagonal order and changed units.
* **Turn** uses 16 fresh geometries per shard. Transpose the grid, exchange $(R,L)$ for $(L,-R)$ and undo the transformation before comparing both outputs. This tests a channel convention for the flux equations. It does not exchange the scalar boundary conditions of a real apparatus. Compare a fixed order with orders chosen by the local spacings. Equal lengths retain the tie choice. Check the matched diagonal separately.
* **Frames** uses eight fresh geometries per shard. Set $u'=hu$, $v'=v/h$ for $h=1,2,1/2,4/3,3/4$. Both incident flux amplitudes acquire the same factor $1/\sqrt h$. Cancel known geometric factors algebraically before rounding and read in the original observer’s units. A fixed grid for amplitudes, a transformed marked unit and gains built from each edge are different assumptions. A gain proportional to $1/\sqrt{\Delta v'}$ on R and $\sqrt{\Delta u'}$ on L cancels the factor on both. Some trials also need the total count of intervals. Comparing $\Delta u'$ with $\Delta v'$ can flip the order. Ratios to the previous spacing along each axis cancel the boost, using extra geometry and a first-edge ratio of one. This is passive covariance on a marked mesh. Keep the [active laboratory test](beam.md) distinct.

All have eight shards per setup. Field rows use axes rule, precision, wave parameter. The first four share seeds for overlapping draws. For forward error take the largest squared discrepancy over preparations relative to each unrounded incident squared norm, then average over meshes. Use the final 1/16 of an edge for a signed mean, its square and the mean of squares. Turn and frames read both edges. Their forward, flux magnitude and superposition checks include the worst transformed preparation or orientation as implemented, while signed baseline readings remain separate.

## Transferring one rule to clocks and detectors

**Caesium.** [Protocol and data](../../../../foundations/local_dynamics/motion_phase/protocol.md) fix the Karski loss at 0.077 from 1D. Compare 1E, 42 spin readings, the 13-bin 4B inverse including $0.421319\pm0.027597$ at the centre, the randomized 1G control and both width series. Keep the six Robens correlations and reported angle perturbations on their own apparatus. The clock and walk use four real words per complex two-component site. They read full stored amplitudes, including the low bits hidden from the shear donor. Compare an ideal pulse with 1, 8, 64 or 256 subdivisions of the finite update at each precision.

Two noisy ensembles use random signs or quarter turns. Their unrounded density-matrix evolution agrees after averaging. Six shards each use four common phase origins and 16 matched noise histories per origin. Add the paired finite-minus-unrounded difference to the analytic reference for linear probabilities. Retain the raw means, negative estimates, normalization, phase spread within each quartet and simulation errors. With no noise the spread across phase groups is a numerical sensitivity. Compute widths from the positive raw distribution and retain its total. A Monte Carlo error is distinct from an experimental error bar.

**Clock and fall.** [The clock study](clockfall.py) uses the same updates, two close rest phases separated by $1/256$ and a prescribed field. Set $W(a)$ to $a$, $\tan a$ or $2a-\tan a$ and apply the gate $a+W(a)\Phi$. Record the phase of the final upper-conjugate times lower overlap relative to its initial value, over one quarter of a ring of 512 or 1,024 sites. Compare the unrounded beat with the exact gap of $\arccos(\cos a\cos k)$, the moving rate at both signs of momentum with the relativistic factor at the achieved speed, and the lift with the symmetric work difference. At each of nine phase origins also launch a compact packet down opposite gradients and on a flat field. Compare first impulse against $W/a$ in normalized units. The long-wave centroid expectation $W/\tan a$ is approximate. Use the unrounded packet for the numerical error. Check invalid overlaps, wraps, contrast and the zero-field drift before interpreting a zero response. The potential is imposed. These large phases and gradients are numerical probes.

**Material fall.** [Measured inputs and calibration](../../README.md) supply signed differences in baryons and charge per atomic mass unit for MICROSCOPE, Seattle and Rb-85 minus Rb-87. [The study](constituents.py) replaces a whole-atom carrier by neutrons and either separate proton and electron carriers or a joined pair. For each constituent use the [same kinetic inversion](measurements.md) at one cycle. For work $W=a+\lambda(x-a)$ its acceleration anomaly is $(1-\lambda)(a/x-1)$. The signed binding mass is measured mass less summed bare mass. Assign it the response of the metric, an electron, one atomic mass unit or a neutron. These assignments are hypotheses.

Subtract the binding anomaly from each bare anomaly before weighting by bare mass in atomic units. The neutron contribution multiplies the baryon contrast. The charged contribution less the neutron contribution multiplies the proton contrast. Keep the nominal difference and bound the unknown mean acceleration denominator assuming $0\le Z/\mu\le B/\mu\le1.1$. Keep the alternative Be–Ti tabulation separate. Use the original 1.96-error criterion per observation, with no joint confidence claim. Scan the dimensionless cycle from zero to 0.004 with 145 positive grid points, refining bracketed crossings. Unseen narrow crossings remain possible. A cap means the scan ended. At the upper edge allowed by both ground readings report the flight forecast. At the edge from both bulk readings report the isotope forecast. These are retrospective boundary tests. Check the zero-cycle and inertia controls and the independent whole-atom results before drawing conclusions.
