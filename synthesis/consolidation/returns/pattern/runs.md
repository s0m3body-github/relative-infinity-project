# Recurring matter and an external clock

22 December 2026 · [Results and assumptions](README.md) · [Derivation](derivation.md) · [Scheduler](../../../../ansible/README.md#queue-a-whole-study)

All seven studies use the shared scheduler. [First manifest](jobs.json) and [second manifest](followup.json) pin the complete input job sets and full revisions. [Completed assignments](nodes.csv) and [follow-up snapshot](more-nodes.csv) distinguish completed work from queued jobs. Refresh the snapshot from the scheduler on collection. The CPU times are scheduler records. [Original checks](checks.json) and [additional checks](more-checks.json) include unsuccessful pilots.

| Study with recurring- prefix | Study ID | Revision | Jobs including comparison |
|---|---|---|---:|
| motion | 43af4ddad23846c59d8992ad39378aed | 9f18d2916eebcd0bf3d4d498880652db5392660b | 460 |
| fall | d22e4a61bba34f82871c56fc061f6b29 | a7bcc3d3eee642ffdce9487ac2e522946d085cb2 | 325 |
| collision | 7a6912fe9a2c426780b2e70dfb07a6b6 | 900a2fb072b0d0b5d1de3cae4546661e140aa18c | 253 |
| release | 8c96fa48b0f6404c8de62cd35164cfe8 | a708c5fc83e18b59a278efa83ea72372b5d40d3f | 163 |
| probe | 87b2e0fe669d4ecaa78cabc147ededc6 | bcd8e19b78f24d640eba0d5883850cbe4be74ef8 | 163 |
| emission | c804add7cc3e4e6eaaabe2e1db20b8b3 | abb6e44f63b43e2dcfa63bcb8478ebd2ef738d52 | 289 |
| formation | 624d7ad47d7d47f7891d506f4778823a | ac0b077e68a4ce60dbf7a06dabcdf666072754d7 | 241 |

The [first comparison](review.json) is run `1719350e673d41429458aae331edc541` at `81c289d4b692bb56421a95c0b9f68782a9675adc` on Brain. It checked the five scores, 17 pilot tests, the earlier signed −0.96 routing example and the original shear comparison, including the two J0614 sensitivity flags. Empty numerical issue lists do not imply that every trial was a clean scattering event or a successful prediction. No change to either calibration register. [Follow-up comparison](followup.py) `ca6abc055a594ddbaa59be49f04265f7` at `dd8575aae07120924fdfd95ba0dc64e7f4816199` depends on that review, both new scores and both passed checks.

## Implementation and limits

The wave update alternates half phase, half reversal, a single cell of transport in each direction and the reverse sequence of local operations. The time step equals the grid spacing. Finite periodic boundaries are remote and the edge norm is recorded. Energy and momentum use sixth-order spatial differences. Mesh changes are empirical diagnostics. A measured phase and the conserved amount need not follow the energy centroid. Reversing all amplitudes by conjugation and direction exchange is a numerical control. A phase kick changes momentum by kQ and energy by k times the integrated current. The trip uses impulses +P, −2P, +P with 28 units of coasting after each. The drive is imposed across the grid. The negative exterior spectrum is a windowed linear diagnostic.

The first release pilot found a missing spatial factor in the momentum formula and energy error 0.000105 at spacing 1/24. The revised test fixes the factor and requires over threefold improvement and error below 0.0001 at 1/48. The first probe check missed its 0.003 threshold by comparing a coarse carrier to a continuum reference. The corrected test uses the same zero-backreaction subtraction as the score. Both raw readings stay in the grid. The first Gaussian pilot had energy error 0.000549 at 1/16. The 1/32 pilot passed the original 0.0005 cut and the additional convergence check.

## Two follow-up questions

The [emission comparison](emission.json) finished on D1. [Twelve returned formation records](gaussian.json) cover both smooth widths at Q = 2.4, both matched linear controls and three meshes for each. The [complete formation study](formation.json) and its [joint review](second.json) verified the 530 jobs and seven tests. Thirteen settings met the late screen, twelve also passed the additional early screen. The follow-up station record now includes all completed jobs.

1. [Emission](emission.py) couples each travelling component to a separate freely travelling channel in the same direction. A reciprocal local linear rotation of strength k retains the energy of the link. At k=0 the scaled field is a linear response, with zero physical emission. At k=0.001, 0.004 and 0.016 the channels act back on the source. Two pairs of stationary monitors at ±84 and ±92 fit local phase slopes over arrival time minus distance from 22 to 56. This uses a common calibrated time unit, no supplied speed and no centre trajectory. For steady coasting with unit-speed signals, two slopes A and B imply speed (A−B)/(A+B), centre rate 2AB/(A+B) and geometric mean √(AB). The measured source samples cover 22 to 56. For variable motion these are different emission windows, so the [score](emission_score.py) retains phase curvature and the sudden-push control. A reference phase is assumed available. The project still needs a material model for that comparison.
2. [Formation](formation.py) launches plain Gaussians of both relative signs and pairs incident towards or away from each other. No solitary profile enters the launch. The unforced linear equation rescales with amplitude so it runs at one normalization. The other cases use three norms, three interaction weights and two widths. Compare time windows 64–112 and 144–192. Infer the stationary parameter from the amount in [−12,12] alone using the analytic finite integral 8φ(12), then compare the phase, overlap and signed conversion independently. The [screen](formation_score.py) fixes the numerical and localization cuts. The final review also asks whether both windows have high overlap, a steady phase and the correct return signs. This tests a stationary core at the origin over a finite duration. It can miss moving remnants. A positive result could reflect solitary content already present in generic data. The two studies do not yet read an independently formed clock.

## Collection

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies c804add7cc3e4e6eaaabe2e1db20b8b3 --json
python3 -S -m rip_queue.client studies 624d7ad47d7d47f7891d506f4778823a --json
python3 -S -m rip_queue.client status ca6abc055a594ddbaa59be49f04265f7
# Fetch each completed result. The first two contain summary.json and the last comparison.json.
python3 -S -m rip_queue.client fetch 89b38419850b48cbbc9a704d8a2f190d
python3 -S -m rip_queue.client fetch 94f9f25b350e4397b7e2d751b44ca44f
python3 -S -m rip_queue.client fetch ca6abc055a594ddbaa59be49f04265f7
```

For a single earlier comparison use the score ID from the relevant manifest. The client stores verified packets under build/brain-compute/results. Use paired study names and revisions from the table for any new scheduler replay. Recreate manifests with new parent IDs before a fresh joint review. Reuse unchanged controls.

## Equal-energy comparison

[Frequency audit](frequency.json) `56a6f2843bd24bbd92c87f5b666d5786` at `8c913e8cd8ab6d12fb014707dc68bace9ec23392` passed three checks and verified both parent scores. [Interpretation and supplied results](frequency.md). The [identity pilot](identity-checks.json) passed three checks. Shared study `recurring-identity` `c5043696b32442fbaaa89933939b8751` at `2624a7df9759d40d5705c7de89bd302093293749` runs 351 cases and a reduction. [Manifest](identity-jobs.json) · [Assignment snapshot](identity-nodes.csv). The [scheduled review](identity_review.py) `24316f1019ff4d18976c574f6db0f42b` at `32d3fc9fbfc905933d5863ac17b76d49952f103e` verifies the earlier formation replays and retains all settings.

Use the signed 2.8 minus 1.4 comparison, the intervening widths and both unadjusted broad controls. Check the norm, momentum and energy before interpreting the 12 and 24 unit apertures. The late local samples cover 288–336. Receiver distances are 48 and 64, with matching time offsets. Retain the zero-coupling response, weak and strong physical emissions, linear controls, all three spacings, and any failed coherence or conservation tests. A small difference within the mesh or time sensitivity does not establish identity.

```sh
python3 -S -m rip_queue.client studies c5043696b32442fbaaa89933939b8751 --json
python3 -S -m rip_queue.client status 24316f1019ff4d18976c574f6db0f42b
python3 -S -m rip_queue.client fetch 3a63b6fe247b4617bb23c4457f372929
python3 -S -m rip_queue.client fetch 24316f1019ff4d18976c574f6db0f42b
```
