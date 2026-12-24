# Evidence for the first consolidation round

22 December 2026 UTC · [Conclusions](README.md) · [Derivation](derivation.md) · [All hosts, revision and parameters](nodes.csv) · [Pinned inputs](parents.json) · [Completed audit receipts](receipts.json)

The [shared study](https://scheduler.invalid/?study=4f9cb2b32e714f6fb104820fb46d61d0#studies) completed 325 jobs including the automatic reduction. Brain ran 289, D1 ran 19 and D2 ran 17. The source revision was `69c528f632525eac4b8f85f107d0d5e0f97c4e2b`. Collect the existing jobs before any replay. All numerical work, including tests and reductions, runs on the shared scheduler.

| Job | Purpose |
|---|---|
| `974b0918e7d54662bba1eb73b07ceabd` | Reconcile [the released table and the two complete archived registers](ledger.py) at df0d9b33 |
| `6a95ba1d6efc4518b42b3131da2fc71d` | Four regression tests and an end-to-end stellar solve at 443968c7 |
| `762cab5a4c674607889c7bc3d1839845` | [Matched sectors](compare.py) from all 324 workers |
| `4a20da0645dc47438d06317df341db84` | [Final comparison](review.py) across the registry, both stellar studies, the phase rule, node growth, the 900 calibration tests and original controls at 2b8590e4 |

```sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client studies 4f9cb2b32e714f6fb104820fb46d61d0 --json
python3 -S -m rip_queue.client fetch 974b0918e7d54662bba1eb73b07ceabd
python3 -S -m rip_queue.client fetch 6a95ba1d6efc4518b42b3131da2fc71d
python3 -S -m rip_queue.client fetch 762cab5a4c674607889c7bc3d1839845
python3 -S -m rip_queue.client fetch 4a20da0645dc47438d06317df341db84
```

[Ledger](ledger.json) and [summary](results.json) are the returned ledger and comparison payloads. [Profiles](profiles.json) contains the summary, all fine profiles with the radial disagreements, original controls and worker hashes. Fetch the complete score above for every off-centre pair and descending branch. All nine settings of the response between −1 and 1.5 have complete outputs. The two compressed register inputs preserve the original bytes and are checked against the campaign and publication hashes. The 260-case simulator checks and both earlier priority replays were reused. This round adds an experimental branch outside the simulator. No registered law or pass was replaced.

## Numerical controls

[Equilibrium code](balance.py) and [tests](test_balance.py) use the [unchanged equation of state](../../gravity/compact_binary/strong_fall/support/elastic/matter.py). The archived TOV mass solutions supply starting guesses, and the original one-stage and TOV profiles provide controls. [Seeds and reference values](anchors.json) are checked against `59a5c80332604e1c94256c616ec62165` in the final comparison. The earlier free and 0.25-strength sequences had no target mass branch. Their negative heavy-mass margins are retained. The other neutron sequences use strengths 1, 2, 4, 8 and 16. The rep1 descending branch is recorded but does not pass the increasing-mass screen. There is no global branch search or stability proof.

For each of three target masses per material solve simultaneously for central enthalpy and the surface clock. Recheck the neighbouring mass slope after restoring the vacuum boundary. Start with central mean one, integrate to zero pressure and rescale to unit mean at infinity. Work is invariant under that rescaling, but active charge gains a factor of the unnormalized asymptotic mean. Keep the exterior gradient work. Integrate with radius and with the square root of the normalized enthalpy deficit. The methods share the local source and differ in coordinate, resolution and centre start. The earlier areal TOV calculation gives an additional check at κ = 1.

Pair all three pulsar masses with all three companion masses under exactly the same response. Check whether each signed interval lies inside the three published magnitude bounds. The estimated numerical span uses the difference of the two inertias and the energy identities, and is distinct from observation uncertainty. It is not a rigorous global error enclosure. The largest relative mismatch with the earlier TOV controls was 3.71 × 10⁻¹¹. The two coordinate implementations returned no unresolved branches. The cold companion discrepancy is retained before assessing joint success. Intermediate response settings have no newly assessed heavy-star witness or image calibration.

For the phase calculation the group speed, derivative with respect to mass and action along the same ray are compared at 105 settings per response, using the assumed continuum dispersion. The checks are identities conditional on this dispersion. S2 and the nominal image comparisons are inherited for the two analytically identical exteriors. No fresh ray or orbital fits were performed. The use of a vacuum exterior down to a critical orbit for a compact dark body remains conditional. An ordinary star need not have an accessible photon orbit.

## Failed checks preserved

* `bbbd563507304fa38c7290a1280ce3c9` used the publication excerpt, which omits successful component rows. The new job checks the complete original byte streams against the two saved hashes.
* `40403663744e46568fcf8bccfb4d2623` failed at the centre of the enthalpy integration. The square-root coordinate removes the singular start.
* `75a3b2b011e248dca8d58ef7db7dc681` correctly failed on a work-to-charge mismatch of 0.000685 despite agreement in mass and radius. This found the normalization error discussed above. The tests and tolerances stayed fixed.

## Which successes must a common model reproduce?

The twelve replacement links in [the ledger](ledger.json) name old and new cases. A new model must produce the experimental outcomes with the same control inputs. It does not have to reproduce the obsolete mechanisms. These are the minimum transfer checks to keep.

| Cases using a successor | Extra physics to carry across experiments |
|---|---|
| Mercury linear clock, lunar scalar inertia, lunar rigid rotation | One state for motion, binding and the radio path. Keep the 220 held ranges, station drift checks, lunar echoes and two-site orientation. |
| J0337 reciprocal fall | Include material and field inertia with the same exterior. The new static identity is a conditional candidate. Keep the companion calibration. |
| J1738 scalar radiation, J0348 spectral scalar decay, J0651 scalar eclipse | Derive the directional response to a moving source at the static strength. Carry the independent optical mass and velocity inputs and the same radiation law. |
| B1913 and J1757 calibrated delays | One prescription for finite crossing and recoil, with each orbit and distance determined independently. |
| J0651 material delay, J0651 frozen survey delay, J1539 material surface gravity | Apply the same stellar response to eclipse timing, spectra and acceleration. Keep both J0651 apertures, the Brown mass test, and the J1539 source constraints. |

The old Sgr A* shadow and the Brown calibration remain explicitly open in the 261-case ledger. The [Delft results](../../foundations/local_dynamics/entanglement/transfer/cost/local/verified.json) and the graph controls are cross-domain checks of assumptions. They add no GR/SR successes.
