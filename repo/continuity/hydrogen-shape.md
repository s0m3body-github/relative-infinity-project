# Which part of the hydrogen collision sets the angular pattern?

Williams measured both the absolute amount of 2p excitation at 90° and the ratio of 2s to 2p excitation at 60°, at an incident energy of 54.4 eV. The published bands are 0.00300–0.00412 Bohr²/sr and 0.790–0.984 respectively. The printed reference gives 0.00409 and 0.893. The previous shared radial-difference interaction reproduced the original six measurements on four larger atoms and undershot these additional two. All tests below retain the original absolute scales, spin weights, angular detector through J = 112 and printed asymmetric bands. Only the returning waves in J = 0, 1 and 2 can change. [Previous results and source tables](satellite-hydrogen.md)

## What happens when one measurement is withheld?

Brain selected a common interaction using all eight readings on the 34- and 36-orbital targets. D1 omitted the absolute 90° reading. D2 omitted the 60° ratio. All three used the same six real-symmetric interaction families, coefficient limits of 2 or 8 Hartree and sixteen scrambled sequences per family and limit. Each machine tried 50,331,648 parameter sets before local refinement. The limits apply to individual coefficients. Each selection minimized the largest absolute residual in units of the applicable side of the printed band. A score of one is its boundary. The two target calculations share the same experimental readings. The published held values were known when the tests were designed. [Training and scoring code](../../rip_queue/shape_panel.py)

| Selection | Worst training residual | Absolute 90° 2p, 34 / 36 orbitals (Bohr²/sr) | 60° ratio, 34 / 36 orbitals |
| --- | ---: | --- | --- |
| Brain, eight readings | 1.7953 | 0.002638 / 0.002734 | 0.7166 / 0.7129 |
| D1, absolute 90° reading withheld | 1.7913 | 0.002639 / 0.002734 | 0.7149 / 0.7132 |
| D2, 60° ratio withheld | 0.99125 | 0.003005 / 0.003006 | 0.5147 / 0.4952 |

D2's eleven-coefficient interaction puts the seven training readings inside their bands on both targets. The small clearance at 90° makes the independent direct check particularly important. Its held 60° ratio is low on both targets. With fixed coefficients it retains all 28 reserved 50 eV controls and 26 of 38 Williams reference-passing readings on each target. At 16.5 eV it retains 23 of 30 on 34 orbitals and 24 on 36. Brain reproduced the fourteen training residuals before dispatching independent direct solves. Crediting a direct result requires the existing open-channel and detector tolerances of 10⁻⁷. The 100 eV training data and earlier direct six-reading solution remain available as separate comparisons. [Frozen D1 and D2 inputs](shape-satellite-nominations.json) · [D2 training replay](https://scheduler.invalid/api/runs/7365db650b384115a86711421c988ba4/evidence) · [34-orbital direct check](https://scheduler.invalid/api/runs/c0ea7ae9886b4d3d947d4c6986d50a42) · [36-orbital direct check](https://scheduler.invalid/api/runs/884bca8ae3a44ae1ae297c604608230a)

## Can the outgoing waves carry the eight readings?

Each target was allowed its own complex source strengths in the archived outgoing basis. The singlet J = 0 perturbation stayed zero. The test varied which of the other spin sectors and which of J = 0, 1 and 2 could respond. Each source component was bounded at four scaled units. One scaled unit gives a peak contribution equal to the peak unperturbed excitation amplitude before spin weighting. Four independent starting sequences with sixteen local fits each tested every retained combination. Every saved example was re-read through a second implementation of the detector. The separate real-symmetric consistency residual measures how closely each example can satisfy the underlying source equation. Free source values can violate the conditions of a physical interaction. [Source amplitudes, normalization and independent readout](../../rip_queue/shape_amplitudes.py)

| Target | Best worst residual on the eight readings | Best worst residual when all 38 reference-passing readings are included |
| --- | ---: | ---: |
| 12 orbitals | 0.676 | 1.688 |
| 34 orbitals | 0.746 | 2.107 |
| 36 orbitals | 0.712 | 1.705 |
| Angular extension | 0.680 | 2.214 |
| Radial extension | 0.768 | 2.100 |

All five targets admit the eight-reading pattern separately. On both 34 and 36 orbitals, triplet changes alone suffice when two partial-wave sectors are allowed together. The searches found no example that covers all 38 reference-passing readings. This is a finite search and the sampled minima supply no global exclusion. The angle pattern can be carried by the existing outgoing basis. The unresolved physical question is whether one reciprocal collision rule can generate the required amplitudes while retaining the other measured results. [Per-target witnesses and job IDs](hydrogen-shape-runs.json)

## Resonance tests submitted to the three machines

The real parts of the calculated collision Green matrices put candidate poles near 2 Hartree. The eigenvalues of their imaginary parts can be as small as a few parts in a million in the archived numerical convention. A uniform grid in all eleven coefficients gives sparse coverage near such narrow resonances. The new search draws signed inverse-interaction offsets logarithmically between 10⁻⁶ and 1 in inverse Hartree. It varies the orientation of the two-state matrices and concentrates the proposals in the P, P and D, or S, P and D partial waves. Calculations anchored on either target produce a single real symmetric matrix for use on both. The singlet S perturbation remains zero. Each proposal must satisfy the stated 2- or 8-Hartree coefficient limit. The totals below count proposals before that cut. [Search and fixed-parameter forecasts](../../rip_queue/shape_poles.py)

| Host | Calibration at 54.4 eV | Independent search shards | Proposed matrices |
| --- | --- | ---: | ---: |
| Brain | The 32 reference-passing readings outside 60° and 90°. Every observable at those two angles is withheld. | 192 | 402,653,184 |
| D1 | The eight focal readings on both training targets | 1,152 | 603,979,776 |
| D2 | The 38 reference-passing readings on both training targets | 1,152 | 603,979,776 |

All three nominate using training data alone and replay the selected interaction on all 27 archived detectors. Constant strengths and strengths proportional to incident speed are scored separately. The 40 eV forecasts have no measured data in the archive. Brain also queues independent direct solutions on the five 54.4 eV targets and the 34- and 36-orbital 50 and 100 eV controls. A fit picked after seeing the Williams data is a retrospective test. [Immutable submissions and satellite release digests](hydrogen-shape-runs.json) · [Live dashboard](https://scheduler.invalid/#hosts)

For satellite progress, run `bash ansible/satellite-hydrogen.sh pole-status brain-d1` or substitute `brain-d2`. After each machine writes its summary, use `pole-collect` and `pole-archive` with that host. The earlier completed releases use `shape-collect` and `amplitude-collect`. The release digest identifies the source and verified detector packets. All three searches checkpoint across restarts. [Satellite deployment and collection](../../ansible/satellite-hydrogen.sh)
