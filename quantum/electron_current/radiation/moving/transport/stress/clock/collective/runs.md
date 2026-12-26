# Tests of collective scales, shared levels and motion

[Summary](README.md) · [Material calculation](scales.md) · [Directional calculation](motion.md) · [Full review](../../../../../../../../simulator/lab/collective-review.json)

## What was known

The earlier neutral force had the wrong sign. The [first plan](protocol.md) was [on main before the calculations](https://github.com/s0m3body-github/relative-infinity-project/commit/0ef32372c2f6c65193a069c10c01e2b9f6b2441b). The optical observations and the weak tensor interaction were known. The [shell check](sizes.md) followed the first graph failure and preceded testing two extended supports. The [doublet test](doublet.md) followed the unexpectedly large shell effect at 30 and preceded the four conversion settings with constrained variations. [Initial receipt](forecast-push.json) · [Support receipt](size-push.json) · [Doublet receipt](doublet-push.json)

Martin Hajduch posed the research problem. OpenAI Codex prepared these model variations, derivations, computations and review. All trials, numerical tests and dependent reductions ran through the shared scheduler on Brain, D1 and D2. The table includes the first control failure and the later checks. It lists runtime revisions. GitHub has the selected source and evidence.

| Study | Runtime revision | Study ID | Reduction | Jobs |
|---|---|---|---|---:|
| [internal-transfer](internal.json) | `01794009f848d52ecfe5842299a7170185633f3b` | `9a1b4ba8ead64aec9c272adb739bc0c5` | `528b3b63fc2646beb101e31dbc56aad5` | 63 |
| [scale-medium first](first.json) | `fa7579b899aa8aa8241c3d32cc8f8b14ee32b20d` | `f8ecb68d68654aabbd12a1dedc42e854` | `61456cefad8948c691146c6edbca024e` | 57 |
| [scale-medium with shells](medium.json) | `b1c89a3b2e162b5d3cd2f8f5281d5da243f15c9c` | `1a0ee46eb6504d9fb6ea1027542aca37` | `4d53e1af846646498733834ae8703205` | 57 |
| [scale-direction](directions.json) | `74e898207bd586b0e7ae8cfd0ad633f8a349f624` | `79648b1b15914ab1a9713151f0b5c7f1` | `c94a07b3c5ea4606b10b8153b8a2b12b` | 53 |
| [scale-doublet](doublets.json) | `ae65a9f8a5ade97a6bcb15468298dc7f99006ba7` | `0e9b308b2dd84f7e8cc147a7d4619afc` | `51dfd758367647ac9875f9ab4a86198a` | 51 |
| [architecture-review](../../../../../../../../simulator/lab/collective-review.json) | `5094afd0d92b4bf4ef4e1cc3a09bc19cf6ed44e4` | `03e991e62f52401297bc56f7923b0198` | `3caf3ba81b724ae6ba0998388d0538e9` | 11 |

## How to challenge the results

1. **Internal exchange.** Keep the original charged and neutral masses, the original split loops and a single rest calibration. In the [momentum calculation](internal.py) use the positive kernel divided by the square roots of the two free denominators. For the independent signed checks solve for the largest eigenvalue of $D^{-1/2}(wWw+SI)D^{-1/2}$ equal to one. In either case the same original pole equation follows by multiplying out the denominators. Two signed steps and fourth-order extrapolation give a maximum slope discrepancy below $1.10\times10^{-11}$. Changing from 192 to 384 nodes changed the three-species clock ratios by at most $1.22\times10^{-7}$. Remapping at 384 changed them by at most $8.18\times10^{-9}$. The moving discrepancy remains. These are numerical comparisons without interval bounds.
2. **Point control failure.** The [first graph test](first.json) expected two free directions after every cut. This was wrong for a single charged species. Both material kernels gave three. The first sources can be checked at [their issued public revision](https://github.com/s0m3body-github/relative-infinity-project/tree/91c865dd5bba479b7d4e2f1b356a03b9f28c343d/quantum/electron_current/radiation/moving/transport/stress/clock/collective). The active test counts unpinned connected components separately from the eigenvalue calculation. Replaying all point energies and forces changed them by at most $8.44\times10^{-15}$. Keep the frozen bare response, the pin and unequal weights.
3. **Finite support.** The [shell experiment](medium.json) compares mode sums with two 48-point angular integrations. The largest absolute energy discrepancy is below $1.78\times10^{-15}$ in the scaled units. The force check differentiates the potential with two radial steps. The largest difference is below $3.20\times10^{-11}$. For each of the 24 source preparations across the two kernels and three catalogues, a separate signed pole solve checks the field at three separations. The maximum difference from the predicted derivative is below $8.13\times10^{-11}$. At separation 100 the largest absolute clock-ratio error in that check is below $1.60\times10^{-8}$.
4. **Motion.** The [directional check](directions.json) computes the scalar and signed alternatives from the same free four-momenta. All 48 combinations of frame and orientation include a failure of each scalar, of the cubic triad and of removing the current. The two existing optical reductions keep their original uncertainty. The invariant check multiplies the coefficient by both energies before comparing frames. This is a test of the exchange numerator only.
5. **Internal degeneracy.** The [doublet calculation](doublets.json) uses singular values of a restricted incidence matrix independently of the earlier graph diagonalization. In the unconstrained case the normalized force agrees with the parent record within $3.47\times10^{-11}$. For the common doublet the largest change of the maximum clock-ratio error after remapping is below $2.87\times10^{-10}$ at the two longer separations. At 30 the maximum discrepancy between the direct signed ratio and the analytic one is below $2.18\times10^{-8}$ at conversion 0.01. Differences smaller than this last check should not be read as well-resolved by both methods. In particular the comparison at 30 gives little practical leverage to distinguish sharing the mass alone from sharing both changes. The small-gap argument concerns the structure of the response.

## Review and reproduction

The [simulator replay](../../../../../../../../simulator/lab/collective-review.json) covered 29 contracts, 192 assumptions, 1,067 simulator tests and 107 study tests. For the fully shared doublet the portable calculation recovered a largest clock-ratio error below $10^{-6}$ across both material kernels, all charged catalogues, four conversion amplitudes and both integration grids at radius 8 and separation 30. The original 1% criterion is much looser. These are stationary level differences. No switched receiver or independent free-fall experiment was run for this new interaction.

Both fresh measurement preparations retained 9,284 observations across 261 cases and 52 open targets. Each had 132 joint passes, 83 joint gaps, 33 reference-only passes and 13 model-only passes. In each, 258 case digests matched the binding checkpoint exactly. The other three were Stanford narrow Bragg, three-cloud and tungsten-source phase. The complete ideal report beginning `d529d765` and stage-survival report beginning `dc2f1079` match the [earlier arithmetic variants](../../../../../../../../simulator/lab/arithmetic.md#whole-register-control). Neither the score nor the decision rules changed.

For public checks from the repository root, the portable adapter reconstructs the comparisons from recorded energies, forces, charges, signed steps, momenta and optical inputs. It does not repeat the quadratures or eigensolves.

~~~sh
python3 -S -m simulator.lab verify internal-transfer.v1 scale-medium.v1 scale-direction.v1 scale-doublet.v1
~~~

For fresh work on the project scheduler first inspect existing receipts. The commands below specify the original pins, including the first failed control. Preserve the controls when comparing new hypotheses.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client start internal-transfer --revision 01794009f848d52ecfe5842299a7170185633f3b
python3 -S -m rip_queue.client start scale-medium --revision fa7579b899aa8aa8241c3d32cc8f8b14ee32b20d
python3 -S -m rip_queue.client start scale-medium --revision b1c89a3b2e162b5d3cd2f8f5281d5da243f15c9c
python3 -S -m rip_queue.client start scale-direction --revision 74e898207bd586b0e7ae8cfd0ad633f8a349f624
python3 -S -m rip_queue.client start scale-doublet --revision ae65a9f8a5ade97a6bcb15468298dc7f99006ba7
python3 -S -m rip_queue.client start architecture-review --revision 5094afd0d92b4bf4ef4e1cc3a09bc19cf6ed44e4
~~~
