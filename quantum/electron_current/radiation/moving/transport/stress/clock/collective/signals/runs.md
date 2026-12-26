# Evidence for the switched clock and planar wave

[Overview](README.md) · [Material response](levels.md) · [Source and detector](receiver.md) · [Actuator comparison](operation.md) · [Directional transport](radiation.md)

Martin Hajduch posed the research problem. OpenAI Codex prepared the variations, derivations, code and analysis. All numerical trials, tests and reductions ran through the shared scheduler on Brain, D1 and D2. These are mathematical checks with specified preparations. They add no measured case, withheld experimental transfer or verified removal of an independent law.

| Study | Runtime revision | Study ID | Reduction | Jobs |
|---|---|---|---|---:|
| [scale-odd](response.json) | `c407adcc5dc23b6560802284b58de7db42a82a1e` | `fe48f4728e3b4dae81ccd3ef07cca553` | `b9291d40865045d7930d4258618a13ee` | 51 |
| [scale-plane first](plane-first.json) | `934afae81136625cf3e2420bc2a6044aec7a3a59` | `ab9ebb566ce9434285636a55ce662527` | `09060acdabe9427a8a7beecccb22ad39` | 63 |
| [scale-plane](plane.json) | `500df0aec821d79394d140c4240cdb6f238cd963` | `e42f0cb220984b768b2332697ca7445d` | `18e2711422d94460899d7a480f3325ff` | 63 |
| [scale-arrival](arrivals.json) | `6ca351fd6d0c84e0ee326b605e09c04682ef55d1` | `1c3d80c777bf4ebeb5839a4580ac4c57` | `e29c388954dc44e49a2c64b26fa37f60` | 76 |
| [scale-wait](delays.json) | `ed1f0ffcb6371f6a809b2e4613c358e0344a276b` | `352ab6ffa91d4f36803cc94f28db40d7` | `ba447cfedbbc455e9aac74192a5dac4f` | 27 |
| [architecture-review](../../../../../../../../../simulator/lab/signals-review.json) | `0fc8a8c3f43076cd9f9fc747d92984a85666f0c4` | `eb3cf810b16940dfae765ca95fb7134a` | `19ee7ac6a17747fab4a7138cd5889d5f` | 11 |
| [scale-smooth](smooth.json) | `4e9aee381ad2d978a2834b259380ed1b3a16a49b` | `e44dad7ad50d4b0d8c82cfa852712ebb` | `8f5785741fe3462888d320cb20a490bc` | 27 |
| [scale-tail first](https://github.com/s0m3body-github/relative-infinity-project/tree/b156ce461e573efdbc7f66727f72a1d621106c13/quantum/electron_current/radiation/moving/transport/stress/clock/collective/signals) | `5b300af59782a176ce7d6e5c83b90475a52ed33f` | `940d580b0183419eb80f915f595ff083` | `cf6e2ce8e8f94e0487c8c5fb3b7b14ca` | 23 |
| [scale-tail](tails.json) | `248709054071ecb4ccbd95446c3f0181216f6b1e` | `c1ce1f5e756b4c818d91579a109db296` | `ec249447371c45e8a8252d1c70f535a6` | 23 |

## Order of the tests

1. The earlier [static cases](../runs.md) were known. The [first plan](protocol.md) and [push record](forecast-push.json) preceded the vertex, planar and arrival studies. The numerical source and optical controls remain in the parent archive.
2. The first planar detector failed. The [issued sources](https://github.com/s0m3body-github/relative-infinity-project/tree/26cbaa3fea04db900c3bc9fd366dc60e891aff32/quantum/electron_current/radiation/moving/transport/stress/clock/collective/signals) reproduce that attempt. The [correction](flux.md) was [recorded](flux-push.json) before the repeated calculation. The active regression checks the original readings and the signed energy correction.
3. Two apparent passes with an inconclusive bound motivated the [extra waits](wait.md), [recorded](wait-push.json) before evaluating the grid. The [first study](arrivals.json) includes a binary detector. The [second](delays.json) uses the spectral solution and checks the chosen extremes by repeating the time integral. The selected times are exploratory.
4. The [architecture review](../../../../../../../../../simulator/lab/signals-review.json) covered these four active contracts and their predecessors, 33 experiments in total, 203 assumption definitions, 1,068 simulator tests and 119 study tests. The ideal and stage-survival preparations each recovered all 261 case digests, the complete report digest and 9,284 observations. Both kept 132 joint passes, 83 joint gaps, 33 reference-only passes and 13 model-only passes. The measurement and parity jobs preserve their scientific gaps. The reference register still has 52 open targets.
5. The [smooth switch](switch.md) and [receipt](switch-push.json) came after that review. The [bandwidth control](tail.md) and [receipt](tail-push.json) followed the short-rise numerical discrepancy. These supplementary jobs use unchanged material and readout code. They have separate scheduler tests and reductions. Keep the two cutoff records and the fast physical failure. Neither supplement is part of the preceding architecture review.

The first wider-band attempt failed before reduction. For rise 128 the comparison tried to read a nonexistent cutoff-64 record from an archive containing 16 and 32. Four jobs failed and the new regression caught the same error. Its listed reduction ID was blocked. The [issued revision](https://github.com/s0m3body-github/relative-infinity-project/tree/b156ce461e573efdbc7f66727f72a1d621106c13/quantum/electron_current/radiation/moving/transport/stress/clock/collective/signals) also contains the original source for the smooth switch archive. The repeat compares every higher cutoff with 32 and keeps the original 16-to-16 and 32-to-32 controls. No propagation, detector or criterion changed.

## Reproduction

From the repository root the portable adapter checks the first four contracts from the archived coefficients, both directional fluxes, binary probabilities and delay series. It does not repeat the quadrature or propagation.

~~~sh
python3 -S -m simulator.lab verify scale-odd.v1 scale-plane.v1 scale-arrival.v1 scale-wait.v1
~~~

For fresh calculations on the project scheduler inspect the existing studies first. Runtime revisions in the table identify the original environments for each study. A reduction checks that each input matches the requested parameters and source hashes. The public selection carries the scientific source, study definitions, recipes and evidence.

~~~sh
python3 -S -m rip_queue.client studies
python3 -S -m rip_queue.client start scale-odd --revision c407adcc5dc23b6560802284b58de7db42a82a1e
python3 -S -m rip_queue.client start scale-plane --revision 934afae81136625cf3e2420bc2a6044aec7a3a59
python3 -S -m rip_queue.client start scale-plane --revision 500df0aec821d79394d140c4240cdb6f238cd963
python3 -S -m rip_queue.client start scale-arrival --revision 6ca351fd6d0c84e0ee326b605e09c04682ef55d1
python3 -S -m rip_queue.client start scale-wait --revision ed1f0ffcb6371f6a809b2e4613c358e0344a276b
python3 -S -m rip_queue.client start architecture-review --revision 0fc8a8c3f43076cd9f9fc747d92984a85666f0c4
python3 -S -m rip_queue.client start scale-smooth --revision 4e9aee381ad2d978a2834b259380ed1b3a16a49b
python3 -S -m rip_queue.client start scale-tail --revision 5b300af59782a176ce7d6e5c83b90475a52ed33f
python3 -S -m rip_queue.client start scale-tail --revision 248709054071ecb4ccbd95446c3f0181216f6b1e
~~~
