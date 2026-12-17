# Release notes

## 17 December 2026 · v2026.12.17

**One physical history, two kinds of observation.** This edition adds an [introduction to the hypothesis](repo/publication/basics.md), the [S2 orbit experiment](gravity/orbits/s2_redshift/README.md), a [conditional pulsar comparison](relativity/README.md) and a [research roadmap](repo/publication/README.md).

The [measurement register](simulator/measurement-results.md) advances from the [3 December baseline of 138 cases](https://github.com/s0m3body-github/relative-infinity-project/blob/6e74b99ac2a8da34b962898fad5fc4958aeb7148/simulator/measurement-results.md) to 261 cases dated 14 December. The new S2 and pulsar studies are separate follow-ups. A change to the register size does not measure progress toward experimental parity.

### What can I reproduce?

From the repository root with Python 3.12, each command below stands alone.

| Command | Starting point and scope |
| --- | --- |
| `python3 -S -m simulator.examples raised-clock` | Calculate both frequency shifts and compare them with the published measurement. |
| `python3 -S -m simulator.register` | Audit case identifiers and verdict totals in both preparations against the exported CSV and the ideal results table. |
| `python3 -S -m relativity.compare` | Compare the pulsar estimates with the published values and check the saved visit scores. The full arrival-time fit remains open. |
| `python3 -m gravity.orbits.s2_redshift.replay --all` | Refit S2 from the two published tables and score all ten comparisons using archived simulation errors. Requires NumPy and SciPy. |
| `python3 -m quantum.electron_current.collision_light.response.distorted_return.backward140` | Replay the fitted and withheld hydrogen predictions from archived detector amplitudes. Requires NumPy. |
| `python3 -m unittest discover -s simulator -t .` | Run the public simulator tests. |

When citing a result, include the [project edition](CITATION.cff), the study and its original measurement sources. The [Apache 2.0 license](LICENSE) covers original project material. Third-party observations retain their source terms.

### Earlier publications

The [dated notebook](repo/publication/README.md#research-notebook) preserves the hydrogen scoring plan, the subsequent results and the earlier clock study.
