# Loading a shell and comparing two clocks

One finite pulse operates a shell with local elastic links. The field acts on two copies of a bound clock, one at radius 2 and one at 30. The same detector works for three receiving materials. The remaining discrepancy between clock rate and mean energy depends strongly on which physical fields the source can excite.

The [prospective tests](protocol.md) start from [the breathing shell](../cavity/README.md). Two subsequent plans address [one spring setting](uniform.md) and [one transferred actuator](transfer.md). The [dependency record](../../../../../../../../../simulator/lab/specs/assumptions.v11.json) lists new physical inputs. These are mathematical tests of a model with a prescribed scale field. The bare neutral interaction still fails.

| Check | Finding |
|---|---|
| [Local support](springs.json) | With calibrated springs the common exterior wave can vanish while an interior clock responds. |
| [Finite preparation](loads.json) | A pulse confined to the middle half of the layer loads over 99.9994% of the energy into the intended mode after sixteen cycles. There is a transient outside. |
| [One pinning rate](retuned.json) | Allowing a small variation of displacement permits a single rate per specimen. [The first elimination](adaptive.json) failed the full equations. |
| [Interference of copies](parity.json) | Comparing the two complete pairs isolates the diagonal rate difference. Partial mixing can change the sign. |
| [One launcher](together.json) | With all components present the splitting and mean shifts differ. The common component alone passes the equality test. [The first comparison](first-transfer.json) failed its common control. |

Only the emitted wave, the bound-state perturbation and the detector populations are calculated. The source remains supported, the probes sample spatially uniform fields over their internal motion and their feedback is omitted. No measured case changes.
