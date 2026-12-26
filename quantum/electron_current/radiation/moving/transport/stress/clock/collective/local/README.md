# Loading a shell and comparing two clocks

[Mechanical derivation and launch](mechanics.md) · [Detector and joint results](comparison.md) · [Run ledger and reproduction](runs.md)

One finite pulse operates a shell with local elastic links. The field acts on two copies of a bound clock, one at radius 2 and one at 30. The same detector works for three receiving materials. The remaining discrepancy between clock rate and mean energy depends strongly on which physical fields the source can excite.

The [prospective tests](protocol.md) start from [the breathing shell](../cavity/README.md). Two subsequent plans address [one spring setting](uniform.md) and [one transferred actuator](transfer.md). The [dependency record](../../../../../../../../../simulator/lab/specs/assumptions.v11.json) lists new physical inputs. These are mathematical tests of a model with a prescribed scale field. The bare neutral interaction still fails.

| Check | Finding |
|---|---|
| [Local support](springs.json) | With calibrated springs the common exterior wave can vanish while an interior clock responds. |
| [Finite preparation](loads.json) | A pulse confined to the middle half of the layer loads over 99.9994% of the energy into the intended mode after sixteen cycles. There is a transient outside. |
| [One pinning rate](retuned.json) | Allowing a small variation of displacement permits a single rate per specimen. [The first elimination](adaptive.json) failed the full equations. |
| [Interference of copies](parity.json) | Comparing the two complete pairs isolates the diagonal rate difference. Partial mixing can change the sign. |
| [One launcher](together.json) | With all components present the splitting and mean shifts differ. The common component alone passes the equality test. [The first comparison](first-transfer.json) failed its common control. |

## What changed when the clock became a source?

Take the equal-mass receiver at times 0 to 2 after release. For the unrestricted local field, changing only the emitting level changes the normalized clock difference from +3984.13 to −4042.74. The corresponding mean shifts stay near +1.57. Requiring both levels to share the two neutral variations reduces the clock readings to +1.54452 and +1.54516. It leaves a smaller difference from the mean. This comparison uses each signed reading separately.

The second copy also provides a test of what changed inside the clock. In the ideal comparison a nominally dark count is sensitive to differential excitation even when the measured phase agrees exactly with the gap response. Matching the two paths and suppressing backgrounds at the required level remain open. See [the probability identities and costs](comparison.md).

The source remains supported, the probes sample spatially uniform fields over their internal motion and their feedback is omitted. The calculation estimates the energy to unbind the receivers. It leaves the transport and full detector work open. No measured case changes.
