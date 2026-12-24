# Which launch and detector assumptions can the data support?

23 December 2026 · [Jobs, collection and failed fixtures](flight-runs.md) · [Earlier held-out phase](README.md) · [Original protocol](../protocol.md)

**A longer period of braking changes the time to the top of the flight as well as the cloud separation.** Once both effects are included, making the +8.95 cm upper phase smaller brings a second height into conflict. The independent single-fountain data also reject the tested camera models with the measured atom-loss rate. Keep the 2022 phase discrepancy open.

## An independent clock from six input heights

[Launch hypotheses](launch.md) · [First scan](launch_results.json) · [Time and label precision](tolerance.md) · [Interval and phase evidence](tolerance_results.json)

The [published preparation](https://www.science.org/doi/suppl/10.1126/science.abl7152/suppl_file/science.abl7152_sm.pdf#page=2) describes an optical lattice, two releases 0.82 ms apart, 380 ms of relative drift and 27 opposing pairs of braking kicks. In the [earlier instrument](https://purl.stanford.edu/sr449qv1699) each Bloch oscillation adds two photon momenta. Check whether integer changes in launch momentum can account for the [six distinct archived heights](https://doi.org/10.7910/DVN/O9IS7Y). None of the phases enters this step. The labels may themselves have come from calculated trajectories.

Under both a common release height and an 80g ramp, the preferred adjacent changes are **5, 6, 7, 3 and 3 two-recoil steps**. With the ramp, only this sequence out of 100,000 permits a common height origin and timing within 0.5 mm of all labels. At that tolerance the allowed time from the first lattice release to the upper apex near the zero label is 1.31443–1.31728 s. The least possible maximum label error is 0.428 mm at 1.31525 s. The 0.5 mm is a diagnostic tolerance. No independent label precision was supplied.

The [schematic timing](https://par.nsf.gov/servlets/purl/10340035N#page=1), if registered at the label nearest zero, needs at least 1.33128 s before allowing any time for braking. Even instantaneous braking needs 2.280 mm tolerance in the ramp model. The least-squares clock leaves a negative 15.04 ms budget for braking. These estimates cannot all be exact in the assumed launch model. The diagram does not identify a particular run.

For each launch history predict all nine triples from the original **recorded** heights. Keep the same nominal placement and propagated uncertainties, the six wide controls and the 22 comparisons the reference passes. A change to the requested label tolerance leaves the experimental error bars unchanged. At the height-only optimum, even choosing the best periods after inspecting the phases gives the following results for the ramp model.

| Allowed pulse periods | Best pair and later kick periods | Upper −11.14 cm | Upper +8.95 cm | Smallest label tolerance with all 22 on the grid |
|---|---:|---:|---:|---:|
| Include zero-duration controls | 750 and 0 µs | −2.038 | +2.036 | 2.134 mm |
| Both positive | 840 and 300 µs | −2.056 | +2.056 | 2.593 mm |
| One common positive period | 750 and 750 µs | −2.059 | +2.139 | 2.840 mm |

The signed errors use the original two-combined-error criterion. The last column also varies the time to the apex, so its successful periods may differ from the second column. The scan covers 216 pairs of periods with 250 and 125 µs time grids and explicit clock controls. The largest same-setting phase change between meshes was below 10⁻⁹ archive rad. The sampled minima are not continuous exclusions.

One instructive example uses 300 µs for both periods, a time of 1.33525 s and a 24.891 cm baseline at the splitter. The +8.95 cm upper prediction is +0.339081 archive rad, just inside the original +0.339096 endpoint. The second repeat alone is still +4.060 statistical errors away. Both +4.31 cm failures remain, including the within-run deflection subtraction. Using the approximate 2,200 recoils and 17 ms literally at the near-zero height also admits a conditional 300 µs example. Neither that anchor nor those pulse periods were recorded for the nine runs. Keep the [single-position test](../../../../../../../../foundations/five_dimensional_model/clock_and_fall/ring/timing/continuous.md) separate.

## A source-dependent magnetic contribution

[Bias hypotheses and harmonic bound](bias.md) · [First calculation](bias_results.json) · [Probe locations](probe.md) · [Original numerical flags](probe_results.json) · [Refinement](guardfield.md) · [Refined bounds](guardfield_results.json) · [Full orientation test](jointfield.md) · [Results](jointfield_results.json)

The [supplement](https://www.science.org/doi/suppl/10.1126/science.abl7152/suppl_file/science.abl7152_sm.pdf#page=10) uses a 0.1 mG slab for a magnetic sensitivity calculation. A separate fluxgate test found less than 1 mG at 1 cm. The [earlier isotope experiment](https://arxiv.org/pdf/2005.11624#page=4) operated with 41 mG. If a similar background was present during the tungsten runs, the change in quadratic Zeeman energy includes the product of the background and the source field. Its sign matters. The 41 mG value is an assumed transfer from another run.

* At the original 24 cm baseline, a positive 0.1 mG slab under the earlier vertical bias changes the upper +8.95 cm residual from +2.341 to +2.080. Reversing the field gives +2.602. With the literal launch drift and no braking time the positive slab gives +1.853 while keeping all 22 reference successes. A sharp slab is an artificial field shape.
* An arbitrary harmonic field bounded in magnitude by 0.1 mG in a 58 mm radius cylinder can contribute at most 1.998 mrad at this reading under the stated assumptions. The correction needed at 24 cm is at least 1.237 mrad in physical units. The general upper bound alone leaves room. A single probe cannot establish this cylindrical field cap.
* For **uniform magnetization of the finite tungsten sector**, test one hypothetical probe at a time with the original 24 cm trajectory and uniform vertical bias. Of 910 sampled locations, 896 already exclude the required correction at +8.95 cm for every orientation and amplitude satisfying the probe limit. The largest change on refinement fell below 10⁻⁹ rad. With a single magnetization for all 22 readings, the remaining 14 locations are excluded on both meshes, even without imposing a separate 3 mrad wide-phase limit. The location grid is finite. The ball calculation covers continuous magnetization vectors at each of those 14 positions, conditional on quadrature and arithmetic.

## What survives when the timing and field change together?

[Combined calculation](cobias.md) · [Initial results](cobias_results.json) · [Numerical audit](sensor_results.json) · [Shorter periods](finefield.md)

Use the time that minimizes the maximum label discrepancy for each launch law. For each of the 216 pairs of pulse periods allow one uniform magnetization to vary continuously under four separate restrictions. No period or magnetization is identified by the phases independently. These tests keep the original position, source mass, reported errors and within-run subtraction.

| Restriction on the hypothetical field | Settings retaining all 22 per launch law | Conditions on the periods |
|---|---:|---|
| At most 0.1 mG at the centre only | 4 | Braking pairs 800, 840, 880 or 920 µs, instantaneous later kicks |
| At most 0.1 mG at 19 axial points | 3 | Braking pairs 840, 880 or 920 µs, instantaneous later kicks |
| At most 1 mG at four hypothetical probes | 0 | All 216 excluded |
| Both the 19 axial and four probe limits | 0 | All 216 excluded |

For example, the ramp history with 880 µs braking pairs and coincident later kicks has a 25.407 cm splitter baseline. A selected magnetization keeps the maximum sampled axial field at 0.0974 mG. It predicts 1.04–1.51 mG at the four hypothetical probes and still misses both +4.31 cm readings. The experiment reports no such four-position survey. No positive later period on this first grid (300, 500 or 750 µs) gives a fit under any of the four restrictions.

All 432 initial refinement warnings concerned the combined monitors. The largest coefficient change for a normalized phase was below 3.0 × 10⁻⁸. For the monitor terms alone it was 0.0001862 against a threshold of 0.0001. Reusing the exact trajectory packets with independently refined angular integration reduced the maximum monitor change below 7.4 × 10⁻⁹. Every corresponding verdict agreed.

### What changes below 300 µs?

The [short-period calculation](short_kicks_results.json) finished all 378 inputs and the reduction. Each launch law has 189 settings, with braking pairs every 680–1,080 µs and later kicks every 20–250 µs. Both meshes agree on every decision. The largest normalized changes in the phase and refined monitor terms were below 8.4 × 10⁻⁹ and 7.4 × 10⁻⁹ respectively.

| Field restriction | Common release height, settings retaining the 22 | 80g ramp, settings retaining the 22 | Longest later spacing for release and ramp |
|---|---:|---:|---|
| Centre alone | 31 | 42 | 120 and 150 µs |
| 19 axial samples | 13 | 20 | 60 and 90 µs |
| Four hypothetical probes | 0 | 0 | None |
| Axis and four probes | 0 | 0 | None |

With the ramp, a 920 µs braking pair period and 90 µs later spacing, one fitted field reaches 0.09962 mG on the sampled axis. At the four hypothetical probes it predicts 1.08–1.59 mG. Keeping the original errors, the upper +8.95 cm pooled pull is +1.9997. The two individual statistical pulls are −1.037 and +4.060. The upper and subtracted +4.31 cm failures remain. These restrictions describe possible fields. The experiment did not supply the four probe readings.

The [pulse check](../../../../../status.json) uses the [earlier instrument's](../../selection/pulse.md) 60 µs Gaussian full pulse only as a sensitivity. At 60 and 90 µs spacing a pulse would have 6.25% and 0.195% of its peak amplitude at the next centre. These values do not determine optical transfer through overlapping pulses. No pulse envelopes for the nine later runs are available in these tables. The independent count, visibility and delay evidence below still applies to the earlier instrument.

## Which returning atoms reach the camera?

[Earlier experiment](https://www.nature.com/articles/nature16155) · [Digitized measurements](../../selection/count.md) · [Spatial propagation](packet.md) · [All comparisons](packet_results.json) · [Independent recheck](packet_check_results.json) · [Loss calculation](packet_check.py)

For the separate 1.04 s single fountain, propagate all coherent histories returning to either detected momentum. Transform the complex exit amplitudes to spatial images. Blur and integrate both images into each window **before** computing the fraction of detected atoms. The selected paths can remain nearly coherent while rejected returns land outside the windows.

| 90-recoil observation | Measured | Tested spatial predictions at the measured central loss length |
|---|---:|---:|
| Normalized atom count | 0.06632 ± 0.00998 | 0.14910–0.25529 |
| Visibility | 0.2850 ± 0.0400 | 0.99987–1.00000 |
| Coherence time | 5.876 ± 0.741 µs | 6.373–14.019 µs |

The endpoints can come from different settings. The printed reference gives 0.06255 for the count and 6.900 µs for the time. The scan includes 648 common optical and camera choices and three loss lengths. None retained the six reference successes together. The original comparison flagged a test fixture. The [audit](flight-runs.md#camera-fixture-and-loss-inversion) matched every input digest, verified unchanged propagation and passed all seven corrected tests.

Independently invert the exponential loss at each setting, keeping the matching two-recoil control. **Even the most permissive 90-recoil count requires a loss length ≤51.157 recoils.** The measured 75 ± 10 gives a two-error lower endpoint of 55. At 55 the smallest count is 0.09732. The maximum change in that count over all masks between meshes is below 0.000033. The limit persists if the reported 54 cm peak separation is interpreted as rounded to the nearest centimetre. Of the three spacings tested only 300 µs falls inside that window with 54.380 cm. The stitched image is a check on the earlier fountain only.

Allowing an uncalibrated loss length leaves 21 settings that also retain the two delay widths. Scalar attenuation cancels in the visibility of the two ports. A successful detector model still has to explain why the observed modulation is so small. The calculation assumes one incoming packet family, a common analyzer phase, two detected final momenta and rejection of scattered atoms. The actual spatial masks, phase history and pulse records remain unknown. No adjustment is transferred to the 2022 phase data.

## Decision and handoff

The [full registered replay](flight_regression.json) passed all 980 unit tests. Both preparations have 261 cases and 52 open entries. No registered law, uncertainty, calibration, parity credit or public release changed. These studies address the implementation of a measurement protocol and do not establish which gravitational mechanism is correct.

The [20–250 µs follow-up](flight-runs.md#sensor-verification-and-shorter-periods) gives conditional examples only. To decide whether one occurred, the useful independent records are the launch indices, elapsed times from release to splitting, pulse envelopes, source-on and source-off magnetic profiles and camera acceptance for each run. The available nine triples supply none of these. Keep the two +8.95 cm repeats separate in the diagnostic and pooled in the original comparison.
