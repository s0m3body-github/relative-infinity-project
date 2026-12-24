# One history, different instruments

**15 December 2026** · [Shared dashboard](https://scheduler.invalid/#studies) · [Reproduction and collection](#collection)

The test is whether one physical history with one parameter set predicts two different reserved records. Specify the common observation law and its instrument settings before consulting either target. Fit physical parameters once on separate data. Evaluate signed errors jointly, including shared uncertainties, and separately for each instrument. Run GR or SR on identical inputs. Retain the failed alternatives and the existing [reference-only priority cases](../../synthesis/counterexamples/README.md#first-priority-for-research). A shared success constrains the composition. Different underlying histories can still produce identical observations.

## Published observations

* [GW170817](../../foundations/local_dynamics/contact_clock/waves/one_donor.md#results-from-the-archived-event) supplies simultaneous recordings at different locations. From the [LIGO–Virgo release](https://dcc.ligo.org/LIGO-P1700349/public) estimate three complex incident amplitudes from Livingston only, conditional on polarization and [radio geometry](https://arxiv.org/pdf/1806.09693). Apply the same arm response with the measured geometry of Hanford and Virgo. All 53 packets verified. Both signs meet the joint threshold. The +1 branch fails Hanford alone. Virgo permits zero. The two theories share the leading tensor assumptions.
* [S2](../../gravity/orbits/s2_redshift/joint.md) supplies genuinely different observables in the [Do et al. release](https://authors.library.caltech.edu/records/sgk8r-c8d85). Forecast five sky positions and 19 spectroscopic velocities in 2018 from one early orbit. Fit a separate omitted-clock control to the same early data. Score 29 signed components jointly and both margins. Check the primary fit, then position correlations, the confused date and each change of astrometric frame. Require all fits in a scored branch to be resolved. The [primary evaluation](../../gravity/orbits/s2_redshift/joint.md#primary-result-before-the-alternative-calibrations) gives a joint tail of 0.5666 with the clock terms and 0.00781 when both are omitted after refitting. All 128 primary input packets verified. The 21,504 resampled orbit fits assess predictive uncertainty. The gravitational dynamics and leading clock terms are shared with GR.

These are retrospective separations of existing records. No measurement was dropped for disagreeing with a prediction. A stronger physical test would require a prediction where the two descriptions differ at measured precision and both reserved instruments constrain the answer.

## Simulated timing

The [multiple-distance study](../../foundations/five_dimensional_model/clock_and_fall/charged_pair/pulse/baselines.md) checks whether a physical speed can be distinguished from an instrument delay. It follows the [earlier one-distance ambiguity](../../foundations/five_dimensional_model/clock_and_fall/charged_pair/pulse/followup.md). Compare like physical parameters across 256³, 512³ and 768³. Keep the two reserved clocks separate. In particular inspect the delay gradient when an incorrect speed still gives small residuals. The 576 simulated fields supply no new empirical evidence.

## Collection

The scheduler owns all four studies and their reductions. Each row links to the live study and the final job. Reuse these submissions.

| Study and ID | Jobs | Pinned revision | Final job |
|---|---:|---|---|
| GW170817 [bb9dbc975035493cb1374ec2d4c9def2](https://scheduler.invalid/?study=bb9dbc975035493cb1374ec2d4c9def2#studies) | 53 | `c7e42f27150c67ae561d348607884cd79476d2a9` | [286e7b2b09584fdd8363f397a479f042](https://scheduler.invalid/api/runs/286e7b2b09584fdd8363f397a479f042) |
| S2 [b3744eb507c2488f991fa568e2c0983b](https://scheduler.invalid/?study=b3744eb507c2488f991fa568e2c0983b#studies) | 348 | `6f997330d1ca25797cc00fa7452d50921e45ed76` | [9ec77db422694009a3b4f736fb0e8d9e](https://scheduler.invalid/api/runs/9ec77db422694009a3b4f736fb0e8d9e) |
| 256³ and 512³ [53b22854d9a148ab839ffdbd7f69b85f](https://scheduler.invalid/?study=53b22854d9a148ab839ffdbd7f69b85f#studies) | 397 | `12b327821374ccd8879cc6cbe8b4d100249141eb` | [f5c081aae6284654bd6578bf9633e799](https://scheduler.invalid/api/runs/f5c081aae6284654bd6578bf9633e799) |
| 768³ [08205173a3624a66992e7a3f54300a5a](https://scheduler.invalid/?study=08205173a3624a66992e7a3f54300a5a#studies) | 199 | `12b327821374ccd8879cc6cbe8b4d100249141eb` | [df8c18c741334c5a99491888479fa3b8](https://scheduler.invalid/api/runs/df8c18c741334c5a99491888479fa3b8) |

Use the [scheduler client](../../ansible/README.md#queue-a-whole-study) from the project root. After completion fetch the evidence and replay the reductions. The [verifier](../../rip_queue/verify_composition.py) checks revisions, SHA-256 input chains, counts and step receipts. It reports the final digest for comparison with the scheduler. It reuses recorded draws and fields. For a single completed study pass its name to the verifier, for example `gw-one-donor`.

~~~sh
python3 -S -m rip_queue.client studies
for id in bb9dbc975035493cb1374ec2d4c9def2 b3744eb507c2488f991fa568e2c0983b 53b22854d9a148ab839ffdbd7f69b85f 08205173a3624a66992e7a3f54300a5a
do
    python3 -S -m rip_queue.client studies "$id" --fetch
done
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1
build/lunar-rotation/env/bin/python -B -m rip_queue.verify_composition
build/lunar-rotation/env/bin/python -B -m unittest \
    gravity.orbits.s2_redshift.test_joint \
    foundations.local_dynamics.contact_clock.waves.test_one_donor \
    foundations.five_dimensional_model.clock_and_fall.charged_pair.pulse.test_baselines \
    foundations.five_dimensional_model.clock_and_fall.charged_pair.pulse.test_modes
~~~

At launch all 14 study tests and 972 simulator tests passed. The two preparations of the measured suite retain 49 open, three unscored and two merged parity targets in each preparation. See `build/field-and-observer/joint/` for the tables, parity register and archived event replay.
