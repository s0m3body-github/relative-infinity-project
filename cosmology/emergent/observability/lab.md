# Would a Bragg grating test the prediction?

**Feasibility decision for the first review.** Seek an optical calibration study using borrowed apparatus. Defer fabrication. A Kerr grating supplies a well-motivated control. The sources reviewed do not supply a co-calibrated cross-only species, the proposed vector interaction, or a spatially shaped abrupt switch with the required readout. A laboratory confirmation would require demonstrating those elements.

## What has been measured

[Eggleton and colleagues](https://doi.org/10.1103/PhysRevLett.76.1627) observed nonlinear propagation in a fibre Bragg grating. The [integrated silicon-rich nitride experiment, §2 and equation 2](https://doi.org/10.1515/nanoph-2022-0623) reports a 7 ps change of delay across a 15.7–36.6 W peak-power range, compared with 12 ps in simulation. Its output pulse delays and our simultaneous spatial centroid are different observables. [Toroker and Horowitz](https://doi.org/10.1364/JOSAB.27.001195) examine where a Thirring approximation describes Bragg collisions. Agreement there cannot establish equal resting clock calibrations.

## Candidate apparatus and mapping

Use a dual-ended, apodized grating, phase-locked pulse shapers, a pump or segmented control for the coupling profile, coherent reference arms and distributed, phase-sensitive optical sampling. A separate density measurement needs full spatial coverage of both directions. An end photodiode alone cannot perform this test. Use stroboscopic reconstruction from repeated preparations only after quantifying their spread. Include a spare polarization or port monitor that is excluded from the prediction input.

In the frame rotating at the Bragg carrier let $Z$ be laboratory distance, $t_{lab}$ laboratory time, $v_g$ the uncoupled group velocity and $\kappa_0$ the baseline inverse coupling length. Set $x=\kappa_0 Z$, $t=v_g\kappa_0 t_{lab}$, $m=\kappa/\kappa_0$. With the usual Kerr coefficients $\gamma,2\gamma$ multiplying the two powers and zero residual detuning, the dimensional envelopes obey
$$
i(v_g^{-1}\partial_{t_{lab}}\pm\partial_Z) A_\pm
=-\kappa A_\mp-\gamma(|A_\pm|^2+2|A_\mp|^2)A_\pm .
$$
Use $A_+=\sqrt{\kappa_0/(3\gamma)}u$, $A_-=-\sqrt{\kappa_0/(3\gamma)}v$. This yields the $1/3$ sector. The coherent **difference** of the physical envelopes reads the prescribed phase. The ordinary sum would vanish at rest in this sign convention. A cross-only specimen with identical power calibration would need cross coefficient $3\gamma$ and negligible self term. A static grating with a launched travelling pulse changes the preparation. It cannot replace an equilibrated stationary pulse followed by a switch.

The proposed one-law alternative needs a vector nonlinearity proportional to the imbalance in just the second mode, the same shared total-power terms and calibrated projection onto the sum port. If available, prepare the two supermodes with the same power and a variable relative phase. Read the difference port only in the control arm. This separates initial-state information from hidden hardware settings.

## Conditional instrument targets

[Scheduled conversion](series_results.json) uses the **illustrative** values $1/\kappa_0=1$ mm and $v_g=2.0\times10^8$ m/s. The millimetre scale is motivated by the slow-soliton discussion in [Mak, Malomed and Chu](https://arxiv.org/pdf/nlin/0405036#page=3). Neither input is a calibration of a named device. The switch is a change of $\pm40$ inverse metres times a hyperbolic tangent of scale 2 mm. The envelope frequency is a detuning from the calibrated carrier, not the optical carrier frequency.

| Quantity | Forecast from the simulated primary case | Meaning |
|---|---:|---|
| Time window and interval | 5 ps and 78.125 fs | 65 simultaneous-time snapshots |
| Resting envelope frequency | 21.008 GHz | Common absolute envelope beat in this frame |
| Signed position difference at the final positive-drive sample | +404.19 nm | Whole-density centroid, numerical allowance 0.0000052 nm |
| First resolved prediction split | 1.40625 ps | +2.3945 nm against twice a 1 nm prediction tolerance |
| Signed frequency difference at the final positive-drive sample | −1.5074 MHz | Numerical allowance 12 Hz, per-state tolerance 2.1008 MHz |

The allowance from grids is a resolution diagnostic. It excludes laboratory errors. A naive phase increment over one sample at the rate tolerance is about 1.03 microradians. Replacing the point rate with a long gate or using a smoothed phase fit changes the prediction task. Supply the actual instrument response to both models and freeze that comparison again.

**Budget for errors on the difference.** At the stated settings the numerical comparison leaves about 2.694 MHz for a rate error bound and 402 nm for a *late* displacement distinction. Those are permissive decision margins. Recovering the **first** crossing is much harder. The preceding sample is already at 1.9034 nm against 2 nm. Below are proposed maxima for a pilot targeting the late distinction, in common physical units. They are allocations to be verified, not measurements of achievable performance.

| Contribution | Rate difference | Late position difference | Independent control |
|---|---:|---:|---|
| Carrier, gain and phase reference | 0.4 MHz | 10 nm | Common-source split and arm swap |
| Preparation and intensity mismatch | 0.5 MHz | 30 nm | Reconstruct the resting fields and vary inputs over their calibrated ranges |
| Pump timing, profile and detuning | 0.5 MHz | 30 nm | Sample the empty grating with a weak probe |
| Noise, sample timing and phase derivative | 0.5 MHz | 20 nm | Dark and repeated reference shots, propagate the common reference covariance |
| Loss, aperture tails and detector response | 0.5 MHz | 30 nm | Two apertures, reversed propagation and independently measured loss |

Require the sum of absolute systematic bounds and a simultaneous uncertainty band for random errors across the full record to fit the allocated limits. Estimate noise and calibration drift on different shots. Report both the covariance and a conservative worst-case sum. This pilot budget cannot certify the first crossing or the 1 nm accuracy of a reconstructed position itself.

## Test and exclusion

1. Measure the linear transfer matrix, group velocity, self and cross phase shifts, detuning, loss, port visibility and shutter function independently of the test traces. Withhold the phase labels and scan for power or trigger leakage before accepting the blind input. If the calibration reveals the label, the proposed inaccessible information is absent.
2. Launch time-reversed calibrated envelopes from opposite ends. Confirm a stationary interval and the common absolute beat. Randomize gradient sign, label, zero pump and same-species controls. Keep every failed preparation and lost tap in the denominator. The switch must be characterized in time and space. A finite ramp needs its own prediction.
3. On the same measured inputs propagate the full conventional coupled-mode model with measured coefficients, dispersion, losses, boundaries and detector convolution. The ideal Kerr trace is already conventional optics. Two equivalent Kerr specimens predict zero contrast in the identical-input limit. A different preparation or additional measured mode can also give contrast. Compare both signed histories and all control residuals without fitting a hidden interaction to the target.
4. Apply the [two-error criterion](forecast.md) to all 65 rate readings and the displacement history. A resolved early rate distinction, incompatible position sign or lack of a mechanical distinction rejects the corresponding model prediction at those settings. Overlapping margins or an unverified switch are inconclusive. An experiment consistent with conventional optics can still demonstrate an observability effect.

## Planning costs in USD

These are scenarios, not quotes. [CUNY ASRC posted rates](https://asrc.gc.cuny.edu/facilities/photonics-facility/) provide a proxy for 40 hours each of a femtosecond source and spectrometer, 20 assisted hours and one training fee. They do not establish that this facility can supply the proposed apparatus. Allow another 160 engineering hours at an assumed $100 per hour and $5,000 in consumables. The [calculation](series_results.json) gives **$24,845–$34,280** for a calibration pilot with a suitable existing grating, coherent sampling and pulse shaping available in kind. Price endpoints use the outside academic and industrial rates.

As a fabrication sensitivity, adding [AIM Photonics' non-member passive SiN example](https://www.aimphotonics.com/mpw-pricing) of $34,320 gives **$59,165–$68,600**. A passive run does not supply the required nonlinear medium. Packaging, custom ultrafast switching, a second material or vector interaction and distributed coherent imaging remain unpriced. A defensible total validation cost requires those quotes and a successful calibration pilot. No equipment was ordered and no outside party was contacted.
