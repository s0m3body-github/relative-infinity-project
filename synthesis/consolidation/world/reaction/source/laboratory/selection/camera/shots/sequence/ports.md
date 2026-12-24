# Predict one fluorescence port from the other

[Figure 3.6a, p. 93](https://purl.stanford.edu/sr449qv1699) · [Distinct marker extraction](../../extraction.md) · [Earlier spatial models](../../protocol.md) · [Timing markers](../protocol.md)

## Hold out the other port

Use the full four profiles at 30 photon recoils. Fit only the two blue +100 µs profiles to establish one width, separate gains, origins and background levels. Transfer those calibrations unchanged. For one red −50 µs exposure permit a common displacement, brightness multiplier and phase. A fluctuation in shared illumination has the same sign at corresponding positions in both windows. A coherent flux exchange has opposite signs. The third control has a smooth partner. Fit on one red port only. Score the other port at all its actual coordinates for all three choices, without refitting it. Reverse the roles. The two directions are dependent. Report signed residuals in figure units and pooled RMS weighted by marker count. No independent pixel uncertainties or absolute gains are printed.

Use the earlier Gaussian vertical velocity and image blur relation, with both delay origins, the imaging estimate and endpoints, the earlier inferred timing width and the predicted width of the selected atoms. As before, if the predicted cloud is wider than the blue profile even before blurring, keep that failure and show zero-blur sensitivity. Use the reported peak visibility for shape comparisons. Separately use the actual predicted visibility from the 2 mm/s pulse example with its velocity spread. The Gaussian approximation retains its second moment. The timing-derived width shares the scan. Also allow a free red width, wavelength and local visibility. Use multiple phase and spatial starting values and retain boundary solutions. Repeat after deleting each of eight position strips from all training curves. Always leave the entire opposite red port out of the donor fit. A joint opposite-sign fit and the older four-profile solution with separate nuisance parameters provide additional conditional comparisons.

## Compare to the timing marker at the same delay

For an envelope of width S multiplied by a sinusoid of period L and local visibility V, sum the opposite modulations over the same centred or displaced aperture on each port. In the full aperture the integrated visibility is

    C = V exp[−(2π S/L)²/2].

For a finite aperture take the absolute value of the complex Gaussian-weighted phase integral divided by the collected Gaussian weight, times V. Check 64 and 128 point Gauss–Legendre integration to 10⁻⁹. Use half widths 1, 1.5, 2 and 3 mm, centred on the fitted cloud or fixed to the blue centre. Try 0.75 mm separately as a narrower sensitivity. All counts here are background subtracted. Unequal gains transfer the fraction through Gp/(1+(G−1)p), G from the blue heights. This cannot increase the full swing for symmetric ideal exits centred on 1/2. Keep the equal-gain reading separately.

The timing scan at −50 µs reports √8 times the sample deviation of twenty fractions. The +100 µs point supplies a noise control. The displayed example images could be part of those sets. Test a stable profile and transfer of the camera settings with arbitrary vibration phases. The profile parameters are treated as fixed inputs for the comparison. For noiseless fractions in an interval of width C the centred norm cannot exceed √m C/2. If independent Gaussian noise of common scale enters at both delays, the triangle inequality gives an upper-tail test independent of its scale. Write Y for the −50 reading and B for the +100 reading.

    Q = [max(0,Y − C √(2m/(m−1)))/B]².

Q is bounded above by the ratio of the red error sum of squares to the blue total sum of squares, both after centring. Independent Gaussian groups give an F(m−1,m−1) upper tail. A fixed blue signal independent of the errors can only make its denominator larger in distribution. Invert for the minimum C at 5% and 1%. The comparison tolerates arbitrary red phase order. Its stable profile, common noise, choice of aperture, overlap and example selection limit inference. Treat it as a diagnostic conditional on these settings. Never interpret a small tail as a signed new gravity phase.
