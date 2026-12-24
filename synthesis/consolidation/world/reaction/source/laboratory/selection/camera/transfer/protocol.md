# Independent one-way transfer test

23 December 2026 · [Earlier camera study](../README.md) · [Overstreet, chapter 3](https://purl.stanford.edu/sr449qv1699) · [Kovachy et al.](https://www.nature.com/articles/nature16155)

The [earlier calibration](../../extraction.md) uses the measured decay scale 75 ± 10 recoils from an off-resonance pulse train. Keep it separate from selection. On printed pages 98–99 the experimenters also describe a half pulse followed by 44 full pulses. At the top of the flight they compared the peak that reached 90 recoils with the one that never climbed the ladder. The common spontaneous loss divides out. They report equal heights, a narrower transferred peak and no numerical peak ratio or statistical uncertainty here. Their Fig. 3.2 shows a rendering assembled from 36 exposures at maximum separation with an adjusted launch. It illustrates the effect. There is no assurance that these are the exposures used for the transfer measurement.

## Source and geometry

Use PDF page 101 (printed 87) from the [identified copy](../../figure35.json). Extract the raw RGB samples in the first and last 320 columns. From the project root with Poppler's 17-byte P6 header (9619 by 1951, depth 255) the following commands reproduce the private input. Only the two edge strips are needed. Do not include them in a public release.

~~~sh
mkdir -p build/one-rule/transfer
pdfimages -f 101 -l 101 build/stanford-timing/thesis.pdf build/one-rule/transfer/pg
head -3 build/one-rule/transfer/pg-000.ppm
tail -c +18 build/one-rule/transfer/pg-000.ppm | perl -e 'while(read(STDIN,$r,28857)){die if length($r)!=28857; print substr($r,0,960),substr($r,-960)}' | gzip -n > build/one-rule/transfer/figure32.rgb.gz
cmp build/one-rule/transfer/figure32.rgb.gz synthesis/consolidation/world/reaction/source/laboratory/selection/camera/transfer/figure32.rgb.gz
~~~

Use the outer silhouette of each surface. Read a pixel as ink if at least one channel falls below 48, 96, 128 or 192. Estimate the top edge of the floor from side columns. Compare offsets of 0, 65 and 130 rows into the projected floor. The nominal example uses 128 and 65. At each fractional height from 0.15 to 0.85 and separately from 0.25 to 0.75 compare the narrow and broad horizontal spans. This removes a horizontal displacement linear in the graph height. Count raster cells between the two outer edges under three plausible total edge corrections of −1, 0 and +1 pixel. The Gaussian width is the least squares coefficient of 2√(−2 log h) in the span at fractional height h. Also allow a free intercept, and report a direct area estimate and the half-height span. Use the 540 mm peak separation only as a horizontal scale check. Reidentify by apparent width in the main extraction and retain peak order throughout.

A common linear vertical scale, equal horizontal magnification and similar transverse shapes are assumptions. Width and area ratios from the drawing are sensitivity checks. There are no raw integrated counts, per-slice normalizations or physical blur calibration for this rendering. Distinguish loss of peak height from narrowing. Keep the 2022 phase readings and the Fig. 3.5 counts, contrasts and coherence times out of this extraction.

## Two-state prediction

Keep all six prior launch widths and the nominal effective Gaussian 300, 30 and 60 µs pulses. After selection let g be the incident velocity density, P the half-pulse transfer probability and Q the full-pulse probability. Compare gP Q⁴⁴ against g(1−P) in peak height, area and RMS velocity. Also pass each through the same Gaussian spatial blur with RMS 0, 0.1, 0.18113 or 0.36 mm. Take 1.04 s from the initial splitter as one expansion example. Repeat at 1.56 s to expose sensitivity to unknown drift before the first splitter. Compare moments, actual half-height widths and heights. Report both resolutions before inspecting matches. The controls retain the original registered timing and clock checks.

## Independent count consequences

As a conditional model take a balanced splitter, no other counts, Gaussian selected velocity of RMS σ and a repeatable full transfer probability Q(v) = exp[−a(v/σ)²/2]. Then the ratio of integrated populations after 44 kicks is r = 1/√(1 + 44a), equal to their width ratio if the heights agree. Use each illustrative width ratio from the rendering once, assuming no blur. The predicted count relative to two recoils is exp[−(n−2)/L] √[(1+a)/(1+(n−1)a)]. Check n = 16, 30, 60 and 90 at L = 55, 75 and 95. Retain the nominal measured and printed predictions on the same points. A static common blur applied to two Gaussian widths would increase the apparent width ratio. For a known fractional blur b relative to the apparent broad RMS width, the intrinsic ratio is √[(r²−b²)/(1−b²)]. Include b = 0.2 and 0.4 when real. This is a sensitivity, not a measured blur.

A more general test needs only the actual integrated ratio r = E[Q⁴⁴], an initially balanced split at every velocity and fixed per-atom survival Q between zero and one on every required full kick. Take expectations over the same selected ensemble before both sequences. By monotonicity of power means, E[Q⁸⁹] ≥ r^(89/44) and E[Q] ≤ r^(1/44). Thus the 90-recoil count after normalization at two recoils is at least exp(−88/L) r². This inequality is sharp for constant Q. Arbitrary variation across atoms cannot lower this floor. If extra phase-independent counts are possible, multiply by the measured lower bound on the intended fraction at two recoils. Report the largest r compatible with the 90-recoil upper reading, including the earlier extraction allowance and independently floating denominator test. The result is a threshold for a future quantitative reading of the transfer measurement. A rendered width by itself cannot certify the integrated ratio.
