# Single shots before averaging the atom clouds

23 December 2026 · [Earlier transfer controls](../transfer/README.md) · [Kovachy et al.](https://www.nature.com/articles/nature16155) · [Overstreet, chapter 3](https://purl.stanford.edu/sr449qv1699)

Reconstruct the recorded port fraction P₁ = N₁/(N₁ + N₂) at each trial. The population fraction does not give the total atom count. The two exposures are at different delays and trial numbers. Keep the 2, 30, 60 and 90 recoil examples. The earlier order-16 count and contrast remain in the comparison archive. There is no order-16 trace here.

## Coordinates

Use the [identified archival PDF](../../figure35.json). Printed pages 89 and 91 correspond to PDF pages 103 and 105. The following commands extract the original coordinates using the workspace Poppler version. Run from the root with a different output directory if comparing an external copy.

~~~sh
mkdir -p build/one-rule/shots build/one-rule/selection
pdftocairo -f 103 -l 103 -svg build/stanford-timing/thesis.pdf build/one-rule/shots/103.svg
pdftocairo -f 105 -l 105 -svg build/stanford-timing/thesis.pdf build/one-rule/selection/fig35.svg
sed -n '406,695p' build/one-rule/shots/103.svg |
grep -E 'stroke-dasharray|fill-rule="evenodd" fill="rgb\((58\.428955|66\.668701)' |
sed -E 's#<path .*stroke-width="([0-9.]+)" .* d="M ([^"]+)" .*#\1 \2#;s#<path fill-rule="evenodd" fill="rgb\(([0-9.]+)%"?.* d="M ([0-9.]+) ([0-9.]+) C .*#marker \1 \2 \3#' | sed 's/ *$//' > synthesis/consolidation/world/reaction/source/laboratory/selection/camera/shots/figure34.txt
sed -n '367,420p' build/one-rule/selection/fig35.svg |
grep 'stroke-width="1.0001".*transform="matrix(0.922435' |
sed -E 's#<path .* d="M ([^"]+)" .*#\1#' | sed 's/ *$//' > synthesis/consolidation/world/reaction/source/laboratory/selection/camera/shots/figure35a.txt
~~~

In [figure 3.4](figure34.txt) each panel contains the grey off-peak trace then the red near-peak trace. Read vertices of each fine dashed path using the same native y coordinates as the axes. Verify the extrema against the horizontal dashed segments and every position against the circular marker's right edge in page coordinates. Do not count those extra drawings as shots. Use the actual horizontal ticks to check the trial labels. No interpolation across missing trial numbers. Use the caption's red delays 0, −15, 0 and +1 µs and grey delays +2000, +100, +100 and −50 µs respectively.

In [figure 3.5a](figure35a.txt) use each stroked marker once. Use the square centre, the circular right edge minus its radius, and the triangle centroid. Keep a second interpretation of the triangle at the centre of its bounding box. Map the labelled horizontal ticks at ±100 µs and vertical ticks 0 and 0.6. Use the nearest whole microsecond and retain the actual coordinate. Compare the reconstructed scatter 2√2 times the standard deviation of P₁ at each matching delay with both conventions for sample variance. Treat the two figures as potentially overlapping evidence throughout. The published fits, images and example traces can use some of the very same shots.

## Contrast and noise

Follow equations 3.1–3.9 on pp. 95–98. The authors assume a uniformly random phase and independent Gaussian amplitude noise. For ideal equal gains a shot is 1/2 + C cos(Φ)/2 + X with X of standard deviation w. Integrate the likelihood over phase at every shot and maximize the sum of log probabilities for 0 ≤ C ≤ 1. Set w from the grey trace with the usual sample deviation. Keep the maximum on the boundary if present. Quote local curvature where it exists. Propagate the uncertainty of w separately. Compare the two chi-square 95% endpoints for w under independent Gaussian draws, the alternate variance convention and the reported typical w = 0.030 with 0.020 and 0.040 sensitivities. Estimate the grey mean with its own Student interval and check the paper's fixed centre 1/2.

As alternatives, treat the grey mean as a constant additive offset or as a difference of detector gains for an otherwise balanced population. In the gain case write d for the grey mean. The observed fraction before noise is d(1+C cos Φ)/(1+(2d−1)C cos Φ). Also apply both 95% mean endpoints. These are conditional calibrations. A residual off-peak fringe, unequal arm occupations or a change between shot groups could invalidate either interpretation. No red point sets an offset, noise scale or gain. Repeat the numerical phase integration and contrast grid at two resolutions. Retain any contrast change above 0.0001 as a numerical flag. The profiles are descriptive reconstructions of the displayed shots. The published peak estimates, error bars and timing predictions retain their own roles.

## Envelope

Reproduce the authors' fitted A + B exp[−(δT−δT₀)²/(2τ²)] and their quoted fitted widths first. Under the individual-shot noise model the expected value of eight times the unbiased sample variance is C² + 8w². This gives a different prediction for the root of the population variance. Fit both forms to the same full scan as diagnostics and carry the grey noise control separately. A difference of fitted widths alone cannot establish a gravity phase. Later comparisons must apply the actual reduction to simulated populations and check the small sample statistics.
