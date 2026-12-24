# Extract the single-shot camera and spectrum records

Use the same [Stanford source](https://purl.stanford.edu/sr449qv1699) and PDF as the [count study](../extraction.md). The Stanford catalogue checksum is recorded in [the earlier input file](../figure35.json). Printed pages 93 and 96 are PDF pages 107 and 110. The two records concern the 30-recoil interferometer. Their controls differ. The image is a measurement from a single shot at each timing. The spectrum scan reports fractional contrast with one-error bars. Neither supplies the raw 2022 camera exposures.

~~~sh
mkdir -p build/one-rule/camera
for page in 107 110
do
    pdftocairo -f "$page" -l "$page" -svg build/stanford-timing/thesis.pdf "build/one-rule/camera/$page.svg"
done
~~~

## Figure 3.6a

The SVG defines the filled portions of the markers in masks and repeats the outlines in the rendered group. Read the latter. The following source extraction uses the Poppler output archived in the workspace. On other Poppler versions locate the outer group and the coloured, closed circular paths with width 0.461. Discard masks, glyphs, lines and fitted curves.

~~~sh
sed -n '3710,4540p' build/one-rule/camera/107.svg |
grep 'stroke-width="0.461"' |
sed -E 's#<path.*stroke="rgb\(100%, 0%, 0%\)" .*transform="matrix\(1.15211, 0, 0, -1.15211, ([^)]*)\)".*#red, \1#;s#<path.*stroke="rgb\(0%, 0%, 66.699219%\)" .*transform="matrix\(1.15211, 0, 0, -1.15211, ([^)]*)\)".*#blue, \1#' > build/one-rule/camera/figure36.csv
cmp build/one-rule/camera/figure36.csv synthesis/consolidation/world/reaction/source/laboratory/selection/camera/figure36.csv
~~~

The [raw file](figure36.csv) preserves the rightmost marker translations, including the repeated red points. Three upper red markers have duplicate strokes at precisely the same location. Preserve them in the input, then count each identical colour and coordinate pair once. The first mechanical read counted all strokes and failed its coordinate test. [Original replay](overprint.json) · [Distinct points and residuals](profiles_results.json)

The reader subtracts a horizontal radius of 1.4345 native units at magnification 1.15211. Horizontal ticks −1.5 and +1.5 mm are at 44.533715 and 172.782452. The two lower plot edges are 121.587461 and 226.886858. The fluorescence axes have no absolute gain labels. Use distance above the edge as a relative signal and fit a constant background, a gain and a centre in each trace. Report residuals in those same graphical units. No photon number, atom number or error per marker follows from this graphic.

Fit a Gaussian with a common width for the two exits in a shot. The descriptive red fit allows one opposite-sign cosine modulation, one wavelength and one phase. The blue comparison uses a Gaussian with no modulation. Also fit a common width across both shots. Each physical test sets the width using the blue Gaussian calibration or the minimum width possible at that input velocity, whichever is larger. A width above the observed blue width before blurring is flagged. Fit a separate unknown phase for each exposure. For prediction diagnostics remove each successive half-millimetre strip on all four traces, recalibrate on the remaining points, then predict the missing signals. Every point is held out once. This assesses stability to location. It gives no independent uncertainty for a published fitted period.

## Figure 3.7

The [six rows](figure37.csv) give the native x coordinate of each error bar, ordinate of the circle centre and both outer ends. The native x values for asymmetry 0 and 0.6 are 97.789897 and 304.400536. The y values for fractional contrast 0 and 1 are 30.041631 and 174.325779. Pair each marker with the two error segments on its abscissa and take their outer half-span. The connecting line is a guide. The zero reference is shared. The negative setting changes carrier power and stays visible separately. The [reader](profiles.py) runs on the nodes.
