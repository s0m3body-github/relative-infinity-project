# Reading the earlier Stanford measurements

[Marker positions and plot scales](figure35.json) · [Reader and tests](count.py) · [Extracted observations](count_results.json)

Use the Stanford archival copy of [Chris Overstreet's dissertation](https://purl.stanford.edu/sr449qv1699). The file with 221 pages is Overstreet Dissertation-augmented.pdf. The repository metadata gives SHA-1 3881fa91c9393ab9b3da4dfe472ec711d5b6cbfe. The controller's cached copy is build/stanford-timing/thesis.pdf. Figure 3.5 is on PDF page 105 and printed page 91. Text on printed pages 90, 94 and 98–99 explains the fitted widths, 300 µs selector, 30 and 60 µs pulses, independent spontaneous-loss measurement and transfer check. The single-shot resolutions for the later gradiometer are from a different publication [supplement, p. 3](https://www.science.org/doi/suppl/10.1126/science.abl7152/suppl_file/science.abl7152_sm.pdf#page=3).

The raw observations are transcribed from the vector paths, independent of the predictions. To view the same page and regenerate the vector source on the controller, use

~~~sh
mkdir -p build/one-rule/selection
pdftocairo -f 105 -l 105 -svg build/stanford-timing/thesis.pdf build/one-rule/selection/fig35.svg
pdftoppm -f 105 -l 105 -scale-to 1340 -singlefile -png build/stanford-timing/thesis.pdf build/one-rule/selection/fig35
~~~

* In the main lower plot take the y coordinates of the blue outlines and the outward ends of the vertical error bars in their native 0.924711 by −0.920689 transform. The second drawing at 60 uses another transform. Use the same coordinates as the frame for all five. The caption identifies 2, 16, 30, 60 and 90. The pale line connects the observations.
* In the lower inset the red error bars are rotated. Their first native coordinate is the vertical coordinate. The dot centres are in page coordinates. Subtract the translation and divide by the 0.770053 vertical scale. The two tick marks represent 1 and 0.1. Convert the dot, endpoints and printed prediction separately through that logarithmic axis. Interpolate the thin red reference segment at each horizontal reading before converting to counts.
* In the upper inset the ordinate runs from 0 to 30 µs. Convert the centre of each circle from its own transform to the error bars' 0.922435 coordinates before reading the ticks. The short red segments point inward from the ends, so use 314.096249 and 317.517900 as the ends and the circle for the central time. The filled grey band is uncertainty from the independent velocity width. Its central line supplies the printed prediction.
* The stored rows give each marker, both ends and the adjacent two reference vertices in the axes indicated by the JSON keys. The reader verifies that the line segment brackets the abscissa and the mapped endpoints bracket the reading. Retain the decimal coordinates for reproduction. Their last digits do not indicate experimental precision.

The study uses the plotted one-error intervals as reported and tests two-error endpoints. No covariance between recoil settings is supplied. The algebraic contrast check moves every reading in the favourable direction including the extraction provisions. The printed curves and the velocity-based time prediction have different roles. Neither is used to set a new free pulse efficiency.
