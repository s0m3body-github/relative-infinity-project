# Does the next slow memory term depend on the squared second derivative?

This follow-up was proposed after the [matched pulse results](pair_memory_results.json) through duration 2048. Keep the two smooth zero-area shapes as the primary comparison. Keep the older oscillating pulse and the nonzero-area hump as controls for endpoint sensitivity. Use the same intrinsic angles, 384 circumference, factor 0.001 and exponential log-mass protocol.

For a regular, time-translation invariant quadratic response in a slow pulse, a local four-derivative correction to accumulated phase can contain \(\int f f^{(4)}\), \(\int f'f'''\) and \(\int (f'')^2\). Integration by parts with vanishing boundary terms reduces these to a single shape integral up to signs. If this contribution dominates after matching K, then
\[
  \frac{T^3\Delta\Phi_{\rm even}}{B^2\int_0^1 |f''(u)|^2\,du}
\]
should approach the **same signed constant** for the two smoother profiles. This is a new shape prediction with no fitted amplitude. Check switch-off and late means separately. For the ordinary pair subtract the known leading derivative term first. The timescale test remains the author's factor eight for the matched pair.

Extend to duration 4096. Use separate jobs for each angle, combine only matching inputs and compare 20 and 24 sites per unit with earlier 16. Repeat with doubled filter strength on 20 and a halved step on the longest smooth runs. A phase smaller than the changes in the controls remains unresolved. The direct full-amplitude tests through duration 2048 are separate. A finite quiet window cannot certify an infinite-time memory law.
