# Rational and physical controls for the fourth-order calculation

The [first comparison](clock_fourth_results.json) used ball arithmetic and
polylogarithms. Recheck both derivative signs with Python rational arithmetic,
64 equal angle boxes and a geometric sum of length 24 for the second
derivative of (1+x) log(1+x) − x. Bound the twice-integrated remainder,
differentiate the real log kernel directly and retain a lower bound rounded
down to a thousandth on every cell. Require all bounds to be strictly positive.
Test a deliberately inconclusive wide interval as a negative control.

Two retrospective tests use the archived response on identical inputs.

* Compare the Maxwell derivative of the force integral with the stationary
  clock and charge tangents at all three ranges 32, 64 and 128 for the three
  printed clocks. Require agreement within 1e−9. Substituting the normalized
  force itself should miss by over 1e−5. Keep the omitted binding potential
  case in which the derivative relation survives and unit response fails.
* Add a second tone with 1% drive amplitude at slope 0.24 to the printed
  tangent. Use the same spatial wavenumber, the original rounded pair,
  linear response and long-time RMS of the centre-rate difference. Keep
  each signed coefficient, both source resolution flags and the original
  failure to resolve the last two tangent readings. Expect the second tone
  to exceed the tangent term by k = 0.04 and a halving ratio between 15 and
  18 at k = 0.01 versus over 60 on the tangent alone. These are reductions
  of previously known coefficients. There is no new nonlinear evolution.
