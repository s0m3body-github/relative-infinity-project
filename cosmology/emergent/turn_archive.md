# Can turning distances predict turning times?

[Forecast](turning_forecast.md) · [Initial returns](ring_escape.md) · [Extended returns](excursion_limit.md)

For an autonomous Newtonian relative coordinate r with constant masses the reduced mass is \(m_r=M_1 M_2/(M_1+M_2)\). Equal and opposite individual velocities have initial relative speed 2v even for unequal masses. Dividing the relative kinetic-energy identity by \(2m_r\) gives
\[
 \dot r^2/4+W(r)=v^2,\qquad W(r)=(U(r)-U(d))/(2m_r).
\]
On a monotone outward branch invert W to \(r=f(s)\). With \(s=v^2-y^2\),
\[
 T(v)=\frac12\int_d^{f(v^2)}\!\!\frac{dr}{\sqrt{v^2-W(r)}}
     =\int_0^v f'(v^2-y^2)\,dy.
\]
At each knot split the y integration. The derivative of a piecewise cubic is quadratic in s, hence at most quartic in y. Three-point Gauss integration is exact in exact arithmetic on each subinterval. A piecewise linear control has constant derivative. No endpoint regulator is needed. A second check sums the interval lower bounds \(\Delta r/(2\sqrt{v^2-s_{\rm left}})\) for a monotone W with given training knots. For the final partial interval the bound alone uses the measured target distance. Predictions never do.

For AB at d=20 use the original .005 to .030 and the extended .032 to .050 trials. Keep the longest horizon for repeated speeds. For static AA at all four initial gaps merge the fixed absolute grid with the independent tail-based speeds. For the fixed .02 repeat at d=24 use the extended record. Keep the original .050 and .080 as censored controls where applicable. Sort scheduled positive speeds before inspecting turning outcomes. Use first, third and subsequent odd ranks as training and reserve even ranks. The zero point is a fixed intercept. An unresolved turn or failed energy, charge or antipode gate truncates support at the first missing training knot. Retain every withheld row and explicit omissions. Compare signed timing and distance errors and the difference between interpolants separately.

The original long AB fit and two-distance fit are descriptive. The tests condition on the actual launch d=20 and use the exact same 192-unit ring, load, charge detector and n. The 96-unit short maximum quoted earlier is not substituted into the 192-unit equations. The crossing time recorded at 19.95 is not the time at 20. The archived reports resolve peaks at a quarter time unit but retain too few intermediate points to measure velocities at arbitrary equal separations accurately. A separate dense experiment tests reversibility.
