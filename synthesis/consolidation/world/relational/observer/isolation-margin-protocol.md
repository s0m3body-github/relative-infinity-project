# Can the target still decide after the full label becomes ambiguous?

**Relative Infinity™ · 25 December 2026 · Follow-up to the [integrated history](isolation-protocol.md)**

The first calculation already found the 9/10 displacement conflict at ±0.030° and the nominal target response at zero and the recurrence. The two special labels 0 and 9 have also been examined over a range of displacements. The following stronger comparison is proposed after those results. It has no new trajectory fitting.

For **each** label 0–17, allow ±1% per active action, an independent reference phase error up to ±0.030°, and an additional common offset of the two launch paths up to ±0.001 in either direction. Keep both speeds and the 4° reference direction exact. The offset is a physical misplacement, separate from the position meter error. Predict that the slow reader distinguishes zero from every nonzero label by the target alone and that the fast reader never launches the target. Exclude 18 from the label set and retain it as a recurrence. With an arbitrary number of full actions the device cannot identify whether writing ever occurred.

Check the full continuum with rational inequalities. A sample grid alone cannot pass. For effective displacement $d=D-s>0$ put $L=2d$, $p(u)=\pi\sin^2(\pi u/2)/(2v)$ and $P(u)=\int_0^u p(x)\,dx$. The real source amplitude $S$ normalized to initial value one obeys $1-P(u)^2/2\le S(u)\le1$. With an initially empty relay and collector the outgoing normalized collector amplitude is

$$
c(L)=\int_0^L p(u)S(u)\sin(P(L-u))\,du.
$$

Enclose this integral using exact rational bounds for the sine and monotonicity of the cumulative rotation. For nonpositive effective displacement the action is exactly zero. Require a strict enclosure of $2c^2$ above or below $3v^2/8$ as predicted. Test progressively finer partitions up to 4096 cells per overlap and up to 32 displacement subintervals. Retain every unresolved earlier bound. A straddling final enclosure is inconclusive. An enclosure on the opposite side refutes the forecast. Compare the certificate against both existing solvers and keep all failed refinement checks visible.
