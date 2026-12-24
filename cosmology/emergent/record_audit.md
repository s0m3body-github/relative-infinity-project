# Can the recorded differences be predicted from the profiles?

Retrospective checks on the [speed results](speed_findings.md). The measured discrepancies were already known before these calculations. No physical law or calibration is changed.

## Two definitions of the moving centre

At rest let \(\sigma=2\operatorname{Re}(u^*v)\) and let \(I_2=\int x^2\sigma(x)\,dx\). The full energy density includes the incident interaction \(f\sigma\). The internal diagnostic excludes just that term. For an initially even object and a weak incident gradient \(f=gx\cos(\Omega t)\) the first-order change of the energy denominator due to that term vanishes by parity. The two centres differ to first order by \(g\cos(\Omega t)I_2/E\). In the negative, slope-normalized second difference used by the detector the difference between the two acceleration contrasts should be
\[
  \Omega^2(I_{2,A}/E_A-I_{2,B}/E_B).
\]
Use the actual temporal frequency at the proposed propagation speed. Integrate the stationary source for each charge at zero gradient with the independent boundary-value solver. No acceleration reading enters this prediction. Compare all five times to the zero-slope spatial extrapolations and retain the original individual accelerations. The quarter-ring corner has not reached either core by these times. Tails and finite mesh errors remain possible.

## Weak spatial variation across a clock

Take the original autonomous field as supplied data. Replay it on the three grids to obtain the spatial samples absent from the returned summaries. Put \(m=1+\phi(0,t)\), \(h(x)=\phi(x,t)-\phi(0,t)\). The pointwise approximation gives a constant frequency ratio. At first order in the spatial variation the energy shift of a stationary profile at fixed charge is \(\int h\sigma_Q\,dx\), by stationarity under the charge constraint. Differentiating with respect to the charge predicts
\[
  \omega_i=m\cos a_i+\int h(x)\partial_{Q_i}\sigma_i(x;m)\,dx+O(h^2),\qquad Q_i=4a_i .
\]
This requires a smooth stationary family, fixed external spatial field and constant interaction. Compute the derivative by a complex step in the analytic source of the homogeneous solitary wave. Use the actual central mass and the entire sampled field. Separately test a quadratic spatial approximation from the local second derivative. The homogeneous profiles assume negligible tails. Compare against both frozen spatial equilibria and the changing matter replay. Use the original signed peak and mapped cycle-14 windows, with no adjustment of the original time-stretch forecast.

## Archived controls

Inspect both integrated time and tail rates after each pulse. Check that the even difference persists after subtracting the silent run and that halving the amplitude gives the expected factor of four. Keep the two drive areas, domain change, feedback-disabled pulse and signed odd response. Evaluate the calibration dependence and the effect of subtracting the passive trajectory on every signal gate. Compare the nine repaired records and their job hashes to the independent complete join. Use grid changes as sensitivity diagnostics only.
