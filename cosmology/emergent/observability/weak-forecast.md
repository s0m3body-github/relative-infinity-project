# Does the known right-angle contrast start at fifth order?

**Relative Infinity™ · 25 December 2026 UTC**

Martin Hajduch proposed the weak-drive law, component tests and angular cost after seeing the [right-angle comparison](orthogonal-forecast.md) at actuator peak 3. OpenAI Codex contributed to this design. That earlier result is a baseline. No new amplitudes, couplings, component swaps, coefficient calculations or offset derivatives have been tested at registration.

## Control and mechanism

Keep the [rotor and wave equations](rotor-forecast.md), positive coupling, $p=1/2$, initial angle $+\pi/2$, zero initial angular momentum and recorded waveform. Replace the initial peak 3 by $A$. Take $b=0,1$. Use $-\sum_j\lambda_j J_j^2/2$ in the density with $J_j=|u_j|^2-|v_j|^2$. The baseline is $(0,1/3)$. Let $\Delta D$ be the full signed trace of positive minus negative preparation in $(q,q_t)$ at $x=1$.

Conditional on regular dependence on drive over this finite interval we predict
$$
\Delta D=g^3 A^5 C_b+O(A^7)
$$
at fixed $g$. Nonvanishing of the coefficient at the receiver requires testing. A vanishing initial expectation or a fitted slope alone cannot decide this.

## Decisions fixed before testing

Use the previous sample interval 1/8 through 6. For magnitudes take the largest absolute coordinate over times 2 through 6 and preserve the signed peak, coordinate and time. Keep both signs, the full trace and every failed row.

* For each $b$ and $g=1/2$ use peaks $1.5,0.75,0.375,0.1875$. Reuse the archived peak 3. Also use $g=1/4$ at $0.75,0.375$. Require the last amplitude ratio $0.375/0.1875$ of contrasts to lie within 15% of 32 and the coupling ratio at $A=0.375$ within 15% of 8. Report earlier ratios. A denominator compatible with zero makes that comparison unresolved.
* Compute a leading coefficient separately by evolving the response equations, without differencing two small finite drives. Use Fourier 128 and 64. Require its peak minus allowance to be positive, and the late trace at $(A,g)=(0.375,1/2)$ divided by $g^3A^5$ to agree in maximum norm to within 15% of the coefficient peak after adding both allowances. An empirical resolution margin on this sampled model is not a proof of a continuum lower bound.
* At $g=1/2$, $A=1.5,0.375$ and both inertias, interchange $\lambda_1,\lambda_2$. Predict the negative of the original signed oscillator trace at every sample. With both coefficients equal to $1/3$ predict zero signed trace. Check all grids to $10^{-12}$ absolute. These are consequences of component interchange combined with rotor reflection.
* For $b=1$, $g=1/2$ and $A=0.75,0.375$ measure the signed-trace angular derivative with centred offsets $\pm10^{-5}$ and $\pm5\cdot10^{-6}$ radians. Define the linearized angular budget for 10% relative contamination as $0.1\|\Delta D\|_\infty/\|\partial_\phi\Delta D\|_\infty$. Predict a budget ratio within 20% of 16 on halving $A$. This is a local sensitivity, not a certified nonlinear tolerance interval.

For each direct experiment use Fourier 128 as centre, Fourier 64 and separate sixth-order differences 64 at two steps per cell, plus Fourier 64 at four. Form the signed difference **inside each grid**. Allow four times the largest discrepancy of that paired trace from the centre over the whole observation plus $5\times10^{-14}$ for subtraction. For the derivative use the smaller offset as centre and compare both offsets across all grids, with floor $10^{-8}$ per radian. Use the same factor four and floor $10^{-12}$ on the coefficient itself. Use interval division for ratios. Retain the original fine-grid charge, angular, impulse, energy, work, splitting and silence gates and flag any clock issue separately. A sign decision for an instrument with coordinate error $10^{-6}$ still requires a contrast above twice that error plus allowance. A smaller signal may test a numerical scaling law only.

## Retrospective spatial check

Keep the seven previously failed low-inertia histories excluded. Use the archived angular arrays at release for $b=256$ at 64, 128 and 256 cells per unit and $b=16$ at 128. Compare the spatial spectrum of $\exp(i\phi)$ before and after a wait of 24, including fractions of power above two thirds of each grid's Nyquist frequency and above common physical cutoffs. Check $D\phi(t)=D\phi(0)+btD\ell(0)$ on unwrapped angles. Pair both waits with the previously measured second-shot momentum defects. A small tail on one grid alone cannot exclude aliasing or certify the subsequent interaction.
