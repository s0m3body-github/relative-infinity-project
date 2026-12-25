# Can the two signs separate at a fixed right angle?

**Relative Infinity™ · Active Observability · 25 December 2026 UTC**

This is a follow-up to the [finite reference](rotor-forecast.md). At $p=1/2$, $\lambda=1/3$, $b=1$ the existing runs found a sign separation at a **known** offset of $+\pi/2$, despite equal zero initial projection onto the coupling. At opposite unknown right angles there is an exact ambiguity. We have seen both results. We have not simulated the other three corners below. OpenAI Codex contributed to this design.

## Separate two possible causes

Use positive $g$, initial angle $+\pi/2$, zero initial rotor momenta and the same actuator and two incident signs. Compare $b=0,1$ crossed with $\lambda=0,1/3$. At $b=0$ the angles remain fixed and their conjugate momenta can change. Keep the receiver ignorant of both matter ports and all reference variables.

1. With $\lambda=0$ predict identical oscillator and centroid records and identical maximum absolute angular excursions to $10^{-8}$ on each grid for both inverse inertias. Indeed, interchanging material components with $X$ gives $X B(\phi) X=B(\pi-\phi)$. Reflecting the rotors by $(\phi,\ell)\mapsto(\pi-\phi,-\ell)$ fixes the initial reference. The interchange reverses the preparation sign here. The projected current term generally breaks this symmetry.
2. With $\lambda=1/3$ and $b=0$ predict a separation exceeding $2\,10^{-6}$ plus both numerical allowances by time 6. This is a riskier inference from the known $b=1$ signal. Failure would challenge the claim that the current interaction suffices without angular motion at this precision.
3. Reuse the known corner. For every corner add Fourier 64 at four steps per cell to Fourier 128, Fourier 64 and finite differences 64 at two steps per cell. Keep the same late samples from 2 through 6, error rule over all four traces, original conservation and silence gates on fine solutions. Preserve every overlap, failure and ambiguous boundary. A result at a specified angle gives no uniform bound over a continuous angular range.

## Diagnose the separate momentum failures

Seven of eight second shots at $b=256$ already failed the original balance checks on Fourier 128. Keep them failed. On the same histories, evaluate the discrete directional derivative of the sampled energy under translation and compare its time integral with the signed momentum defect. For a periodic skew derivative $D$, the quadratic forms are translation invariant. For the nonlinear density use its actual derivative along $(Du,Dv,Df,D\phi)$, including the angle term, before spatial summation. The result can be nonzero on a grid even though the integral of a continuum total derivative vanishes.

Repeat at 64 and 128, add 256 cells per unit length, two time steps per cell, and use $b=16$ at 128 as a control. Compare the original balance criteria at every level. Report the signed rate integral, the largest remaining mismatch, the individual nonlinear contributions and the first momentum failure. This retrospective numerical diagnosis cannot repair the physical result by subtracting an inferred error or discarding a failed branch.
