# A failed charge test predicts a difference between two frames

**Relative Infinity™ · 25 December 2026 · After the [stability study](stability-protocol.md), before the new transfers**

The stability study scored the filter by itself against zero scaled charge error. The written zero prediction was for **both** changes together. The executable extra test failed at $Q=0.5$. At pitch $1/256$ the filter alone gave $1.87161689\times10^{-6}$ for $(F_h-F)/h^4$, compared with $3.91126\times10^{-11}$ with hopping. Keep this failure. Here is a proposed explanation with a new test that can separate two effects.

## The pole enters the charge reading

Write $S=M^2$, $N=\Pi'(S)$ and $F=F(S,Q)$ for the continuum charge form factor at spacelike transfer $Q^2$. Vary $S$ at fixed bare masses and fixed $Q$ in $F_S=\partial F/\partial S$. Define $d_i$ and $d_f$ as the respective coefficients of $h^4$ in the two external shell displacements $E^2-P^2-S$. With the filter alone predict $d=-A_g P^2/N$. With the added pair hop predict $d=0$.

For a real elastic scalar triangle write its continuum vertex as $(p_f+p_i)^\mu V+q^\mu W$ with $q=p_f-p_i$. The Ward identity gives

$$
(s_f-s_i)V-Q^2 W=\Pi(s_f)-\Pi(s_i),\qquad s_j=p_j^2.
$$

At coincident invariants $V=NF$. Interchanging the legs leaves $V$ symmetric, so the first change of $V/\sqrt{N_fN_i}$ is $F_S(\Delta s_f+\Delta s_i)/2$. The antisymmetric term gives $W/N=(\Delta s_f-\Delta s_i)(F-1)/Q^2$ to first order. Assume that after the filter sets $T_g=0$, the explicit cutoff error of the temporal vertex and residues at fixed invariants is $o(h^4)$. Then

$$
\lim_{h\to0}\frac{F_h-F}{h^4}
=\frac{d_i+d_f}{2} F_S+
\frac{E_f-E_i}{E_f+E_i}\frac{d_f-d_i}{Q^2}(F-1).
$$

For the filter alone the Breit and initial-rest limits should thus satisfy

$$
B_Q=-\frac{A_g Q^2}{4N}F_S,\qquad
D_Q=2\left(1+\frac{Q^2}{4S}\right) B_Q
+\frac{A_g Q^2}{4SN}(1-F).
$$

At equal energies the last effect is invisible. The initial-rest reading tests it. It is also possible to insert the continuum energies in the triangle and normalize with the derivatives at those same energies. That diagnostic is off the finite-pitch pole. Its scaled error should tend to zero in both frames.

## New tests

Keep the original $m_1=0.2,B=0.02,Q=0.5$ as a retrospective check and predict $Q=0.75$ for this pair. Also use $m_1=0.35,0.65$, $m_2=1-m_1$, $B=0.013$ with $Q=0.25,0.75$ in both frames. Calculate $F_S$ independently from continuum Feynman parameters. Compare the six time orderings in decimal arithmetic at $h=1/64,1/128,1/256$ with 32 and 48 nodes per panel. Match $Q^2=(P_f-P_i)^2-(E_f-E_i)^2$ to within $10^{-20}$. For each frame require the final scaled residual to agree within 1% of the absolute predicted filter-only coefficient, and the change of quadrature within 0.1% of that same scale. Apply these scales also to the two zero predictions with hopping and at the continuum energies. Predict the rest-frame expression omitting the antisymmetric term misses the 1% test in at least one new case. Preserve the earlier score unchanged. No moving data enter these coefficients.
