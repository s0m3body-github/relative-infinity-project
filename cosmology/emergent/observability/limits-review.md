# Blinded mathematical review

*AI-internal, independent paper-and-pencil analysis. No external review or novelty claim.*

## 1. Weak-drive discrimination

Write \(\Delta q=q_+-q_-\), and similarly for velocity. Assume real couplings, smooth parameter dependence on a fixed time interval, and sign-independent boundary conditions.

Set \(Z=\operatorname{diag}(1,-1)\), \(\delta=\phi-\pi/2\), and use the orthonormal component basis
\[
(c_S,SZc_S).
\]
In this basis,
\[
B=-\sigma_y\cos\delta-S\sigma_z\sin\delta.
\]
Writing \(\bar\lambda=(\lambda_1+\lambda_2)/2\), \(h=(\lambda_1-\lambda_2)/2\), and \(J_{1,2}=(D\pm SC)/2\), the interaction matrix becomes
\[
\tfrac12[(\bar\lambda D+ShC)I+
(\bar\lambda C+ShD)\sigma_x].
\]

Initially \(D=C=0\). Introduce \(f=AF,\ q=AP\) and \(\epsilon=gA^2\). The transverse matter perturbation starts at order \(\epsilon\). At first order the longitudinal perturbation is odd in \(Sh\), while the transverse perturbation is even. Since \(B\) is initially off-diagonal, the first-order \(R\) is sign-independent.

For the moving reference, use \(\theta=S\delta,\ L=S\ell\). Its equations then have no additional explicit sign dependence. The first angular displacement is order \(\epsilon\) and sign-independent in these coordinates.

Consequently, for **both fixed and moving references**, the earliest allowed difference is
\[
\boxed{\Delta(q,q_t)=O(g^3A^5).}
\]
The coefficient is odd in \(h\), hence locally \(O(h)\). Equal interactions give exact indistinguishability by component interchange and angular reflection.

An initial common angular offset \(\eta\) permits
\[
R^{(0)}=2S\sin\eta\,\Im(\overline W^{\,2}),
\qquad
\Delta(q,q_t)=O(gA\eta).
\]
Thus offsets of order \(g^2A^4\) can compete with the nominal signal.

These are allowed orders only. Spatial reflection combined with propagation-direction interchange and \(Z\) gives another exact obstruction at a symmetry-centred detector for reflection-compatible solitons and even driving profiles.

## 2. Rotors

Let \(\mu=II_p/(I+I_p)\), \(x=\phi-\psi\), \(v=\dot x\), and
\[
a=\pi/4,\quad d=\pi/256,\quad r=\pi/8,\quad T=24.
\]
Relative Hamiltonian flow preserves \(dx\,dv\). Successful release states satisfy
\[
|x|\le r,\qquad |x+Tv|\le r.
\]
Their parallelogram has area \(4r^2/T\), giving the sharp geometric ceiling
\[
\boxed{P\le r^2/(Tad)=2/3.}
\]

At saturation the entire parallelogram is uniformly occupied. Its mean squared velocity is \(2r^2/(3T^2)\). Conservation of total angular momentum and zero endpoint potential therefore require mean supplied work
\[
\boxed{\langle W\rangle\ge
\frac{\mu}{2}\left[\frac23\frac{2r^2}{3T^2}
-\frac{d^2}{3}\right]
=\frac{37}{162}\mu d^2>0.}
\]

This lower bound discards unsuccessful states’ kinetic energy. Area alone does not establish pulse attainability.

A dynamical controller preserves full phase volume, but projected rotor area can contract through controller correlations. The ceiling then requires additional assumptions. Energy supplied by the controller remains part of the mechanical accounting.