# Can the second moment predict the residual of the screening law?

[Forecast](order_forecast.md) · [First correction](collective_law.md). Before solving the three longer ranges we propose the following signed coefficient. Keep the two ring sizes distinct and the isolated estimate separate from the pressure-corrected one.

Let \(S=\int f,\ I=\int x^2 f\) for the actual mass source f, \(Z=\mu H,\ c=\coth Z,\ F=1-2Z/\sinh(2Z)\). Set \(A=\int f\cosh(\mu x)\) and \(t=\epsilon-\lambda c A/2\). The symmetric kernel splits into a homogeneous cosh product and a term proportional to \(\sinh(\mu |x-y|)\). The latter starts with a distance kernel of order \(\mu\), invariant under a common mass dilation. The next term is cubic. At fixed t, the local mass exponent is therefore a uniform t plus this distance self-field and a prescribed curvature \(p x^2,\ p=\mu^2 t/2\), through second order.

Assume a differentiable constrained stationary branch with enough uniform moment and derivative control to expand the kernel and vary the energy. Treat p as independent initially. The reduced on-shell energy of the core with its distance interaction has the expansion \(e^t E_*(\mu)+p e^{-t} I_0+O(\mu^3)\), where \(I_0\) is the sum of the bare second moments. The distance term scales with the same weight as the core even after profile relaxation. Differentiating at fixed p gives S. Differentiating in charge gives the frequencies. After inserting p, \(I=e^{-t}I_0+O(\mu)\), and
\[
 A=S+\mu^2 I/2+O(\mu^4),\quad A_t=A+\tfrac12\mu^2(2t-3)I+O(\mu^3),\quad
 \partial_t\log\omega_i=1+\mu^2(1-2t)e^{-2t}K_i+O(\mu^3).
\]
Here \(A_t\) and the last derivative follow p along the imposed curvature. For the passive ratio the squared periodic Green kernel gives \(2P_h=\lambda[(c+Z\,{\rm csch}^2 Z)S^2+\mu^2(-c+Z\,{\rm csch}^2 Z)SI]/4+O(\mu^3)\) by differentiating at fixed physical H and coupling. Add the seam term \(2B=-\lambda Z A^2/(2\sinh^2 Z)\). Hence
\[
 M/A=1+F\lambda c A/4-\mu^2 I/(2A)-\lambda c\mu^2 I/2+O(\mu^3).
\]
Compare \(C_i=(\partial_t\log\omega_i)/(1+\lambda c A_t/2)\) with \(C_R=[1+2(M/A-1)/F]^{-1}\). With \(w=W(\lambda c E_0/2),\ C_0=1/(1+w)\), the forecast is
\[
 \frac{C_i-C_R}{\mu^2}= e^{2w}\left[(1+2w)C_0 K_i+
 C_0^2\frac{I_0}{E_0}\left(\frac{w(3+2w)}2-\frac{1+2w}{F}\right)\right]+O(\mu).
\]
The reported scale coefficient includes \(\mu_1^2=(\pi/96)^2\). It contains a total moment and a charge derivative. Even if this formula holds the maximum depends on the selected set. At fixed Z the uncorrected conversion can eventually be limited by pressure.
