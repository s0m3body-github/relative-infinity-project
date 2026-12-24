# Clock and mechanical screening from one scalar load

Technical appendix to [Reciprocal Matter and Emergent Geometry](reciprocal_geometry.md) · [Forecasts](collective_forecast.md) · [Extended-wave comparison](collective_results.json)

## 1. Which two responses are being compared?

Let \(Q_i=4a_i\), \(E_0=\sum_i 4\sin a_i\). All clocks here are independent matter species with a common scalar. Use the same incoming scalar amplitude \(\epsilon\) at the empty centre as in the [distant-source experiment](remote_source.md). At \(\epsilon=0\) define \(A=\partial_\epsilon E\) including source work, \(M=\partial_v P|_{v=0}\), \(R=A/M\), and \(C_i=\partial_\epsilon\ln\omega_i\). The charges are fixed. Absolute frequency offsets do not enter these derivatives. A local comparison of two clocks in the assembly reads \(C_j-C_i\). The environmental response of one of them with respect to the calibrated incident field is a different observable.

Let \(\mu\) be the inverse scalar range and \(\alpha=\lambda\mu\). For a half-ring of length H set \(Z=\mu H,\ c=\coth Z,\ F_Z=1-2Z/\sinh(2Z)\). In the limit where the scalar is constant over a localized core, the log mass there is \(\ell=\epsilon-w\) with
\[
 w=(\lambda c/2) E_0 e^\ell,\qquad
 w=W((\lambda c/2) E_0 e^\epsilon),\qquad \ell_\epsilon=(1+w)^{-1}.
\]
There is a unique positive root since \(w e^w\) increases on the positive half-line. The clock rates are \(e^\ell\cos a_i\). The [field energy and pressure](reciprocal_geometry.md#6-does-the-dynamical-field-supply-the-same-response) give \(M/A=1+F_Z w/2\) in this limit. Consequently
\[
 \frac{1}{C_i}-1=\frac{2}{F_Z}\left(\frac1R-1\right).
\]
On the line \(F_Z\to1\), giving the author's \(C=R/(2-R)\). For weak screening, \((1-C)/(1-R)=2/(2-R)\to2\) in that order of limits. A finite range taken before the weak-load limit can introduce a spatial sampling term even at zero load.

## 2. Why the conversion can be more accurate than either leading prediction

The following is a first-order expansion on a smooth localized stationary branch. Assume bounded moments through the order required by the kernel expansion, smooth dependence on incident amplitude and charge, and an \(O(\mu^2)\) remainder also after the indicated mixed derivatives. Uniform control of this expansion over all charges is open.

In the core the periodic inverse of \(-\partial_x^2+\mu^2\), multiplied by \(\alpha\), is
\[
 {\cal G}_\mu(x-y)=\frac{\lambda}{2}
    [\coth Z-\mu|x-y|+O(\mu^2|x-y|^2)] .
\]
The remote incident mode \(\epsilon\cosh(\mu x)\) has no first-order spatial correction. Subtract the empty external solution and its energy. If f is the material mass source, the induced field is \(-{\cal G}_\mu f\). Varying the kernel in the stationary energy gives \(-\langle f,\delta{\cal G}\,f\rangle/2\) at fixed charges. This follows by varying the inverse in the quadratic self-field energy and using stationarity. One can first interpolate between two positive kernels and then take the localized limit to avoid inverting the rank-one limiting kernel.

Let \(\rho_0\) be the sum of bare unit-mass sources and put
\[
 D=\frac14\iint \rho_0(x)\rho_0(y)|x-y|\,dx\,dy.
\]
At leading order \(f=e^{2\ell}\rho_0(e^\ell x)\). The distance integral therefore acquires one factor \(e^\ell\). The stationary energy shift is
\[
 \delta E=\lambda\mu e^\ell D+O(\mu^2).
\]
Use \(E_{0,i}=\partial_{Q_i}E_0=\cos a_i,\ D_i=\partial_{Q_i}D\), and write \(C_0=1/(1+w)\). Differentiating first in charge gives
\[
 \delta\ln\omega_i
 =\lambda\mu\left(\frac{D_i}{E_{0,i}}-\frac{D}{E_0}w C_0\right)+O(\mu^2).
\]
The first term depends on the species but is independent of the incident amplitude. Since \(w_\epsilon=w C_0\), the calibrated sensitivity becomes
\[
 \boxed{C_i=C_0-\lambda\mu\,\frac{D}{E_0} w C_0^3+O(\mu^2).}
\]
Every species has the same first correction. The log ratio of two clocks in the assembly loses this correction.

Independently \(A=E_0 e^\ell[1+\lambda\mu(D/E_0)C_0]+O(\mu^2)\) follows by differentiating in incident amplitude. The unweighted source \(S_0=A+O(\mu^2)\). The full scalar potential term satisfies \(U=(\lambda/4)(c+Z\,\mathrm{csch}^2 Z)S_0^2+O(\mu^2)\). To see this, differentiate the periodic Green kernel with respect to \(\mu^2\) at **fixed H and fixed coupling** to obtain the kernel for its square, then substitute \(\alpha=\lambda\mu\). The term linear in distance in the unscaled Green function is independent of \(\mu\) and drops out. The exact seam identity gives \(B=-\lambda Z A^2/(4\sinh^2 Z)\) up to the material tail. Thus \(M=S_0+U+2B\) implies
\[
 F_Z^{-1}(1/R-1)=\tfrac14\lambda c S_0+O(\mu^2).
\]
Substitution reproduces the same first correction as the frequency derivative. This explains the conditional order \(O(\mu^2)\) for the residual of the boundary-corrected conversion even when the separate Lambert W predictions each have order \(\mu\) errors. On the infinite line the same result follows from the [exponential convolution](reciprocal_geometry.md#an-obstruction-on-the-line-without-a-core-profile-ansatz).

## 3. Numerical comparisons

The [original inputs](common_probe.py) fix \(\lambda=0.001,0.05,0.15\), confirming the author's inferred strong load. The [new calculation](collective.md) reuses 224 archived weak and strong source calculations, fills in the missing middle load for this probe and adds three reserved assemblies. The following maxima are over the original seven compositions at each of the three loads with \(Z=4\pi\). Each row uses the actual signed response of every constituent before taking maxima.

| Range multiplier | Leading clock error | After the first distance correction | From measured R with boundary correction |
|---:|---:|---:|---:|
| 1 | 0.004419 | 0.003265 | 0.008621 |
| 8 | 2.09 × 10⁻⁴ | 6.08 × 10⁻⁵ | 1.48 × 10⁻⁴ |
| 32 | 4.22 × 10⁻⁵ | 5.14 × 10⁻⁶ | 9.60 × 10⁻⁶ |
| 64 | 1.99 × 10⁻⁵ | 1.36 × 10⁻⁶ | 2.41 × 10⁻⁶ |
| 128 | 9.66 × 10⁻⁶ | 3.49 × 10⁻⁷ | 6.06 × 10⁻⁷ |
| 256 | 4.79 × 10⁻⁶ | 8.86 × 10⁻⁸ | 1.52 × 10⁻⁷ |

At 256× the largest change between spectral orders 176 and 240 in C is \(5.92\times10^{-14}\). The isolated conversion gives essentially the same maximum, \(1.517\times10^{-7}\). At the weak load 0.001 the measured \((1-C)/(1-R)\) ranges from 1.99699 to 1.99956. At the original range it varies from −4.04 to +18.56. The conversion is a long-range result.

| Assembly at load 0.15 | Predicted C | Computed C at 256× | Predicted R | Computed R at 256× |
|---|---:|---:|---:|---:|
| XX | 0.83843449 | 0.83843019 | 0.91211788 | 0.91211544 |
| YY | 0.71894230 | 0.71893844 | 0.83649382 | 0.83649126 |
| XXY | 0.73346759 | 0.73345978, 0.73345984 | 0.84624321 | 0.84623813 |

X denotes 0.40 and Y denotes 1.29877495384. Each copy carries its own nonlinearity. The three forecast rows were frozen before the solves. The two X rates in the triple coincide to the displayed precision. Both of its clock errors decrease by about twofold in the final doubling, and the conversion errors by about fourfold. The computations support convergence to the limiting predictions. They leave measurable finite-range corrections.

## 4. Sharing a field at a finite separation

Let X and Y be held at charge centres separated by d. Write \(\delta=\mu d,\ q=e^{-\delta},\ z_i=2\lambda\sin a_i\). With two disjoint narrow cores define positive loads \(x_i\). When the incident field has the same value at both empty centres the leading equations are
\[
 \log(x_i/z_i)+x_i+q x_j=\epsilon .
\]
These have a unique positive solution. In fact they minimize the strictly convex function
\[
 \sum_i x_i[\log(x_i/z_i)-1-\epsilon]+\tfrac12(x_X^2+x_Y^2+2q x_X x_Y).
\]
It grows at infinity, its inward derivative at a vanishing component is negative infinite, and its Hessian is a positive diagonal matrix plus the positive semidefinite interaction matrix for \(0\le q\le1\). This argument concerns the reduced system. It supplies no uniqueness theorem for the supported nonlinear field equations.

Because \(\partial_\epsilon x_i=x_i C_i\), differentiation gives \((I+K\,\mathrm{diag}(x))C=\mathbf 1\) with unit diagonal and off-diagonal q in K. Thus
\[
 C_X-C_Y=\frac{(1-q)(x_Y-x_X)}
 {(1+x_X)(1+x_Y)-q^2x_Xx_Y}.
\]
At zero scaled gap the loads partition \(w=W(z_X+z_Y)\) in proportion to z. Hence the right derivative of the contrast is
\[
 \frac{w}{1+w}\frac{z_Y-z_X}{z_Y+z_X}=0.0980149972\ldots
\]
at the selected load. The order of limits matters. The cores remain physically separated as their distance becomes small compared to the scalar range.

The [two-patch calculation](sharing.md) imposes individual charge and first-moment constraints and measures the two phase rates. A separate [linearized solve](sharing_tangent.md) varies both supports as well as the fields, frequencies and normalization. At \(\delta=\log 2\) and 256×, it gives \(C_X=0.8338022362,\ C_Y=0.7865688910\). The signed difference +0.0472333451 compares with the reduced +0.0472332634. The earlier finite increments give +0.0472337582. Swapping the angles reverses the sign and the identical-angle comparison is zero. At \(\delta=12\) the finite-increment comparison gives +0.09161793. The isolated prediction was +0.091618.

| Scaled separation | Largest-scale contrast divided by scaled separation | After extrapolating range and gap |
|---:|---:|---:|
| 1/128 | 0.09757330 | 0.09801194 |
| 1/512 | 0.09790428 | 0.09801480 |
| 1/1024 | 0.09795961 | 0.09801494 |
| 1/2048 | 0.09798729 | 0.09801497 |

The last row has changes \(3.71\times10^{-7}\) with tolerance and \(5.94\times10^{-7}\) with patch size in the slope, larger than its final discrepancy from the prediction. The result supports approximately 0.098015. The extra digits describe the extrapolation. The [audited record](collective_audit_results.json) uses the actual multipliers in the optional extrapolation of the half-sharing case. The [first reduction](sharing_tangent_results.json) incorrectly treated 8, 64 and 256 as consecutive doublings in that auxiliary column. All raw derivatives and all small-gap columns are unchanged.

### Why the independent stress check matters

The [initial run](sharing_first_results.json) used the source bilinear in the nonlinear intensity. It gave a plausible half-sharing contrast but a 13.79% stress imbalance at scale 8. The physical intensity is \(A^2+B^2\), whereas the scalar bilinear contains \(A^2-B^2\). After correction the same support imbalance is \(1.54\times10^{-10}\). The [corrected run](sharing_results.json) still had close-branch losses and one large material tail. [Continuation and a second seed](collective_checks.md) restored 32 cases without changing the controls. Both methods agree to within \(1.75\times10^{-7}\) in the individual responses. The supported equilibrium and the released trajectory are different experiments.
