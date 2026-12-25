# Weak-drive sign discrimination in the two-component Hamiltonian system

*Status: Blinded, AI-internal mathematical review. Paper-and-pencil derivation only. No external review or novelty claim.*

Assume real parameters, a common stationary soliton, smooth parameter dependence and a fixed observation interval. Write
\[
\Delta=(q,q_t)_{S=+1}-(q,q_t)_{S=-1}
\]
at a fixed detector \(x_d\).

## 1. Main result

At the prescribed initial angle \(\phi=\pi/2\), the earliest possible sign difference is
\[
\boxed{\Delta=2g^3A^5\,\mathcal C_b
          +O(|g|^5|A|^7).}
\]

The coefficient has the structure
\[
\boxed{\mathcal C_b
 =k^6(\lambda_1-\lambda_2)
   \bigl(\mathcal C_{\rm fixed}+b\,\mathcal C_{\rm ref}\bigr),}
\]
where the remaining factors can depend smoothly on \(k^2\), the interactions, the soliton, the preparation and the detector.

The fifth-order term is attainable for both reference choices. Its value can vanish for particular inputs or observations. Equal component interactions give an exact obstruction at every drive strength.

## 2. Reduction to a signed coupling

Put
\[
D_S=\operatorname{diag}(e^{-iS\pi/4},e^{iS\pi/4}),
\quad (u,v)=D_S(U,V),\quad \theta=\phi-\pi/2.
\]
Both signs now have the same initial spinor \(a=(1,1)^T/\sqrt2\). Direct multiplication gives
\[
D_S^\dagger B D_S=S C(\theta),\qquad
C(\theta)=\sigma_y\cos\theta-\sigma_x\sin\theta.
\]
Define
\[
T=-2\operatorname{Im}(U^\dagger C V),\qquad
\alpha=Sg,\qquad (f,q)=A(F,P).
\]
Thus \(R=ST\). The matter equations contain the signed drive
\[
h=\alpha A^2F^2,\qquad
\theta_{tt}=-b h\,\partial_\theta T.
\]
The scalar equations become
\[
\mathcal L(F,P)=(-2\alpha FT,0),
\]
with
\[
\mathcal L(F,P)=
\begin{pmatrix}
F_{tt}-F_{xx}+\Omega^2F+kP\\
P_{tt}+\omega^2P+kF
\end{pmatrix}.
\]

At zero drive write the stationary matter solution as
\[
(U_0,V_0)=a e^{-i\nu t}(W,\bar W),\qquad \rho=|W|^2.
\]
The stationary continuity equation gives
\[
\rho_x=2\operatorname{Im}(\bar W^2).
\]
Consequently, for an initial angle offset \(\theta(0)=\delta\),
\[
T_0=\rho_x\sin\delta.
\]
In particular, \(T_0=0\) at alignment.

## 3. Order counting and coefficient recursion

Let \((F_0,P_0)\) solve the homogeneous scalar equations with \(P_0(0)=Q\) and all remaining initial data zero. Let \(\Gamma(s)\) denote the detector pair \((P,P_t)\) obtained by solving
\[
\mathcal L(F,P)=(s,0)
\]
with zero initial data.

Prescribe an independent matter drive \(h=\epsilon H\), and expand in ordinary Taylor coefficients
\[
(U,V,\theta,T)=\sum_{n\geq0}\epsilon^n
 (U_n,V_n,\theta_n,T_n).
\]
The response \(T_n[H]\) is homogeneous of degree \(n\) in \(H\).

At alignment the scalar source therefore begins as
\[
-2\alpha FT
=-2\alpha^2A^2F T_1[F^2]
 -2\alpha^3A^4F T_2[F^2]+\cdots .
\]
The first term is sign-even. Its first feedback through \(F\) is also sign-even. The second term supplies the first possible sign-odd contribution, giving
\[
\boxed{\mathcal C_b
=\Gamma\!\left(-2F_0T_2[F_0^2]\right).}
\]

This also explains the exact cubic dependence on \(g\) of the fifth-order coefficient. Since \(F_0\) carries one factor of \(k\), \(T_2[F_0^2]\) carries four and the transfer through \(\Gamma\) carries another, the coefficient contains \(k^6\).

### Independent recursion

Set \(H=F_0^2\), \(D_\pm=\partial_t\pm\partial_x\), and define
\[
\Lambda=\operatorname{diag}(\lambda_jJ_j),\quad
M=\|V\|^2I+\Lambda,\quad N=\|U\|^2I-\Lambda.
\]
For \(n=1,2\), solve with zero perturbation data
\[
\begin{aligned}
D_+U_n&=-iV_n+i[MU]_n+H[CV]_{n-1},\\
D_-V_n&=-iU_n+i[NV]_n-H[CU]_{n-1},\\
\partial_t^2\theta_n
 &=-bH[-2\operatorname{Im}(U^\dagger C'V)]_{n-1},\\
T_n&=-2\operatorname{Im}[U^\dagger CV]_n.
\end{aligned}
\]
Here brackets denote coefficient extraction, including all conjugate-product convolutions. Each matter solve is linear in its current-order unknowns.

At alignment,
\[
C_0=\sigma_y,\quad C_1=-\theta_1\sigma_x,\quad
C_2=-\theta_2\sigma_x-\tfrac12\theta_1^2\sigma_y.
\]
In particular,
\[
\theta_1=-b\rho_x\int_0^t(t-s)H(s,x)\,ds.
\]

The first matter perturbation is independent of \(b\). The potentially quadratic reference contribution to \(T_2\) vanishes because \(a^\dagger\sigma_y a=0\). Hence \(T_2\) is affine in \(b\). A dynamical reference can change the coefficient without lowering the drive order.

## 4. Exact symmetry obstructions

**Component exchange.** With \(X=\sigma_x\),
\[
X B(\phi)X=B(\pi-\phi).
\]
Exchanging both matter components, exchanging \(\lambda_1,\lambda_2\), and sending \((\phi,\ell)\mapsto(\pi-\phi,-\ell)\) reverses \(S\) while preserving the scalar record. Therefore
\[
\Delta(\lambda_1,\lambda_2,\delta)
=-\Delta(\lambda_2,\lambda_1,-\delta).
\]
At alignment,
\[
\boxed{\lambda_1=\lambda_2\ \Longrightarrow\ \Delta=0}
\]
exactly, including nonlinear feedback and either reference choice.

Smoothness supplies the factor \(\lambda_1-\lambda_2\). At fixed mean interaction, the remaining coefficient is even in the interaction contrast. Unequal interactions permit discrimination but do not guarantee it.

**Spatial reflection.** In the rephased system, reflection about \(x_d\) combined with \(U\leftrightarrow V\) reverses the signed coupling. If the stationary pair is invariant under this operation up to a common phase, and \(Q\) is reflection-even, then
\[
\Delta(x_d,t)=0
\]
for arbitrary component interactions. This obstruction also survives a uniform angle offset.

**Time reversal.** At alignment the original equations admit
\[
(u,v,\phi,\ell)(t)\mapsto
(\bar v,\bar u,\pi-\phi,\ell)(-t),
\]
with the scalar fields time-reversed. This exchanges the preparations. Thus \(\Delta q\) is odd in time and \(\Delta q_t\) is even wherever the reversed solution exists.

## 5. Is fifth order actually attainable?

A local Taylor calculation distinguishes an allowed power from a forced cancellation.

Take a detector with \(\rho>0\), \(\rho_x\ne0\), and write
\[
H=F_0^2=p(x)t^4+O(t^6),\qquad
p=\frac{k^2Q^2}{4},\quad
r=\frac{\bar W}{W},\quad s=\operatorname{Im}r.
\]
Choose \(p_x(x_d)=0\) and vary \(p_{xx}(x_d)\), keeping \(p(x_d)>0\) fixed. The curvature-dependent part of the second response is
\[
\boxed{
[t^{13}]T_2
=-\frac{4(\lambda_1-\lambda_2)\rho^2s}{45045}
\,p\,p_{xx}
+\text{terms independent of }p_{xx}.}
\]

A derivation of this local check follows. Two direct drive insertions cost ten powers of time. Interaction antisymmetry requires at least one interaction insertion, costing another power. Two spatial derivatives cost two more. Consequently the curvature term at order thirteen requires only transport, two direct drives and one interaction insertion. Reference motion costs an additional time power and cannot enter this particular term.

Define
\[
I_\pm Z=\int_0^t Z(\tau,x\mp(t-\tau))\,d\tau,\quad
\Sigma=I_++I_-,\quad D=I_+-I_-,\quad L=DH .
\]
For this derivative count one may freeze the background locally. The first drive perturbations of the two component amplitudes relative to their background values are
\[
-i\eta r I_+H,\qquad i\eta\bar r I_-H,
\quad \eta=\pm1.
\]
Their induced currents, before the interaction insertion, are
\[
J_\eta=\rho\bigl(\epsilon\eta sL+
\epsilon^2\Sigma(HL)\bigr)+O(\epsilon^3).
\]
Inserting these currents once into the matter equations and forming \(T_2\) gives the relevant transport expression
\[
(\lambda_1-\lambda_2)\rho^2s
\left\{L\Sigma L+
D\bigl[\Sigma(HL)-H\Sigma L\bigr]\right\}.
\]
Now
\[
L=-\frac{p_x}{15}t^6+O(t^8),\qquad
\Sigma(HL)-H\Sigma L
=\frac{8pp_x}{1155}t^{11}+O(t^{13}),
\]
which yields the displayed curvature coefficient.

The order-eleven contribution vanishes with zero transport derivatives, and order twelve vanishes by time reversal. The scalar propagation then gives
\[
[t^{19}]\mathcal C_{b,q}
=-\frac{k^2Q}{16\cdot17\cdot18\cdot19}
[t^{13}]T_2.
\]

Thus different admissible preparation curvatures cannot all give a zero fifth-order coefficient when \(kQ\rho_x(\lambda_1-\lambda_2)\ne0\). This establishes attainability for either \(b\). It leaves the coefficient of any particular prescribed experiment to be evaluated.

## 6. Sensitivity to angular misalignment

For a small uniform offset \(\delta\), the background already supplies \(T_0=\rho_x\sin\delta\). Define
\[
\mathcal D=\Gamma(-2F_0\rho_x).
\]
In the joint small-\(A\), small-\(\delta\) limit at bounded coupling,
\[
\boxed{\Delta
=2Ag\delta\,\mathcal D
 +2A^5g^3\,\mathcal C_b
 +o\!\left(|Ag\delta|+|A^5g^3|\right).}
\]

The offset contribution is linear in drive amplitude and carries \(k^2\). It is present even with equal interactions. For nonzero detector coefficients, comparable magnitudes occur around
\[
|\delta|_{\rm cross}
\sim g^2 A^4
\frac{\|\mathcal C_b\|}{\|\mathcal D\|}.
\]
Near equal interactions this scale also shrinks proportionally to the interaction contrast, unless an additional cancellation occurs.

**Conclusion.** Exact alignment protects the sign comparison through cubic order in drive amplitude. Unequal interactions allow a fifth-order signal, with cubic coupling dependence. A small angular error generically introduces a much larger first-order signal. Reflection symmetry, detector zeros and cancellations between reference contributions remain possible counterexamples. All expansions concern fixed observation times and provide no uniform long-time or detectability guarantee.