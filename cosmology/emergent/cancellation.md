# Can a shared pair agree at the forecast coupling?

The [author forecast](cancellation_forecast.json) was committed at 2ecc55813841f77225de90ea3c94255c743d7920 before this refinement. Its rounded data use length 384. The exact test input is 0.00374. Keep the forecast, the zero of the supplied polynomial, the perturbative prediction and any numerical root distinct. G is a stationary energy contrast.

Use ten charge types Q/4 = 0.40, 0.45, …, 0.85 in each of 45 co-located configurations, at lengths 128, 256, 384 and 512. These comparisons share inputs. Each pair sources its own scalar field. This differs from ten clocks present at once. Keep the previous two-sector law. For each configuration use integral collocation at orders 112 and 160 with order 208 for the primary pair. Keep the entire knot list, missing roots, failures and root-count disagreements. Bracket sign changes between successive positive trial loads from 0.001 through 1. This cannot exclude additional or tangent roots. Retain clock signs only when larger than four times the final order change with floor 10⁻¹³.

## Analytic expansion without fitting

Let \(a=Q/4,\ x\in[0,H]\) with \(H=L/2\), and \(\mu=\Omega/c_s\). Eliminate the scalar by the Neumann Green operator with kernel

\[
 K(x,y)=-\mu\,\frac{\cosh(\mu\min(x,y))\cosh(\mu(H-\max(x,y)))}{\sinh(\mu H)} .
\]

Write \(h=\lambda K\sum_i2(A_i^2-B_i^2)\). With \(R_i=A_i^2+B_i^2\), the equations for the real and imaginary parts are \(A'_i=-(1+b+h+R_i+\omega_i)B_i,\ B'_i=(\omega_i+R_i-1-b-h)A_i\). Set both endpoint B values to zero, enforce \(\int R_i\,dx=a_i\) on the half interval and integrate the equations from zero. The energy is \(\sum_i\omega_i Q_i+\int_{\rm ring}\sum_i R_i^2-\tfrac12\int_{\rm ring}h S\) where \(S=\sum_i 2(A_i^2-B_i^2)\). The scalar charge is \(\int S\). The integration matrix uses Chebyshev polynomials on a mapped coordinate concentrated near the centre. Split the Green integral at x before quadrature.

For the resulting residual \(F(Y,\lambda,b)=0\), \(Y=(A_i,B_i,\omega_i)_i\), let \(J=F_Y(Y_{00},0,0)\). Assume a regular smooth local solution. Expand in powers \(\lambda^i b^j\) and compute the five nonconstant coefficients up through (2,1) in order of increasing total degree. Each solves \(JY_{ij}=-[\lambda^i b^j]F\) with the unknown coefficient set to zero on the right. All products use convolution. If \(w_i=[\lambda^i]\omega(\lambda,0)\), \(u_i=[\lambda^i b]\omega\), then

\[
 t_0=u_0/w_0,\quad t_1=(u_1-w_1t_0)/w_0,\quad
 t_2=(u_2-w_1t_1-w_2t_0)/w_0.
\]

Subtract clock one's t values from clock two's. This derives the linear and quadratic terms from the field equation with one linearized operator. Their numerical evaluation uses spatial quadrature. Separately solve the full nonlinear equations at each load and solve \(F_Y Y_b=-F_b\) there. No difference of two nearly identical frequencies across finite background increments is required. Check the original zero-load soliton, the Green operator, clock exchange, the earlier finite-field response and the independent linear coefficient.
