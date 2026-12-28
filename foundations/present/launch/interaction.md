# Can we launch a clock without supplying a moving clock law?

[Protocol](protocol.md) · [Two-layer dynamics](push.py) · [Original readings](launch.json) · [Independent radar reconstruction](radar.md)

## Initial data and exchange

Take the [previous complex clock](../field.md) at rest on both initial layers $t=-h,0$. Units are dimensionless with light speed and the linear matter frequency set to one. The two real components of an additional massless field are written as one complex amplitude $A$. With $\rho=|\psi|^2$ the potential energy density is

$$
V=\tfrac12(\rho-\rho^2+\rho^3)+\tfrac12 g\rho |A|^2 .
$$

Use the usual quadratic time derivatives and gradient coefficients $u^2$ for matter and 1 for the incident field. The interaction costs positive energy for $g>0$. Variation gives

$$
\begin{aligned}
\psi_{tt}-u^2\psi_{xx}+(1-2\rho+3\rho^2+g|A|^2)\psi&=0,\\
A_{tt}-A_{xx}+g\rho A&=0 .
\end{aligned}
$$

With pitch and tick both $h$, apply the [two-layer update](../field.md#give-the-lattice-an-actual-update) to each field with its own local restoring coefficient. Each reads the other at the current site and its own nearest neighbours. No step sees a desired speed or an outgoing shape. The one-way control omits the term $g|A|^2$ in the matter equation while leaving radiation sensitive to the body.

Launch a right-moving packet $A=N\cos^4(\pi y/D)\exp(iky)$ on $|y|<D/2$, zero elsewhere, with $y=x+x_0-t$ and $k=\pi/4$. The original short and long trials use $x_0=48$. The duration scans use $x_0=20+D/2$, which agrees at $D=56$. The continuum pulse energy is

$$
E_{\rm in}=N^2\left(\frac{35Dk^2}{128}+\frac{5\pi^2}{8D}\right).
$$

This follows by integrating the squared derivative of the carrier and envelope. For $D=24,56,112,224,448$ the oscillatory cross term integrates to zero, so a real pulse $\sqrt{2}\operatorname{Re} A$ has the same integrated energy. For two inputs split the energy equally. The full initial account includes the small overlap with the exponential rest tail. The longer pulses are prepared farther away to keep their nearest edge at 20. Both layers always precede the collision.

## What is paid for

The continuum charges follow directly from the equations. With $s_\psi=u$ and $s_A=1$,

$$
E=\int\left[V+\tfrac12\sum_{b=\psi,A}(|b_t|^2+s_b^2|b_x|^2)\right]dx,\quad
P=-\int\sum_{b=\psi,A}\operatorname{Re}(b_t^*b_x)dx,\quad
Q=\int\operatorname{Im}(\psi^*\psi_t)\,dx .
$$

The interaction transfers momentum between the two fields. A real density coupling leaves the matter phase symmetry intact. These formulas are continuum conservation laws. The code checks them using central time derivatives, symmetric bond energies and central spatial momentum. It keeps the resulting finite-grid errors. The transport of radiation outside the body and loss of matter charge from the central region are separate effects.

In the original primary run, $D=56$, $g=10$, $u=1$, $a=0.4$, $E_{\rm in}=0.2$ and $h=1/32$. The late matter momentum is +0.336545 and radiation carries −0.136795. Their sum +0.199751 compares with initial +0.199958. Reflection permits the matter to gain more momentum than the initial beam carried. The radiation ends with energy 0.136806 and the matter with 1.036429. The integrated interaction energy is below $9\times10^{-8}$ at the last tick.

| Pitch | Signed total energy change / initial energy | Signed momentum change / initial energy | Signed charge change / initial charge |
|---|---:|---:|---:|
| 1/8 | −0.0001051 | −0.0027866 | +0.0008140 |
| 1/16 | −0.0000278 | −0.0007034 | +0.0002072 |
| 1/32 | −0.0000070 | −0.0001763 | +0.0000520 |

## Which clock survived?

On the undriven branch with $\omega=\sqrt{1-a^2}$ integrate the profile using $z=\tanh(ax/u)$. The rest charge is $Q=u\omega\operatorname{atanh}(2a)$. Stationarity of $M-\omega Q$ gives $dM=\omega\,dQ$. Integration from the empty limit gives

$$
M=u\left[\left(\frac78-\frac{a^2}2\right)\operatorname{atanh}(2a)+\frac a4\right].
$$

$Q(a)$ increases on $0<a<1/2$. For example, $\operatorname{atanh}(2a)<2a/(1-4a^2)$ implies $Q'>0$. A measured core charge thus selects a unique comparison branch in this family. At each diagnostic cut we compare $\sqrt{E_{\rm matter}^2-u^2P_{\rm matter}^2}$ with $M(Q_{\rm core})$. A partial region can exchange energy, matter and momentum with its exterior. This comparison alone establishes neither exact relaxation nor a bound on all possible final states.

In the primary run total matter charge changes from 1.006757 to 1.006810. Within radius 12 around the extrapolated radar centre only 0.957165 remains. At that cut the matching rest shape has $a=0.388720$ and $\omega=0.921356$. The invariant energy exceeds that reference by 0.000600. The late rate error against the original charge branch is +0.641% using interpolated radar and analytic rest calibration. Using the retained charge reduces it to +0.112%. Moving the cut to 8 or 16 changes that last number to −0.058% or +0.197%. The complementary radiation and exterior matter stay in the objective state.

Width carries a second check. Keep the original absolute intensity threshold while changing the reference branch. The [paired analysis](shape.json) at pitch 1/32 gives these signed width and rate differences relative to each analytic prediction.

| Matter speed | Original branch | Charge within 8 | Charge within 12 | Charge within 16 |
|---|---|---|---|---|
| 1 | −4.998%, +0.641% | +0.800%, −0.058% | −0.765%, +0.112% | −1.500%, +0.197% |
| 0.9 | −4.987%, +0.632% | +0.309%, −0.014% | −0.917%, +0.122% | −1.618%, +0.203% |

The choice of cut affects both comparisons. The [duration study](recovery.md) uses the simulated undriven meter as its rest denominator, so its original discrepancies differ slightly from the analytic ones.

With equal counterpropagating pulses the drift vanishes but the clock runs about 1.11% faster than the undriven clock. This is a direct control against assigning the entire frequency change to motion. The exterior diagnosis can use the full field. The [receiver](radar.md) has to find a different way to notice the change.

The field equations already supply the continuum kinetic symmetry at $u=1$. The incident pulse is prepared externally, the packets are ideal and the test rays have no recoil. The study tests whether the prepared rest state evolves into an adequate moving clock. It does not derive a universal characteristic speed, a complete apparatus or a preferred present.
