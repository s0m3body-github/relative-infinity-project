# Must supply and demand have a fixed sum?

22 December 2026 · [Results and limits](README.md) · [Stellar solver](balance.py) · [Controls](test_balance.py)

Hajduch's proposal concerns the **rate** at which a locality can perform physical changes. A bound on a rate does not bound the total number of changes. Consider a stationary equilibrium, measured against a reference clock far from a spherical body. Use the same coordinate label for the source, the carrier and the observer. The following continuum model asks which stationary quantities a microscopic update would have to produce. It assumes neither a measured speed for the global label nor a prescription for evolving the field in time.

## Separate what the clock measures from what holds it together

Work in isotropic coordinates with $G=c=1$. Write the positive supply and demand factors as $\chi=C-D$ and $\psi=C+D$. Normalize $C\to1,\ D\to0$ at infinity. The [earlier one-transfer model](../../gravity/compact_binary/strong_fall/support/derivation.md) imposes $C=1$ everywhere and $D=u/2$. Here allow the **mean** $C$ to respond to matter as well as the **difference** $2D$. This is an extra constitutive assumption. Either factor could in principle be encoded with another physical variable.

The clock reads the ratio $f=\chi/\psi$. Assume the material tension is the pair product $T=\chi\psi$. The same trapped-mode energy $s/L+TL$ has minimum $2f$ by the earlier energy-matching hypothesis. Then

$$
h=T/f=\psi^2,\qquad s=f/h=\chi/\psi^3.
$$

Here $h$ converts a coordinate length to a proper length and $s$ is the coordinate speed of a ray. The speed read with the local rod and clock is $hs/f=1$. An equal fractional change of supply and demand at the same place leaves $f$ unchanged while changing the ruler. This is why a clock ratio alone can hide a change relevant to gravity.

For a short wave packet use the continuum dispersion $E^2=m^2 f^2+s^2|\mathbf p|^2$. The [earlier directional exchange](../../gravity/material_universality/exchange_clock/derivation.md) motivates its one-dimensional limit. The universal isotropic matter law, coherent phase and the conversion from energy to frequency remain inputs. Hamiltonian velocity $\mathbf v=\partial_{\mathbf p}E$ and the derivative of phase with respect to a weak rest-mass tag give

$$
\partial_m E=\frac{E-\mathbf p\cdot\mathbf v}{m}
=f\sqrt{1-|\mathbf v|^2/s^2}.
$$

Thus with $v_{\rm local}=|\mathbf v|/s$ the local phase ratio is $\sqrt{1-v_{\rm local}^2}$ and a massless ray travels at $s$. This is a shared rule for propagation, emission and a clock, conditional on the dispersion. A physical measurement also needs the emission event, the path to the detector and its response. A common reparametrization of all histories cannot change a count between fixed events.

## One proposed stationary work functional

Let $\nu$ be conserved particle count per coordinate volume, $n=\nu/\psi^6$ the proper density, $\epsilon(n)$ the material energy density and $P=n\epsilon'(n)-\epsilon$. For constant $\kappa\ne0$ take

$$
W=\int\left[\chi\psi^5\epsilon(n)
 +\frac{|\nabla D|^2-\kappa^{-1}|\nabla C|^2}{2\pi}\right]d^3x .
$$

At $\kappa=0$ freeze $C=1$ and omit its gradient. This exactly recovers the earlier positive scalar work $|\nabla u|^2/(8\pi)$ and original pair support. The choice of two gradients with constant coefficients, exchange symmetry of their quadratic part, minimal material coupling and the absence of other field costs restrict the class being tested. We did not deduce this choice from capacity alone. The normalization of the difference term fixes the dilute Newtonian attraction.

At fixed coordinate particle count the matter derivatives with respect to $\chi$ and $\psi$ are $a=\psi^5\epsilon$ and $-b=-\chi\psi^4(\epsilon+6P)$. Define $A=(a+b)/2$ and $B=(a-b)/2$. The two stationary equations and the material condition at fixed total count are

$$
\Delta D=-2\pi A,\qquad \Delta C=-2\pi\kappa B,\qquad f\epsilon'(n)=\mathrm{constant}.
$$

At the regular centre both derivatives vanish. Outside a sphere the solutions are $D=Q/(2r)$ and $C=1+\kappa V/(2r)$ where $Q=\int A\,d^3x$ and $V=\int B\,d^3x$. The leading distant clock shift is $-Q/r$. A dilute external source changes $D$ at first order and leaves the mean unchanged to that order. The energy response of an equilibrium test body to its uniform external difference is $-2Q\,\delta D$. The timing comparison assumes the common boost and whole-energy inertia of the [earlier stress calculation](../../gravity/compact_binary/strong_fall/support/elastic/README.md#transported-inertia), weak orbital calibration and the same dilute external source. A source with a sizable independent mean-field charge would introduce a second coupling. No complete three-body motion has been derived.

## A condition independent of a star's detailed composition

Scale the material distribution and fields by a uniform spatial dilation at fixed particle count, with both fields fixed at infinity. Gradient work scales linearly. The derivative of the material term is $-3\int \chi\psi^5P\,d^3x$. At stationarity the gradient work is $+3\int \chi\psi^5P\,d^3x$. Including the vacuum exterior gives

$$
 W=\int \chi\psi^5(\epsilon+3P)\,d^3x
   =\int(CA-DB)\,d^3x .
$$

In this equation the pressure contribution to transported matter inertia and the direction-averaged gradient stress have been included through the virial relation. Neglecting external support or omitting the exterior field changes this test. By reciprocity of the two decaying fields, $\int(C-1)A\,d^3x=\kappa\int DB\,d^3x$. Consequently

$$
\boxed{W-Q=(\kappa-1)\int D B\,d^3x .}
$$

The solver integrates the work, the stress and this last moment separately. It never sets the simulated inertia equal to $Q$.

Demanding **exact** equality for every equilibrium with these assumptions selects $\kappa=1$ as soon as one allowed equilibrium has nonzero moment. For example, take the weak constant-density ball of compactness $z=Q/R$, using $x=r/R$. The leading fields are $D=z(3-x^2)/4$ and $P/\epsilon=z(1-x^2)/2$. The leading $B/\epsilon=D-3P/\epsilon$. Thus

$$
\frac{1}{Q}\int DB\,d^3x=
-\frac{3z^2}{16}\int_0^1 x^2(9-18x^2+5x^4)\,dx+O(z^3)
=-\frac{3z^2}{140}+O(z^3).
$$

This is a weak analytic example with an idealized incompressible preparation. The actual stellar calculations use compressible material. Exact universal equality is a theoretical demand stronger than the finite observational intervals. Those intervals cannot select precisely one real number.

## Why this recovers an existing gravitational theory in this sector

At $\kappa=1$ the gradient term becomes $-\nabla\chi\cdot\nabla\psi/(2\pi)$. Integrating by parts with $\chi-1$ gives $W=\int a\,d^3x=Q+V$. The previous identity implies $V=0$. Hence the outside has exactly the earlier $C=1$ and $D=Q/(2r)$ even though the mean varies inside. The two interior equations become

$$
\Delta\psi=-2\pi\psi^5\epsilon,\qquad
\Delta\chi=2\pi\chi\psi^4(\epsilon+6P).
$$

These are the standard static spherical equations of GR in isotropic coordinates with lapse $f=\chi/\psi$. See [Baumgarte and Shapiro, Example 9.1, equations 9.16–9.21](https://arxiv.org/pdf/gr-qc/0211028#page=80). The project-specific question is which proposed count and support assumptions lead back to these equations. The match to the independently coded areal-radius Tolman–Oppenheimer–Volkoff solver is a reconstruction check. The known GR target informed this research.

**The sign matters.** For positive $\kappa$ the gradient cost of a fluctuation in $C$ alone is negative. The functional has a saddle. Treating the two variables as independent stores with positive additive gradient energies cannot give this selected member. A static constraint can have this sign. A dynamical model must explain what enforces the constraint, how changes propagate, how energy and momentum are conserved and why the evolution is stable. Equilibrium Poisson equations alone determine none of those. No new dimension, superluminal signal, or freely propagating negative-energy mode is established.
