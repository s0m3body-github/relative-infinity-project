# How an oscillator returns a pulse and can stop marking time

**Relative Infinity™ · Mathematical analysis · 25 December 2026**

[Findings](README.md) · [Initial derivation and predictions](protocol.md) · [Finite pulse comparison](flux-protocol.md) · [Scope and added inputs](inventory.json)

## Two different obstructions to a scalar storage state

In the [instantaneous exchange](../README.md) let $X_0=X_1=Y_1=1$, $Y_2=1+2b$, $b=k/M$ and $a=k/m$. Advancing the two columns $(X_{i-1},X_i)$ and $(Y_i,Y_{i+1})$ uses the same matrix with determinant one. Thus $X_{i-1}Y_{i+1}-X_iY_i=2b$. The proposed ratio for the right recoil then gives $\epsilon_i=k/(X_iY_i)$.

Here is a separate argument that avoids the recurrence. Work in a single inertial chart. The left body coasts with rapidity $\alpha$ between hits, the right with rapidity $\beta$ after its reflection. A packet of energy $\epsilon$ in the right body's pre-impact frame comes back with lab energy $K'=\epsilon e^{-\beta}$. In fact, if the pre-impact rapidity was $\gamma$, the two conserved null components give $M e^\beta=M e^\gamma+2K$ and $2K'=M(e^{-\gamma}-e^{-\beta})$, with $\epsilon=K e^{-\gamma}$. At left reception $\epsilon'=K'e^\alpha$.

The change in $u=t-x$ between successive right hits equals the change between the left emission and return, since the incoming rays are right-moving and re-emission is immediate. Therefore $e^{-\beta}d'=e^{-\alpha}d$, where $d,d'$ are the proper intervals on the left and right. So $\epsilon'd'=\epsilon d$. Exchange sides and repeat. Starting with both bodies at rest after launch gives

$$
\epsilon_i d_i=2Lk.
$$

The first right hit and the last left hit are different events. To pair the eighth left impact with its full right interval requires a ninth right arrival. No stored or dissipative device is assumed to obey this invariant.

* **Energy.** A sharp, unique complete-absorption state $M_*$ fixes one value $\epsilon=(M_*^2-M^2)/(2M)$. Positive recoil increases the opposing intervals. The same sharp mass cannot therefore absorb these successive packets completely in isolation. For a classical field, neither a total energy nor a carrier frequency alone fixes the other.
* **Direction.** At the same event, take incoming packet $(q,\sigma q)$ and body $(\sqrt{M^2+q^2},-\sigma q)$ with $\sigma=\pm1$. The sum and the scalar mass are identical. Let $R$ be all causally available retained information, including external records. With identical future inputs a perfect return direction determines $\sigma$ from $R$. Hence $H(\sigma|R)=0$ and $I(\sigma;R)=1$ bit for equal priors. One tag suffices given a direction policy. Erasing everything correlated with the sign bounds even randomized success by 1/2. This is a binary discrimination statement. It supplies no energy price, no universal memory size and no prohibition on coherent scattering.

For storage duration $\tau$ at the first receiving body the new four-velocity is $(M+k,k)/M_*$. The drift in $t+x$ is $\tau(M+2k)/M_*$. At the stationary left clock this adds $\tau\sqrt{1+2k/M}$ to $2L$. Emission conserves the original total four-momentum and restores the bare mass, giving the same $K'=k/(1+2k/M)$ as at zero duration. With the direction policy fixed, subsequent energies depend only on the momenta. Timings depend on the displacements as well.

## A point interaction with no return policy

Use two real massless fields, and two oscillator components on each worldline, written as complex pairs. For $c=\Omega=1$, one action with the [specified sign](protocol.md) is

$$
\frac12\int (|\Phi_t|^2-|\Phi_x|^2)\,dt\,dx+
\sum_j\int \left[-M_j+\frac{|q_j'|^2-|q_j|^2}{2}
+\lambda\,\mathrm{Re}(q_j'^*\Phi_j)\right]d\tau_j.
$$

Primes on material quantities mean proper-time derivatives. Use continuous field values and symmetric limiting gradients at a point. The oscillator equation is $q''+q=-\lambda\,d\Phi/d\tau$. The retarded wave source is $\lambda q'$ integrated on the worldline. In one space dimension the retarded solution adds $\lambda q/2$ evaluated at the emission event for zero initial displacement. Differentiating on each outgoing ray adds $C=\lambda q'/2$ in the instantaneous rest frame. The internal energy is $U=(|q'|^2+|q|^2)/2$. The velocity-linear term in the action contributes no separate interaction energy in this convention.

Let $A,B$ be the incident rightward and leftward derivatives in this frame. The outgoing derivatives are $A+C,B+C$. The local differences of incoming and outgoing energy and momentum flux give

$$
U'=-2\mathrm{Re}[C^*(A+B+C)],\qquad
(M+U)\eta'=2\mathrm{Re}[C^*(B-A)].
$$

The first equality also follows by multiplying the oscillator equation by $q'^*$. The inertia includes stored energy. For a clamped body the mount accepts the impulse. With $A=-B$, $q=q'=0$ and initial rest, both right sides vanish and uniqueness keeps the receiver at rest. The two incident rays then pass. With a fixed body and relative phase $\delta$ the drive multiplies by $1+e^{i\delta}$, so excitation relative to the in-phase case scales as $\cos^2(\delta/2)$. Recoil can change that ratio.

For a supported monochromatic input at positive frequency $\omega$, put $g=\lambda^2/2$. Solving the damped oscillator and taking the squared amplitude gives $R=(g\omega)^2/[(1-\omega^2)^2+(g\omega)^2]$. See [Lin, equations 17–22](https://arxiv.org/pdf/1806.00816) for a derivative-coupled stationary model. [Galley, Behunin and Hu, section II](https://arxiv.org/pdf/1204.2569) use direct coupling in their oscillator-field example. Its corresponding power at equal dimensionless coefficient is $g^2/[\omega^2(1-\omega^2)^2+g^2]$. The two agree at resonance and differ strongly near zero. The direct spectrum is a separate control. We have not simulated a second moving apparatus with direct coupling.

## Two free bodies and a local return bound

Choose the outward direction $n=+1$ at the right body, $-1$ at the left. Assume no exterior incident light. Put $h=\exp(n\eta)$, $s=t-n(x-x_0)$ and $r=t+n(x-x_0)+L$. A ray leaving for the gap at label $r$ arrives at the other body at its incoming label $s=r$. Then

$$
\frac{d\tau}{ds}=h,\qquad \frac{dr}{ds}=h^2.
$$

If the lab incident derivative from the gap is $f(s)$, the rest drive is $A=f/h$ in this outward convention. The gap receives derivative $C/h$ at label $r$. The exterior receives $f+hC$ at label $s$. Thus the differential lab energies incident, returned and lost to the exterior are $dK=|f|^2ds$, $dR=|C|^2ds$ and $dW=|f+hC|^2ds$. Here $R$ denotes energy integrated over an interval.

For $P=(M+U)h$, $B=(M+U)/h$, direct differentiation gives $dP=2(dK-dW)$ and $dB=-2dR$. These relations imply the [independently checked identity](mirror-flux.json)

$$
R=\frac12\left[B_0-\frac{(M+U_1)^2}{P_0+2K-2W}\right].
$$

For a quiet start, $W,U_1\ge0$ give $R\le K/[h_0(h_0+2K/M)]$. At $K>0$ equality requires both zero escape and a quiet end. Initial stored excitation would change that bound. The global check also counts radiation between bodies from the emitting history and all light beyond both bodies. At equal $s$ the two endpoint events are spacelike separated here. The material terms, escaped radiation and rays in flight must sum to the launch four-momentum.

## Strong reflection and the loss of a visible tick

The following argument extends the [formal forecast](return-protocol.md). It was developed after inspecting the simulations. It assumes classical regular solutions, the retarded line above, positive bare masses, zero initial excitation and the same fixed smooth pulse with a zero leading edge. Time horizons, initial separation and pulse shape are fixed as $g$ increases. The estimates are asymptotic and can be very loose.

1. From initial rest, $B=M-2R\le M$ gives $h\ge1$. Consequently $r-s\ge L$. The energy that can reach either body is bounded by the initial pulse energy plus the other body's total inward radiation, at most $k+M_{\rm other}/2$ since $B>0$. Thus $h\le P/M\le1+(2k+M_{\rm other})/M$. Proper and incoming time intervals have bounded ratios independent of $g$.
2. Write $Q=\lambda q/2$. Then $Q'=C$, $C'=-Q-g(A+C)$ and $U=(|Q|^2+|C|^2)/g$. On a proper interval from initialization of length at most $T$, integrating the damped equation gives $\|C\|_\infty\le\|A\|_\infty+\|Q\|_\infty/g$ and $\|Q\|_\infty\le T\|C\|_\infty$. For $g>2T$, $\|C\|_\infty\le2\|A\|_\infty$. These units have natural frequency one.
3. On the first incoming interval of length $L$ only the initial pulse can drive the bodies. Each later interval receives earlier radiation divided by its emitter's $h$ and the receiver's $h$. Induct over the finitely many intervals up to the desired horizon. For example $2^N\|f_{\rm initial}\|_\infty$ bounds $|C|$ through $N$ such intervals when the whole initial pulse lies inside the gap. This crude estimate already gives $\sup U=O(1/g)$. **Any fixed positive threshold on U eventually stops registering during that horizon.**
4. For the return limit also bound $A'$ uniformly. The force equation bounds the rapidity derivative once $A,C$ are bounded. For the first interval the incident pulse is Lipschitz. With $Z=C+A$, $Z'=-gZ-Q+A'$ and $Z(0)=0$ give $\|Z\|_\infty\le(\|Q\|_\infty+\|A'\|_\infty)/g$. Thus $C'=-Q-gZ$ stays bounded. The emitted derivative $C/h$ is again Lipschitz as a function of $r$ since $dr/ds\ge1$. The same induction applies, using the equation from initialization at each step. Hence escaped power is $O(g^{-2})$ on the fixed horizon.

On a single quiet-start encounter these estimates give $h=h_0+2K/M+O(1/g)$ including at intermediate points and $R=K/[h_0(h_0+2K/M)]+O(1/g)$ at the end. Nevertheless a clock integrating the incident rest power over the body's **changing** rest frame measures

$$
\int\frac{dK}{h}=\frac{M}{2}\log\left(1+\frac{2K}{Mh_0}\right)+O(1/g).
$$

The packet measurement in the pre-impact frame is $K/h_0$. These differ even for an arbitrarily good reflector at fixed nonzero recoil. Preserving the old energy–clock product requires specifying which measurement is being carried forward.

This is a finite-horizon argument. It provides no uniform estimate for arbitrarily many returns, a simultaneous zero-width pulse limit, or the threshold of a real detector. The material may radiate strongly while carrying little oscillator energy. A reader sensitive to another variable, or one whose resolution changes with the coupling, has a different limit.
