# What a two-contact Ramsey experiment could rule out

25 December 2026 UTC · Analytical review by OpenAI Codex of [the contact proposal](alternatives.md). These are deductions and proposed controls. No device performance, atomic assignment or observation is assumed.

**Verdict.** Programming the proposed diagonal Hamiltonian gives identical predictions to conventional time-dependent quantum dynamics on every recorded contact path. Averaging over the same paths preserves that equality. A useful test of independent recovery is possible even when both individual Ramsey fringes agree exactly. A test against a separately calibrated conventional device requires an additional physical claim about a coupling that has *not* been programmed. I give such a conditional test below.

## What the normalization measures

Let $W_A=\int_0^L a_1 a_2\,ds$, $W_B=\int_0^L a_1\,ds$ and $D=W_B-W_A$. Here $s$ is time from the window start, measured by an independent controller clock. Define $M=E W_B$ and $\mu=E D$. With positive angular rates $\omega_i=2\pi\nu_i$ calibrated unloaded, the ratio of mean accumulated phase magnitudes divided by their respective rates is

$$
R=1-\frac{\mu}{M},\qquad
\mu=\int_0^L P(a_1=1,a_2=0)\,ds .
$$

This samples contact 2 conditional on contact 1 being free, weighted by the time contact 1 is free. It is neither the average of trial ratios nor generally the unconditional availability. $M=0$ makes it undefined. If $M,\widehat M\ge M_->0$ and the absolute errors on $\mu,M$ are $u_\mu,u_M$, the ratio error is bounded by $(u_\mu+u_M)/M_-$ since $\mu\le M$. A small denominator is a real loss of precision. Exchanging the gate assignments gives the reciprocal $1/R$ when defined, so the log shift changes sign exactly. The fractional shift generally changes magnitude as well.

At each time with free probabilities $p_1,p_2$,

$$
\max(0,p_1-p_2)\le P(a_1=1,a_2=0)\le \min(p_1,1-p_2).
$$

Both ends are attained by nesting or oppositely ordering threshold intervals on a common uniform variable. For nondecreasing dark availabilities those constructions can even use one fixed uniform variable through time. With equal stationary occupation $q<1$ the sharp marginal-only interval is $-\min(1,q/(1-q))\le R-1\le0$. Independence selects $-q$. Perfectly synchronized recovery gives zero. Marginals alone cannot identify the topology or its weak-load slope.

Freeze both unloaded gains, the clock defining the delay and duration, the phase reference, and the contact-count selection before testing. A load-dependent gain or phase reference can absorb the effect. A common rescaling of every clock and control is inaccessible internally. Even the conditional count ratio depends on the weighting if the controller speed varies with the contact state.

## When temporal correlations matter

For ideal free evolution $C_i=E\exp(-i\omega_i W_i)$. A frozen fair gate has $C=e^{-i\omega L/2}\cos(\omega L/2)$. Flipping the same fair gate exactly halfway through every trial gives $C=e^{-i\omega L/2}$ with identical instantaneous availability and mean exposure. At $\omega L=\pi$ the first phase is undefined. At $2\pi$ the two fringes are $+1$ and $-1$. Indeed every mixture of fully open and fully closed frozen gates has $C=1$ at $2\pi$. These controlled histories illustrate wrapping outside the strictly recovering dark model. Equal normalized count rates do not ensure equal normalized fringe arguments at unequal carriers.

**The dark interval is special.** With no refilling, each gate $g_i$ opens at most once, including gates already open at the start. If $T_i$ is its opening time then $W_i=(L-T_i)_+$. Integrating the exponential from $T_i$ to $L$ on each path gives the exact identity

$$
C_i=1-i\omega_i\int_0^L e^{-i\omega_i(L-s)} P(g_i(s)=1)\,ds .
$$

Thus every individual dark fringe is determined by the corresponding single-time gate curve. No Markov assumption is needed for this identity. Under independence the two curves are $(1-q_0e^{-(d+s)/\tau})^2$ and $1-q_0e^{-(d+s)/\tau}$. A discrepancy after matching these curves calls for checking refilling, timing, phase generation, backaction, loss and readout. Merely changing lag correlations while keeping these curves and monotone gates cannot repair it.

## A bounded quadrature and a counterexample to joint identification

Use distinct, coherently addressable levels with equal actual gate angular rates $\omega$, and measure the normalized off-diagonal element $\rho_{AB}$ relative to its prepared value with fixed phase convention. Its ideal coherence is

$$
C_{AB}=E\exp(i\omega D),\qquad 0\le D\le L.
$$

This requires a joint preparation on a single contact history. Multiplying two separately averaged fringes loses the correlations. A common local oscillator subtraction cannot turn an arbitrary gated carrier into a small gate rate. Choose the actual gain and window so that $0<\xi=\omega L\le\pi/2$. Concavity of sine and its chord imply

$$
\frac{\mu}{L}\sin\xi\ \le\ \operatorname{Im} C_{AB}\ \le\ \sin(\omega\mu).
$$

The bounds are sharp given only support and mean, attained respectively by an endpoint mixture and fixed $D$. Projection onto the bisector of the arc gives $|C_{AB}|\ge\cos(\xi/2)$. A common gate gives $C_{AB}=1$ on every path. Exchanging assignments conjugates the coherence. These checks require no phase unwrapping. Rate errors bounded by $u_A,u_B$ in angular units add at most $L(u_A+u_B)$ to the quadrature error. Do not divide the result by the measured loaded visibility.

As a definite test, prepare both contacts occupied at release, take $d=0$, $L=\tau\log4$ and $\omega L=\pi/2$. With independent exponential recovery times $T_1,T_2$ of rate $\gamma=1/\tau$,

$$
D=(\min(T_2,L)-\min(T_1,L))_+,\quad
P(D>x)=\tfrac12(e^{-\gamma x}-e^{-2\gamma L+\gamma x}),\quad 0\le x<L .
$$

The survival formula follows by integrating $\gamma e^{-\gamma s}e^{-\gamma(s+x)}$ from $0$ to $L-x$. It predicts
$$
C_0=1+i\omega\int_0^L e^{i\omega x}P(D>x)\,dx,\qquad
\mu=9\tau/32,\qquad
\operatorname{Im} C_0\ge 9/(32\log4).
$$

Here is an exchangeable alternative with the **same** exponential marginals, every simultaneous two-contact probability, both individual fringes at all dark lengths, and the same mean $D$. Write $U_j=1-e^{-\gamma T_j}$. On successive quartiles of the unit interval let $f$ take values $(1,-1,0,0)$ and $g$ take $(0,0,1,-1)$. Give the two uniforms joint density

$$
1+\eta[f(u)g(v)+g(u)f(v)],\qquad |\eta|\le1 .
$$

The correction integrates to zero on every row and column. Its integral over $[0,z]^2$ is zero because the two partial integrals of $f,g$ are never simultaneously nonzero. This preserves even equal-time independence. It violates independence of the *histories* for nonzero $\eta$.

Let $x_1,x_2,x_3$ be independent times sampled from the first three exponential probability quartiles, respectively, and $x_4=L$ since the fourth is censored. On the lower triangle the time difference contributes zero to $D$ and the density corrections cancel there. The upper triangle gives

$$
C_\eta-C_0=\frac{\eta}{16}E\left[
(e^{-i\omega x_1}-e^{-i\omega x_2})
(e^{i\omega x_3}-e^{i\omega x_4})\right].
$$

The product is $4\sin[\omega(x_2-x_1)/2]\sin[\omega(x_4-x_3)/2]$ times $\exp[i\omega(x_3+x_4-x_1-x_2)/2]$. Both sines are positive and the argument lies strictly between zero and $\pi/2$ almost surely. **Positive $\eta$ raises both quadratures**, with every individual dark fringe unchanged. A lagged count in quartiles one and three has probability $(1+\eta)/16$ in that order. Estimate it on separate trials or freeze $\eta=0$ before the joint test. Fitting it to the joint fringe would forfeit the prediction. This counterexample challenges inference of independent decay from simultaneous counts. It does not contradict a model that assumes independence explicitly.

## Work, heat and information about the level

For externally imposed switches, ideal diagonal propagation keeps level populations $\pi_A,\pi_B$ fixed between pulses. At a switch the work into the memory is
$$
\Delta W_{\rm mem}=h_{\rm P}(\nu_A\pi_A\Delta g_A+\nu_B\pi_B\Delta g_B).
$$
A closed sequence can have zero net switching work and a nonzero phase difference. Count pump energy, rejected attempts, recovery heat, control work, preparation and readout separately. The number of missing phase cycles does not specify a heat loss.

For an autonomous contact with stored energy $E_c$, hold contact 1 free and let occupied contact 2 recover once. Assume the asserted level energies exhaust the memory change, no other storage changes, and use one energy zero. On pure $A$ the memory gains $h_{\rm P}\nu_A$. On pure $B$ it gains zero. The recovery output to the surroundings **minus** external work supplied must therefore differ by $-h_{\rm P}\nu_A$ for $A$ minus $B$. A passive recovery releasing only nonnegative heat is impossible in the $A$ branch if $E_c<h_{\rm P}\nu_A$ without another supply. Isolate recovery from preparation and reset in this comparison.

There is also a coherence cost if the surroundings learn the level. With identical initial surroundings and level-preserving evolution, let $p_A(k),p_B(k)$ be outcome probabilities of any environmental measurement on the two basis preparations. The remaining coherence factor obeys

$$
|C_{AB}|\le\sum_k\sqrt{p_A(k)p_B(k)}
\le\sqrt{1-\mathrm{TV}(p_A,p_B)^2},
\qquad \mathrm{TV}=\tfrac12\sum_k|p_A(k)-p_B(k)|.
$$

For the first inequality purify the initial surroundings and split the conditional-state overlap with the measurement operators, applying Cauchy–Schwarz to each outcome. The second follows by factoring the difference of probabilities into the sum and difference of their square roots. The comparison must use the same interval and selection rule. Perfectly distinguishable recovery outputs erase that branch's interference. A classical contact trajectory with a pure phase on each path assumes no additional level information leaks at fixed trajectory. Independent pump and lifetime counts alone do not verify that assumption.

## A contrast that could fail

**Implementation test.** Reserve the joint quadratures above, both individual dark curves, common gates and the swapped assignment. Use contact records from independent calibration trials and predict the complex values before release. A failed joint test can identify bad kinetics or phase accounting. Passing it cannot distinguish the proposal from an ordinary switched Hamiltonian.

**Additional physical hypothesis.** Declare in advance a device with two addressable modes, the physical sites each occupies and an independent rule assigning both sites to $A$ and only site 1 to $B$. Postulate the stated multiplicative gating even with no contact signal driving the phase controls. This is an extra interaction hypothesis. No such site-to-mode identification follows from the count model. The competing conventional device description must independently bound the differential phase and visibility effects of the actual loading apparatus, including electromagnetic, thermal, mechanical and control couplings. An unrestricted hidden interaction can always reproduce the gated Hamiltonian.

Prepare site 1 free and site 2 occupied, turn off attempts and reserve windows of length $L$ with no recovery, selected by an independent contact record. Under the assumed kinetics the acceptance probability is $e^{-L/\tau}$ on either basis preparation. Check this and report all rejections. Require preparation and readout of the two modes even when one gap closes, no state-sensitive monitoring beyond a bounded error, and a phase reference independent of load. Take $\omega L=\pi/2$ using unloaded rates. On those histories the additional law gives $C_{AB}=+i$ exactly. With the physical assignments reversed it gives $-i$. A matched unloaded or common-gate control gives $1$. A calibrated uncoupled device gives $1$ in all three cases up to its independently bounded residual. A dummy load and replay of the controller signals with the physical sites unoccupied help bound ordinary pickup. Merely relabelling data is not a physical reversal.

For the half-difference of the two signed imaginary quadratures the ideal predictions are $1$ and $0$. Freeze absolute physical error budgets $u_{\rm gate},u_{\rm conventional}$ and simultaneous readout uncertainty $u_{\rm read}$ before seeing the contrast. The bands are disjoint if $u_{\rm gate}+u_{\rm conventional}+2u_{\rm read}<1$. Reject any prediction whose band misses the reading. Retain the possibility that both fail. On separate basis-state trials allow recovery and test the signed energy difference above. A covert programmed switch could produce the phase signal but would still owe the work or an altered recovery output.

Until the sites, coupling assignment, energy recipient, isolation bounds and feasible gain are independently supplied, this remains a conditional device experiment. Even a successful result would discriminate specified interactions within that preparation. It would not by itself establish an extra dimension or a universal pool of computational capacity.
