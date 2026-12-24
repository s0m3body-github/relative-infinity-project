# Process Budget Theory
## Consolidated working baseline v1.2 — 27 November 2026

**Status:** exploratory research notes; a relativity-compatible interpretation, not an established new physical theory. This document consolidates the conversation through the mathematical baseline v1.1 and the initial experimental consistency review (Stage 2). It preserves the proposed five-component picture, finite-precision motivation and gravitational recollapse hypothesis before any finite-mathematics reformulation.

The baseline below records the budget identity and its assumptions. The current material trial gives the budget a concrete mechanism by transferring supply into the work needed for a tick. [Derivation and scope](../local_dynamics/contact_clock/README.md)

**Central question:** Can spatial movement, gravitational potential and the rate of internal physical transformations be described as contributions to a common, finite, speed-of-light-normalized budget, with time understood operationally through change?

### Contents

1. [Foundational ideas](#1-foundational-ideas)
2. [Five-component budget](#2-five-component-budget)
3. [Exact relativistic derivation](#3-exact-relativistic-derivation)
4. [Quantum process speed](#4-quantum-process-speed)
5. [General spacetime and rotating gravity](#5-general-spacetime-and-rotating-gravity)
6. [Experimental consistency](#6-experimental-consistency)
7. [Black holes and physical limits](#7-black-holes-and-physical-limits)
8. [Recollapse, end of time and cosmic bounce](#8-recollapse-end-of-time-and-cosmic-bounce)
9. [Finite mathematics and research roadmap](#9-finite-mathematics-and-research-roadmap)
10. [References](#10-references)

---

## 1. Foundational ideas

The starting question was how much precision a physical observation can resolve. It was the opposite: a physical model ought not to require distinctions that no physical interaction could, even in principle, resolve. We distinguish a limitation of a measuring instrument from an intrinsic limitation of the physical system.

The proposed interpretation has four connected ideas:

- **Time as change:** time is operationally measured by the succession of physical processes, not by an independently observable substance. If absolutely nothing changes, no physical clock could register an interval. Whether time itself ceases to exist is a further philosophical/physical claim, not a consequence of the operational definition.
- **Finite physical precision:** represent physical quantities by distinguishable values or bounded ranges, rather than assuming every mathematically distinct real number has an observable counterpart. This is a proposed modeling principle; finite measurement precision does not prove that underlying reality is discrete.
- **Shared process budget:** increasing spatial motion or gravitational redshift leaves less relative clock-rate capacity for internal transformations, when compared using a specified reference frame. Interpret this as an allocation of a common normalized budget and test its consistency with existing physics first.
- **Finite gravitational endpoint:** extreme concentration may be subject to a finite physical limit. A cosmological recollapse could then reverse into expansion instead of reaching an infinite-density singularity. This is a hypothesis, not a prediction of the present budget equation.

Established quantum mechanics gives, for example,

$$\Delta x\,\Delta p_x\geq\frac{\hbar}{2}.$$

It limits simultaneous sharpness of position and momentum; it does not impose a universal nonzero minimum position uncertainty on its own. The Planck scales are

$$\ell_P=\sqrt{\frac{\hbar G}{c^3}}\approx1.616\times10^{-35}\ \mathrm m,\qquad t_P=\frac{\ell_P}{c}\approx5.391\times10^{-44}\ \mathrm s.$$

They indicate a regime where quantum gravity is expected to matter, not experimentally demonstrated minimum increments of space or time [1]. The proposal does not require a universal fixed resolution; resolution may be dependent on the system and observables. The mathematical baseline uses ordinary real-valued mathematics, as agreed. Affine or other finite/interval mathematics is deferred.

## 2. Five-component budget

### 2.1 Proposed interpretation

The five proposed dimensions are more precisely **five budget components**, not five independent spacetime coordinates. Three are spatial velocity components, one is gravitational, and one represents internal process rate. Standard GR still uses four-dimensional spacetime.

| Component | Dimensionless allocation | Interpretation |
|---|---|---|
| Spatial x | $(1-g)v_x^2/c^2$ | Local motion along first orthonormal spatial axis |
| Spatial y | $(1-g)v_y^2/c^2$ | Motion along second spatial axis |
| Spatial z | $(1-g)v_z^2/c^2$ | Motion along third spatial axis |
| Gravitational potential | $g=1-\alpha^2$ | Lapse-based gravitational contribution for the chosen reference |
| Internal quantum processes | $(R/R_Q)^2$ | Squared achieved rate normalized to the local quantum bound, under the assumptions below |

Define $v^2=v_x^2+v_y^2+v_z^2$, $c=299\,792\,458\ \mathrm{m/s}$, and $\alpha=d\tau_n/dt$ for observers normal to a chosen spatial slice. The core result of the discussion is

$$\boxed{g+(1-g)\frac{v_x^2+v_y^2+v_z^2}{c^2}+\left(\frac{R}{R_Q}\right)^2\leq1.}\tag{1}$$

Equivalently,

$$\boxed{R\leq R_Q\sqrt{(1-g)(1-v^2/c^2)}.}\tag{2}$$

Here $R_Q$ is an upper bound on a specified local quantum orthogonalization rate, in inverse proper seconds, and $R$ is the corresponding rate in inverse reference-coordinate seconds. For an actual finite quantum transition, the simple form presumes a constant time-conversion factor during the transition; see §4. A zero $R_Q$ is handled directly by (2), not division in (1).

Multiplying (1) by $c^2$ recovers the proposed total squared-speed normalization:

$$c^2g+(1-g)(v_x^2+v_y^2+v_z^2)+c^2(R/R_Q)^2\leq c^2.$$

This is not an energy-conservation equation. The terms are normalized squared rates and a lapse contribution. They are nonnegative in the standard exterior Schwarzschild and Kerr frames used here, but not in every possible slicing of general spacetime. The fact that $c^2$ appears as a normalization does not prove a new universal resource or that the terms are independent conserved quantities.

### 2.2 Available capacity versus actual utilization

In the author's interpretation, the budget is capacity a physical system can use. The geometric clock factor below specifies the proper interval available per reference interval. Predicting an actual cycle or phase change also requires a state and a dynamics. The light-clock construction gives an example in which the same propagation supplies spatial transport and an internal tick. [Scope of that construction](../five_dimensional_model/five_dimensional_process_model.md#motion-and-computational-change-at-different-scales)

Let $f=d\tau/dt$ be the relativistic clock factor. Then the exact **geometric capacity identity** is

$$\boxed{g+(1-g)\frac{v^2}{c^2}+f^2=1.}\tag{3}$$

For a constant local orthogonalization rate $R_{\rm loc}$, $R=fR_{\rm loc}$ and $R_{\rm loc}\leq R_Q$. Consequently $R/R_Q\leq f$. Equation (1) is the bound on achieved process rate, while (3) is the geometric identity. Equality in (1) requires a process saturating its quantum bound; ordinary physical clocks or transitions need not do so.

Example (illustrative, not observational): $g=0.5$, $v=0.6c$. Gravity contributes 50%, spatial motion 18%, and available squared process capacity 32%. The maximum normalized process rate is $\sqrt{0.32}\approx0.5657$, or 56.57%, not 32%.

The [moving-energy research note](../../gravity/budget_exchange/README.md) keeps this kinematic identity and derives the additional source and process responses obtained from universal matter–geometry coupling. Its finite weak-field result covers stationary sheet sources.

## 3. Exact relativistic derivation

### 3.1 Special relativity

In flat spacetime with an inertial reference frame,

$$c^2d\tau^2=c^2dt^2-dx^2-dy^2-dz^2.$$

Hence

$$f=\sqrt{1-v^2/c^2}=\gamma^{-1},\qquad\gamma=\frac{1}{\sqrt{1-v^2/c^2}}.$$

The exact identity $v^2+c^2f^2=c^2$ is the flat-space origin of the budget interpretation. In GR the invariant four-velocity norm is $U^\mu U_\mu=-c^2$ (signature $-+++$), which is related but not a Euclidean sum of five physical velocities. Locally, light propagates at $c$; light has no rest frame, and the massive-system internal rate model is not a model of a photon's own clock.

### 3.2 Weak gravity and slow motion

For a weak stationary gravitational potential $\Phi$, normalized to zero far away, and $v\ll c$,

$$f\simeq1+\frac{\Phi}{c^2}-\frac{v^2}{2c^2},\qquad \Phi\simeq-\frac{GM}{r}.$$

To first order in $|\Phi|/c^2$ and $v^2/c^2$,

$$g\simeq-\frac{2\Phi}{c^2},\qquad -\frac{2\Phi}{c^2}+\frac{v^2}{c^2}+f^2\simeq1.$$

This is the original approximately additive picture. Dropped terms include products of the potential and squared velocity, and higher powers. The exact strong-field expressions below restore those terms. For two stationary clocks in a weak field, $\Delta f/f\simeq\Delta\Phi/c^2\simeq g_{\rm acc}\Delta h/c^2$ near Earth's surface, where $g_{\rm acc}$ is acceleration, distinct from the dimensionless budget variable $g$.

### 3.3 Strong gravity: Schwarzschild exterior

For an ideal spherical, nonrotating, uncharged mass $M$, outside the Schwarzschild radius $r_s=2GM/c^2$,

$$ds^2=-F c^2dt^2+F^{-1}dr^2+r^2d\theta^2+r^2\sin^2\theta\,d\phi^2,\qquad F=1-\frac{2GM}{rc^2}.$$

Here $t$ is normalized to the proper time of a static observer at infinity. A local static observer measures the orthonormal velocity components

$$v_r=\frac{dr/dt}{F},\qquad v_\theta=\frac{r\,d\theta/dt}{\sqrt F},\qquad v_\phi=\frac{r\sin\theta\,d\phi/dt}{\sqrt F}.$$

Using $ds^2=-c^2d\tau^2$ gives

$$f^2=F(1-v^2/c^2),\qquad \alpha=\sqrt F,\qquad g=\frac{2GM}{rc^2}.$$

Therefore

$$\boxed{\frac{R}{R_Q}\leq\sqrt{\left(1-\frac{2GM}{rc^2}\right)\left(1-\frac{v^2}{c^2}\right)}.}\tag{4}$$

Substitution yields the exact exterior budget in (1), without weak-field or slow-motion approximations. For two static clocks at $r_1,r_2$ the proper-rate ratio is $\sqrt{F(r_1)/F(r_2)}$. The local velocity is not simply coordinate velocity. A measured frequency shift of moving emitters may also contain line-of-sight Doppler and propagation effects.

The exterior expression works arbitrarily close to the horizon from outside, but the static observer cannot exist at or inside it. The limit $f\to0$ in these coordinates is not a physical cessation of a freely falling observer's local processes.

## 4. Quantum process speed

For an isolated system in a pure state with a time-independent Hamiltonian $\hat H$ bounded below by $E_0$, set

$$E=\langle\hat H\rangle,\qquad \Delta E=\sqrt{\langle\hat H^2\rangle-E^2}.$$

The Mandelstam–Tamm (MT) and Margolus–Levitin (ML) bounds on the proper duration needed to reach an orthogonal state are [2–4]

$$T_{\perp}\geq\max\left(\frac{\pi\hbar}{2\Delta E},\frac{\pi\hbar}{2(E-E_0)}\right).$$

Thus the inverse-duration rate obeys

$$\boxed{R_Q=\frac{2}{\pi\hbar}\min(\Delta E,E-E_0),\qquad R_{\rm loc}=1/T_{\perp}\leq R_Q.}\tag{5}$$

For pure-state unitary evolution the MT bound for arbitrary target overlap is $T\geq(\hbar/\Delta E)\arccos|\langle\psi(0)|\psi(T)\rangle|$. Orthogonality is one precise notion of distinguishability, not the only possible definition of a physical process. A system in an energy eigenstate has no orthogonalization under its own stationary Hamiltonian even if its energy is nonzero. These bounds do not provide a universal numerical maximum rate for all systems: they depend on energy resources, and need not be attainable for an arbitrary target.

When $f$ is constant during the transition, $T_{\perp}=f\Delta t$, and the combined Schwarzschild bound becomes

$$\boxed{R\leq\frac{2\min(\Delta E,E-E_0)}{\pi\hbar}\sqrt{\left(1-\frac{2GM}{rc^2}\right)\left(1-\frac{v^2}{c^2}\right)}.}\tag{6}$$

This assumes the Hamiltonian describes the internal system in its own proper time, and its internal dynamics is unaffected by external tidal forces, accelerations, environmental coupling or other effects except through the clock comparison. It is a combination of existing results, not a derivation of a quantum theory of gravity.

**Variable gravitational field or velocity:** the differential clock conversion $d\tau=f(t)dt$ is instantaneous. A finite transition rate is not generally instantaneous. For a time-independent proper-time Hamiltonian along the trajectory, a rigorous finite-interval version is

$$\int_{t_0}^{t_1} f(t)\,dt\geq1/R_Q,\qquad \frac{1}{t_1-t_0}\leq R_Q\bar f,\qquad \bar f=\frac{1}{t_1-t_0}\int_{t_0}^{t_1}f(t)\,dt.$$

This is necessary, not sufficient for an orthogonal transition. For a genuinely time-dependent Hamiltonian one needs suitable time-dependent QSLs, e.g. the MT geometric path-length bound $\int_{\tau_0}^{\tau_1}\Delta E(\tau)d\tau/\hbar\geq\arccos|\langle\psi(\tau_0)|\psi(\tau_1)\rangle|$ for pure unitary evolution. One cannot substitute an instantaneous energy into the stationary ML formula without additional justification.

### What applying the speed bound to two clocks implies

Take ΔE T ≥ h/4 as a postulate about any isolated pure preparation reaching an orthogonal state, including a coherent alternative involving several independent clocks. Let x and y denote two positive energy gaps divided by h. Let p and q denote their signed phase rates in local proper time, in cycles per second. When the independent energies add and the independent evolutions factor on entangled inputs, comparing n excitations of the first kind with m of the second gives |np−mq| ≤ |nx−my|. At exactly matched energy the signed rates match. Arbitrarily good finite matches force one conversion p/x = q/y in the ideal comparison class. For finitely available copies and coherence duration the calculation gives an explicit weaker bound. A common fraction of the conventional speed still obeys the inequality. An independently calibrated saturated balanced doublet would fix its magnitude. This conditional result assumes coherent reversible evolution and uses the quantum upper bound as a physical premise. The geometry converts the local phase count via dτ = f dt. [Proof, counterexamples and laboratory comparisons](../local_dynamics/budget_composition/README.md)

## 5. General spacetime and rotating gravity

### 5.1 General 3+1 decomposition

Using coordinates $x^i$ with length or angular units, time $t$ in seconds, lapse $\alpha>0$, shift $\beta^i$ in coordinate units per second, and spatial metric $\gamma_{ij}$, write [6]

$$ds^2=-\alpha^2 c^2dt^2+\gamma_{ij}(dx^i+\beta^i dt)(dx^j+\beta^j dt).$$

The speed relative to local normal observers satisfies

$$v^i=\frac{dx^i/dt+\beta^i}{\alpha},\qquad v^2=\gamma_{ij}v^iv^j.$$

Therefore, for timelike worldlines,

$$\boxed{\frac{d\tau}{dt}=\alpha\sqrt{1-v^2/c^2},\qquad R\leq R_Q\alpha\sqrt{1-v^2/c^2}.}\tag{7}$$

The rate bound has the constant-factor qualification in §4; (7)'s clock factor itself is exact. With $g=1-\alpha^2$, equation (3) is an algebraic identity and (1) follows when applicable. The shift captures the movement of spatial coordinates relative to normal observers, including rotational effects in suitable metrics. The three velocity components of (1) refer to an orthonormal triad.

**Reference frame clarification:** two observers can assign different coordinate rates and velocities to the same system; they agree on the proper time accumulated along its specified worldline. Changing the slicing or rescaling $t$ changes $\alpha$, and can change the sign of $g$. Even flat spacetime can be described with nontrivial lapse. Thus this is not yet a unique observer-independent split into gravity and motion. It remains compatible with relativity, which was our explicit goal. A cosmological slicing can have $\alpha=1$ even when energy density is very large, an important obstacle to interpreting $g$ as absolute concentration.

### 5.2 Exact Kerr exterior (rotating uncharged black hole)

In Boyer–Lindquist coordinates define lengths $m=GM/c^2$, $a=J/(Mc)$, with $J$ angular momentum, and

$$\Sigma=r^2+a^2\cos^2\theta,\quad \Delta=r^2-2mr+a^2,\quad A=(r^2+a^2)^2-a^2\Delta\sin^2\theta.$$

For a Kerr black hole $|a|\leq m$, its outer horizon is $r_+=m+\sqrt{m^2-a^2}$. In the exterior $r>r_+$, the zero-angular-momentum observer (ZAMO) lapse and frame-dragging angular velocity are [7]

$$\alpha_K=\sqrt{\frac{\Sigma\Delta}{A}},\qquad \omega=\frac{2marc}{A}.$$

The metric is

$$ds^2=-\alpha_K^2c^2dt^2+\frac{\Sigma}{\Delta}dr^2+\Sigma d\theta^2+\frac{A\sin^2\theta}{\Sigma}(d\phi-\omega dt)^2.$$

For a moving body the local orthonormal velocity components are

$$v_r=\frac{\sqrt{\Sigma/\Delta}}{\alpha_K}\frac{dr}{dt},\quad v_\theta=\frac{\sqrt\Sigma}{\alpha_K}\frac{d\theta}{dt},\quad v_\phi=\frac{\sqrt{A/\Sigma}\sin\theta}{\alpha_K}\left(\frac{d\phi}{dt}-\omega\right).$$

Rotation therefore alters the lapse and the local velocity relative to the rotating reference frame. It does not require adding a sixth term to the budget. From $A-\Sigma\Delta=2mr(r^2+a^2)$,

$$\boxed{g_K=1-\alpha_K^2=\frac{2mr(r^2+a^2)}{A}.}\tag{8}$$

Then

$$\boxed{g_K+(1-g_K)\frac{v_r^2+v_\theta^2+v_\phi^2}{c^2}+\left(\frac{R}{R_Q}\right)^2\leq1.}\tag{9}$$

With the stationary internal Hamiltonian and constant clock-factor assumptions,

$$\boxed{R\leq\frac{2\min(\Delta E,E-E_0)}{\pi\hbar}\sqrt{(1-g_K)(1-v^2/c^2)}.}\tag{10}$$

Consistency checks: $a\to0$ gives $g_K\to2m/r$ and $\omega\to0$ (Schwarzschild); $r\to\infty$ gives $\alpha_K\to1$; a ZAMO has $v=0$ and $f=\alpha_K$. A ZAMO can exist in the exterior ergoregion where a static observer cannot. At the horizon this particular slicing degenerates. A generic rotating star is not necessarily exactly Kerr; its actual multipole moments and interior metric must be used in (7).

## 6. Experimental consistency

The goal is to establish consistency with observations before changing the mathematics. Since the geometric identity is algebraically equivalent to the corresponding GR clock relation, agreement with clock tests cannot distinguish the proposed interpretation from conventional relativity. The quantum bound is independently supported; the combined bound in strong gravity has not been directly tested in this review.

| Experiment / observation | Published result | What it supports | Ref. |
|---|---|---|---|
| Darmstadt lithium ions (2014) | Ives–Stilwell test at $v=0.338c$; relation tested at approximately $2.3\times10^{-9}$ precision | Motion term | [8] |
| CERN muons (1977) | $\gamma=29.33$; positive and negative muon lifetimes 64.419(58) and 64.368(29) microseconds; positive-muon result agreed with SR to fractional error $2\times10^{-3}$ at 95% confidence | Relative rate of an internal decay process | [9] |
| JILA strontium clocks (2022) | Gravitational redshift resolved across a millimetre-scale atomic sample | Gravitational term | [10] |
| GPS | Gravitational and kinematic corrections are essential to navigation; nominal GPS satellite clocks gain roughly 38 microseconds per day relative to ground clocks before correction | Combined clock-rate terms in weak gravity | [11] |
| Galileo satellites (2018) | Fractional deviation from GR gravitational redshift $(0.19\pm2.48)\times10^{-5}$, one standard deviation | Gravitational term | [12] |
| Single-atom quantum transport (2021) | Minimum time for high-fidelity coherent transport observed | Quantum speed limits in a particular controlled system, independently of gravity | [5] |
| Gravity Probe B (2011) | Frame dragging $-37.2\pm7.2$ milliarcseconds per year, GR prediction $-39.2$ | Rotational GR effects; indirect support for Kerr budget geometry | [13] |
| GRAVITY, S2 star (2018) | Combined gravitational redshift and transverse Doppler effect detected near Sagittarius A* | Joint gravity and motion effects near a black hole, still far from its horizon | [14] |
| LIGO/Virgo, GW150914 (2015) | Waveform from binary black-hole merger consistent with GR | Strong-field dynamics, not direct measurement of the quantum budget | [15] |
| Event Horizon Telescope, Sgr A* (2022) | Bright ring diameter $51.8\pm2.3$ microarcseconds, consistent with black-hole models | Horizon-scale geometry, not singularity or local process cessation | [16] |

### 6.1 Numerical example: lithium ions

At $v=0.338c$ and neglecting gravitational differences,

$$v^2/c^2=0.114244,\qquad f^2=0.885756,\qquad f=\sqrt{0.885756}\approx0.941146.$$

The spatial contribution is 11.4244%; the available squared process capacity is 88.5756%. An unchanged local process would proceed at approximately 94.11% of its rest-frame rate when expressed in the laboratory time (about 5.89% slower). The Ives–Stilwell experiment compares Doppler-shifted transitions; this numerical example illustrates the clock factor inferred from SR, not a separately measured orthogonalization rate.

### 6.2 Assessment and limits

- Direct evidence supports relativistic clock comparisons and separate quantum speed limits.
- Strong-field and rotational observations support the geometry underlying the budget. They do not directly measure the combined maximum quantum rate in those environments.
- Published findings were compared at the level of reported results; raw data were not independently fitted, and no new experiment or statistical validation of the proposed ontology was performed.
- If the budget is exactly a reparameterization of GR and existing quantum mechanics, it cannot be experimentally distinguished from them. A future modification must yield a defined observable prediction that differs from the baseline.

## 7. Black holes and physical limits

### 7.1 Observation versus extrapolation

Observational evidence includes stellar orbits around unseen compact objects, radiation from surrounding matter, gravitational-wave mergers, and horizon-scale images consistent with GR [14–16]. None of these directly measures infinite curvature or density, interior process rates, or an actual singularity. Hawking radiation from astrophysical black holes has not been directly confirmed. Traversable wormholes are theoretical, not observationally established.

Classical GR predicts singularities under certain assumptions; formally, the singularity theorems establish geodesic incompleteness, not necessarily a literal material point of infinite density. The Schwarzschild curvature invariant (Kretschmann scalar) in vacuum is

$$K=R_{\mu\nu\rho\sigma}R^{\mu\nu\rho\sigma}=\frac{48G^2M^2}{c^4r^6}.$$

It diverges at $r=0$ in the ideal classical solution, but is finite at the event horizon $r_s$. In the exact Kerr vacuum solution the curvature singularity is a ring, not a point. Whether these classical singularities are replaced by finite physical states in nature remains unknown.

### 7.2 The proposed common mechanism

The motivating idea was that ordinary gravitational time dilation near Earth, stronger time dilation near a black hole, and the hypothetical final recollapse of the universe may be progressively more extreme manifestations of the same process-rate constraint. In the static exterior geometry, $g=2GM/(rc^2)$ increases with compactness at fixed mass, leaving less capacity for relative clock rate. Kerr extends this comparison to rotating fields.

The analogy has a limit: $g$ is a lapse-based compactness contribution in these frames, not local density or a universal measure of the ability to change. The exterior vacuum has zero local matter density but nonzero curvature and gravitational redshift. At a horizon the lapse of the chosen exterior slicing approaches zero, while freely falling clocks remain regular. Static observers cannot be continued through the horizon. A whole collapsing universe has no external distant clock to which this exterior construction automatically applies.

A genuine suppression of **local** physical transformations at a finite concentration would require a new invariant physical rule beyond this baseline. In particular, compression ordinarily raises energy and can increase some local transition rates, so cessation cannot be assumed merely from increasing energy density.

The [directed relay test and comparison with Whitten and Sharma](horizons.md) gives equal-capacity models with identical weak-field loads and opposite signal escape records.

## 8. Recollapse, end of time and cosmic bounce

### 8.1 Competing long-term scenarios

The conversation distinguished three broad possibilities:

1. **Complete cessation:** all physically distinguishable changes stop. No internal clock can register further intervals. This is a hypothetical terminal state, not a proven consequence of GR or quantum mechanics. A stationary quantum state can have time-independent observable distributions without implying that all possible interactions are forbidden.
2. **Heat death:** if the universe continues to expand and available free-energy gradients disappear, organized processes become increasingly difficult. A thermodynamic equilibrium or asymptotic state need not mean literally all microscopic transitions or correlations cease. Persistent fluctuations or a noise-like state are model-dependent; they are not guaranteed. With constant positive dark energy, continued accelerated expansion is the standard late-time expectation.
3. **Gravitational recollapse (Big Crunch):** if cosmic expansion reverses, contraction may drive the universe toward a high-density state. Classical GR can reach a crunch after finite comoving proper time; an infinite external waiting time is not required. Our preferred scenario for investigation was a finite-density endpoint followed by a Big Bounce.

An infinite mathematical extrapolation is not itself an observed physical process. If the physically available interval ends before the next event of a process, that event does not occur on that history. But this conditional statement does not prove that cosmic time has a finite end.

### 8.2 Classical recollapse conditions

Let $b(t)$ denote a dimensionless FLRW scale factor, $k=0,\pm1$ the spatial curvature sign, $L$ a fixed curvature length, $\rho$ the total mass-equivalent density of non-$\Lambda$ components (kg/m³), $p$ their pressure, and $\Lambda$ the cosmological constant (m⁻²). Then

$$H=\dot b/b,\qquad H^2=\frac{8\pi G}{3}\rho-\frac{kc^2}{L^2 b^2}+\frac{\Lambda c^2}{3},$$

$$\frac{\ddot b}{b}=-\frac{4\pi G}{3}(\rho+3p/c^2)+\frac{\Lambda c^2}{3},\qquad \dot\rho+3H(\rho+p/c^2)=0.$$

For a turnaround from expansion to contraction, $H=0$ and $\dot H<0$ at the turnaround (equivalently $\ddot b<0$ there for $b>0$). Positive curvature alone does not guarantee recollapse in the presence of a positive cosmological constant. Evolving dark energy could allow recollapse for some future dynamics, but evidence for evolution does not establish that outcome.

DESI's 2025 second data release, combined with other datasets, reported a 2.8–4.2 sigma preference for an evolving dark-energy parameterization depending on the supernova sample [17–18]. This is not a discovery of future recollapse. Those observations constrain the past expansion history, and extrapolating the future needs a physical model. This document is not an exhaustive cosmological-data review.

A homogeneous FLRW crunch is a global high-density boundary, not matter falling toward a special central point in pre-existing space. A spatially infinite model may remain spatially infinite before the limiting boundary. Nor is there generally a globally conserved total energy of an expanding universe in the ordinary Newtonian sense. The original single-point picture is best treated as an intuitive description of vanishing spatial scale or extreme concentration, not an exact GR result.

### 8.3 Finite maximum density and bounce

The original computer analogy was a thought experiment: if a simulation cannot represent infinity, an attempted division by zero exposes a limit. It was not a claim that we live in a simulation or that a software exception physically causes a new universe. The physical hypothesis is instead that contraction approaches a finite limiting state beyond which the laws allow or force expansion.

A useful comparison is loop quantum cosmology (LQC). In a standard effective spatially flat FLRW model with a semiclassical state, its modified Friedmann equation takes the form [19]:

$$\boxed{H^2=\frac{8\pi G}{3}\rho\left(1-\frac{\rho}{\rho_c}\right).}\tag{11}$$

Here $\rho$ includes the relevant matter/energy content expressed as mass-equivalent density, with no separate cosmological-constant term in this example. The critical density in commonly used LQC models is about $0.41\rho_P$, where $\rho_P=c^5/(\hbar G^2)$ is the Planck mass density (approximately $5.16\times10^{96}\ \mathrm{kg/m^3}$). This value is model-specific, not an experimentally established universal bound.

With the ordinary continuity equation, the corresponding effective evolution equation is

$$\dot H=-4\pi G(\rho+p/c^2)\left(1-2\frac{\rho}{\rho_c}\right).$$

At $\rho=\rho_c$, $H=0$ and, for $\rho+p/c^2>0$, $\dot H>0$: contraction can reverse into expansion without a classical infinite-density singularity. In some closed LQC models both low-density recollapse and high-density bounce occur [20]. This is a theoretical precedent, not a consequence of equations (1)–(10) and not evidence of an observed previous cosmic bounce.

The finite limiting state should more precisely be called a nonsingular high-density state unless some geometric pathology remains. A vanishing expansion rate ($H=0$) does not imply all physical processes stop. If literally every physical degree of freedom is stationary and the dynamical laws preserve that state, no internal evolution can trigger a restart. A bounce must be dynamically allowed, possibly with the transition itself being the next physical change, rather than an observable period of absolute inactivity followed by an unexplained event.

There is also an entropy problem: ordinary contraction does not automatically reset the universe to the low gravitational entropy of the early universe. A viable cyclic cosmology must account for entropy accumulation, stability, inhomogeneities, anisotropies and the fate of black holes. A bounce is not by itself a complete cyclic theory.

### 8.4 Relationship to the budget

The proposed next connection is that a finite invariant measure of concentration or curvature might limit the local capacity for transformation and lead to reversal of contraction. This is open. In ordinary FLRW comoving coordinates $\alpha=1$ and a comoving observer has $v=0$ regardless of density. Consequently the geometric identity gives $f=1$, not a vanishing local process budget as density grows. This is a concrete reason why the current equation cannot by itself explain the cosmic bounce. It identifies exactly where a new physical postulate or derivation would be needed.

## 9. Finite mathematics and research roadmap

### Stage 1 — Mathematical consistency (baseline constructed)

- Preserve the three spatial contributions, lapse-based gravity term and process-rate term, normalized to one or $c^2$.
- Recover exact special relativity, weak-field limits, exterior Schwarzschild and Kerr relations, including frame dragging.
- Combine with existing quantum speed bounds under explicit assumptions; use integrated proper duration where appropriate.

### Stage 2 — Experimental consistency (initial literature comparison completed)

- Preserve published tests of relativistic rates, GPS, gravitational redshift, particle lifetimes and quantum speed limits.
- Treat strong-field observations as support for the geometry, not direct proof of the joint quantum budget.
- Future work: reanalyse datasets with uncertainties where possible, define actual observables and design a test of the combined bound that avoids conflating a clock's rate with an orthogonalization rate.

### Stage 3 — Finite formulation (next step; not yet performed)

Possible representation: replace a single real-valued estimate $x$ by a physically admissible range $X=[x_-,x_+]$ and propagate uncertainty using interval or affine arithmetic, keeping correlations and physical constraints. An affine representation can take the form $\hat x=x_0+\sum_i x_i\epsilon_i$, with $\epsilon_i\in[-1,1]$ shared across correlated quantities. This is a mathematical tool, not by itself a proof of discreteness. The physical resolution must be justified rather than set arbitrarily to a machine precision or to the Planck length.

Research questions:

- Can the gravitational allocation be defined using physically measurable reference comparisons or invariant quantities rather than an arbitrary lapse, while retaining all verified clock relations?
- Can the energy-dependent quantum bound be linked to a finite intrinsic capacity without assuming a universal rate for every system?
- Can an invariant finite density or curvature limit be derived and implemented consistently, not imposed as a numerical clipping operation? Candidate scalar measures must be chosen carefully: no single curvature scalar characterizes every spacetime.
- Can a proposed evolution rule preserve local Lorentz symmetry, causal structure, relevant conservation laws and quantum consistency in tested regimes?
- Can a nonsingular recollapse/bounce model account for entropy and make discriminating predictions? The conjecture that backward physical time travel is impossible would also require a separate causal analysis; it has not been derived here.

### Current status at a glance

| Claim | Status |
|---|---|
| Relativistic geometric budget identity | Exact for stated slicing and timelike worldline |
| Five nonnegative allocations | Valid in chosen standard Schwarzschild/Kerr exterior frames; not universal |
| Energy-dependent quantum orthogonalization bound | Established under its stated assumptions |
| Combined relative process-rate inequality | Derived from known relations in stated regime; not separately validated in strong gravity |
| One ontologically fundamental conserved process resource | Proposed interpretation, unverified |
| Time is nothing beyond physical change | Proposed operational/philosophical interpretation |
| Intrinsic finite precision of all physical quantities | Hypothesis; no universal minimum resolution established |
| Local processes stop at a black-hole horizon | Not predicted by GR; excluded for regular freely falling clocks in classical GR |
| Finite maximum density and cosmic bounce | Hypothesis with theoretical precedents; not derived from this budget |
| Future recollapse of our universe | Unconfirmed |

## 10. References

Numbered references are stable external URLs chosen and checked for this consolidated note. They support the underlying physics or reported experiments, not the entire proposed theory. Earlier conversational citations have been replaced with usable bibliographic links. Equations specific to the budget interpretation are algebraic rearrangements and are not attributed to these authors as an original theory.

1. Hossenfelder, S. (2013). *Minimal Length Scale Scenarios for Quantum Gravity*. Living Reviews in Relativity 16, 2. https://doi.org/10.12942/lrr-2013-2
2. Mandelstam, L. & Tamm, I. (1945). *The uncertainty relation between energy and time in non-relativistic quantum mechanics*. J. Phys. (USSR) 9, 249–254. Historical source; see review [4] for accessible discussion.
3. Margolus, N. & Levitin, L. B. (1998). *The maximum speed of dynamical evolution*. Physica D 120, 188–195. https://doi.org/10.1016/S0167-2789(98)00054-2 ; https://arxiv.org/abs/quant-ph/9710043
4. Deffner, S. & Campbell, S. (2017). *Quantum speed limits: from Heisenberg's uncertainty principle to optimal quantum control*. J. Phys. A 50, 453001. https://arxiv.org/abs/1705.08023
5. Lam, M. R. et al. (2021). *Demonstration of Quantum Brachistochrones between Distant States of an Atom*. Phys. Rev. X 11, 011035. https://doi.org/10.1103/PhysRevX.11.011035
6. Gourgoulhon, E. (2007). *3+1 Formalism and Bases of Numerical Relativity*. https://arxiv.org/abs/gr-qc/0703035 ; book: https://doi.org/10.1007/978-3-642-24525-1
7. *Numerically solving the relativistic Grad–Shafranov equation in Kerr spacetimes: numerical techniques* (2018). MNRAS 477, 3927. Kerr lapse and ZAMO definitions: https://academic.oup.com/mnras/article/477/3/3927/4963751 ; supplementary Kerr formulation: https://academic.oup.com/mnras/article/382/3/1041/1008327
8. Botermann, B. et al. (2014). *Test of Time Dilation Using Stored Li+ Ions as Clocks at Relativistic Speed*. Phys. Rev. Lett. 113, 120405. https://doi.org/10.1103/PhysRevLett.113.120405
9. Bailey, J. et al. (1977). *Measurements of relativistic time dilatation for positive and negative muons in a circular orbit*. Nature 268, 301–305. https://doi.org/10.1038/268301a0
10. Bothwell, T. et al. (2022). *Resolving the gravitational redshift across a millimetre-scale atomic sample*. Nature 602, 420–424. https://doi.org/10.1038/s41586-021-04349-7 ; NIST summary: https://www.nist.gov/news-events/news/2022/02/jila-atomic-clocks-measure-einsteins-general-relativity-millimeter-scale
11. Ashby, N. (2003). *Relativity in the Global Positioning System*. Living Reviews in Relativity 6, 1. https://doi.org/10.12942/lrr-2003-1
12. Delva, P. et al. (2018). *Gravitational Redshift Test Using Eccentric Galileo Satellites*. Phys. Rev. Lett. 121, 231101. https://doi.org/10.1103/PhysRevLett.121.231101
13. Everitt, C. W. F. et al. (2011). *Gravity Probe B: Final Results of a Space Experiment to Test General Relativity*. Phys. Rev. Lett. 106, 221101. https://doi.org/10.1103/PhysRevLett.106.221101
14. GRAVITY Collaboration (2018). *Detection of the gravitational redshift in the orbit of the star S2 near the Galactic centre massive black hole*. A&A 615, L15. https://doi.org/10.1051/0004-6361/201833718
15. LIGO Scientific Collaboration and Virgo Collaboration (2016). *Observation of Gravitational Waves from a Binary Black Hole Merger*. Phys. Rev. Lett. 116, 061102. https://doi.org/10.1103/PhysRevLett.116.061102 ; collaboration summary: https://ligo.org/science-summaries/gw150914/
16. Event Horizon Telescope Collaboration (2022). *First Sagittarius A* Event Horizon Telescope Results. I. The Shadow of the Supermassive Black Hole in the Center of the Milky Way*. ApJL 930, L12. https://doi.org/10.3847/2041-8213/ac6674
17. DESI Collaboration (2025). *DESI DR2 Results II: Measurements of Baryon Acoustic Oscillations and Cosmological Constraints*. https://arxiv.org/abs/2503.14738
18. Lawrence Berkeley National Laboratory (19 March 2025). *New DESI Results Strengthen Hints That Dark Energy May Evolve*. https://newscenter.lbl.gov/2025/03/19/new-desi-results-strengthen-hints-that-dark-energy-may-evolve/
19. Ashtekar, A. & Singh, P. (2011). *Loop Quantum Cosmology: A Status Report*. Class. Quantum Grav. 28, 213001. https://arxiv.org/abs/1108.0893
20. Ashtekar, A., Pawlowski, T., Singh, P. & Vandersloot, K. (2007). *Loop quantum cosmology of k=1 FRW models*. Phys. Rev. D 75, 024035. https://doi.org/10.1103/PhysRevD.75.024035

---

**Baseline decision:** use equations (1)–(10) as the mathematical starting point, retain the finite-precision and recollapse/bounce ideas as distinct hypotheses, and develop the finite formulation only after preserving the established physical limits. No claim of new experimentally established physics is made.
