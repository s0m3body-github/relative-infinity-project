# Which contacts support a moving star?

[Consolidation follow-up](../../../../../synthesis/consolidation/README.md) tests whether a stress response inside the star can preserve the exterior clock and reconcile the two measures of mass.

21 December 2026 · [Earlier finding](../results.md) · [Growth, paths and retained records](../../../../../foundations/local_dynamics/cell_growth/README.md) · [Scheduled runs](../../../../../foundations/local_dynamics/cell_growth/runs.md)

The [previous comparison](../results.md) held a 64-stage clock fixed. Reusing the support factor once met all three pulsar magnitude limits for every eligible input. Requiring it at every stage missed at least one limit for every input. Here we ask whether the same mechanism can survive independently specified matter, coasting inertia, and observations of real stellar masses.

## From connections to tension

For $x=u/(2n)$, one stage takes a fraction $x$ from supply and adds it to required work. The rate is $f=[(1-x)/(1+x)]^n$. Assign each independent load-bearing bond a blocking probability $x^2$ from two independent ends. A strand provides unit tension if its path clears. Repeated visits to an unchanged bond encounter the same state. With $k$ distinct obstructions the mean tension is $T=(1-x^2)^k$. This assumes parallel strands contribute additively and one broken contact interrupts its strand. It does not derive tension from the clock alone.

Hold $n=64$ and try $k=1,2,4,8,16,32,64$. Retain the fixed-tension, one-stage, and continuous reciprocal controls. Sixty-four independent obstructions can also represent refreshed contacts. The [growth experiment](../../../../../foundations/local_dynamics/cell_growth/loaded.py) measures a distribution of contact counts on closed walks. It has no assumed one-to-one correspondence with stellar matter.

If neighbouring operations share their common gate, both can run at rate $s=f^2/T$ in a homogeneous patch when every private probability is feasible. A trapped mode of fixed action between two ends has energy $s/L+TL$. Minimizing gives $L=f/T$ and minimum energy $2f$. The spatial scale $h=T/f$ now follows from the same gate and the specified material energy. This construction needs local renewal between attempts. We retain the persistent gate and impossible-probability checks separately. The [five intermediate cases](campaign.py) carry their own scale through the existing S2 fit and all 24 variants of the shadow reduction. The original cases reuse the [frozen controls](../results-20261221.json).

## A material fixed before checking fall

[Equations](matter.py) · [Mass selection](campaign.py) · [Comparison](compare.py) · [Regression tests](test_material.py)

Take cold fermions with two spin states and occupation up to $X=p_F/(mc)$. This uses the conventional phase-space counting rule, dispersion and Pauli exclusion. Let $b$ be rest mass per occupied particle including any neutralizing material, $\delta=m/b$, and $\rho_0=b(mc/\hbar)^3/(3\pi^2)$. In units of $\rho_0 c^2$ a repulsive contact energy $\lambda X^6/2$ gives

$$
\epsilon=(1-\delta)X^3+3\delta\int_0^X t^2\sqrt{1+t^2}\,dt+\lambda X^6/2,
\qquad
P=\delta\int_0^X\frac{t^4}{\sqrt{1+t^2}}\,dt+\lambda X^6/2 .
$$

Differentiating energy at fixed count gives this pressure and $(\epsilon+P)/X^3=1+\delta(\sqrt{1+X^2}-1)+\lambda X^3$. For neutrons set $b=m_n$ and use $\lambda=0,0.25,1,2,4,8,16$. This is a declared sensitivity grid. The repulsion strengths are independent assumptions. For the inner companion set $m=m_e$, $b=2m_u$, $\lambda=0$. The cold helium control omits the thermal envelope, burning history and composition gradient. Its spectroscopic miss would identify a stellar-model problem shared with any reference using that approximation.

Keep the [field work and isolated exterior](../derivation.md). In units $G=c=1$, write $A=-d\log f/du$, $B=d\log h/du$. Solve $u'=-Q/r^2$, $Q'=4\pi r^2 f h^3(A\epsilon+3BP)$ and $P'=A(\epsilon+P)u'$. Initial data are zero enclosed charge and a central chemical potential. Shoot for $u_s=Q_s/r_s$. Independently use radius and log enthalpy as integration coordinates. Run the same material through the ordinary spherical Tolman–Oppenheimer–Volkoff equations in areal radius. Preserve the [free-neutron control](https://www.mdpi.com/2218-1997/11/8/276).

At each sampled change of sign in mass minus target, solve the bracket and record rising and descending branches. A sampled peak below a heavy pulsar does not certify a maximum. An increasing branch is a necessary screen in this analysis and has no stability proof. The coarse sampling can miss narrow branches. The code flags solver disagreement and retains both original input sequences.

## Transported inertia

For a uniform small velocity, the linear momentum density of an isotropic packet under the common Lorentz boost uses energy plus the stress in the direction of motion. At fixed material count the stress follows from the pressure derivative above. With $dE=4\pi r^2fh^3\epsilon\,dr$, $dp=12\pi r^2fh^3P\,dr$ and $dF=Q^2dr/(2r^2)$, the material contributes $dE+dp/3$. The scalar gradient stress has trace minus its energy. Its angular average contributes $2dF/3$ to inertia. Include the exterior $Q_s^2/(2r_s)$. The stationary virial identity $\int dp=\int dF$ makes the sum equal to total work. The independent moment check uses [the identity for $W/q$](../derivation.md#when-total-work-is-the-inertia). This is conditional on the [common boost](../../moving_shell/derivation.md) and complete stress conservation.

As an adverse competing law let each packet move through a stationary medium at local speed scale $s=f/h$. Weight both inertia contributions by $1/s^2$ before integrating, including the exterior. This imposes a preferred rest frame. The comparison tests its consequences without assuming either prescription has been derived from a microscopic boost symmetry. The TOV control uses universal free fall. No stellar rotation or time-dependent material response has been solved.

## Independent observations and rejection rules

* Use the [J0337 timing masses](https://arxiv.org/pdf/1401.0535#page=8) of $1.4378\pm0.0013$ and $0.19751\pm0.00015$ solar masses for the pulsar and inner companion. Keep central and both one-error endpoints in each coordinate. Use $GM_\odot=1.3271244\times10^{20}$ SI and require a subluminal equator at 2.73258863244 ms. Applying the timing masses to the isolated active charge is conditional on weak-companion and orbital calibration assumptions.
* Retain the [Kaplan et al. optical gravity](https://arxiv.org/pdf/1402.0407#page=4) $\log_{10}g=5.82\pm0.05$ in cgs. Compare $c^2 A_s u_s/(h_s r_s)$ and the corresponding TOV surface acceleration using each separately derived radius. Mark the two-width gate explicitly. The radius inferred from this same spectrum is not another observation.
* Use the [J0740 timing mass](https://arxiv.org/abs/2104.00880) $2.08\pm0.07$ solar masses as a separate plausibility check on the neutron material. Require a sampled solution at or above 1.94 solar masses to credit a witness. This assumes the same material across pulsars and a transferable timing calibration.
* Keep all [three overlapping timing reductions](../../limits.csv). The signed differential acceleration relative to a common outer source is $10^6[(M_I/q_I)/(M_P/q_P)-1]$ ppm. Retain the dilute limit and the [earlier companion brackets](../results.md), even if the cold optical calibration fails. Propagate coordinate disagreement and check the independent moment identity on the closed branch. These are numerical diagnostics, separate from observation uncertainties. The two Nançay analyses share data. The one-parameter comparison assumes equivalent companion responses and weak orbital mass conversion. A large inertia mismatch challenges this conversion too.
* Report timing alone, timing with mass and optical checks, and the same choice with both nominal image intervals. The S2 flagged position remains visible. This retrospective screen cannot establish a preference by counting models. The registered simulator, including the original Mercury failure, runs separately in both preparations.
