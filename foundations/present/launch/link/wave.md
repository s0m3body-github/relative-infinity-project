# Can one material clock change another's reading?

[Design](protocol.md) · [Wave solver](link.cpp) · [First measurements](link.json) · [Causal replay](cone.json) · [Single material alternative](contact.md)

The [earlier link](../impact/synchronization.md) delivered delayed phases to three prescribed moving displays. The displays had no influence on the carrying fields. Here we start with two stationary, spatially separated concentrations of matter. Both can radiate, absorb and recoil. Read the field at the **original** receiver location. A change there can include motion of the body past the station.

## A symmetry that prevents an optical reading

Take two copies of the [earlier matter](../interaction.md) with one common wave $A$. For a cost $\sum_i|\psi_i|^2|A|^2/2$, the two matter fields can be rotated independently. In particular a rotation of the left clock and its derivative leaves its density, the complete wave and the right clock unchanged. The rotated solution has the same right record under any fixed incoming wave. This also follows by induction on the original two input layers. It excludes communication of that phase through this density interaction, including with a strong incident beam. A reference interacting directly with the complex matter can break the hypothesis.

Instead put $B_i=A-\kappa\psi_i$ and take $g=1$. The energy density consists of the usual half squared time derivatives and gradients of all three complex fields plus

$$
V=\tfrac12\sum_i\left(\rho_i-\rho_i^2+\rho_i^3+\rho_i|B_i|^2\right),
\qquad \rho_i=|\psi_i|^2 .
$$

Write complex fields as pairs of real components. Differentiating both factors in the last term gives

$$
\begin{aligned}
(\partial_t^2-\partial_x^2)\psi_i
  +(1-2\rho_i+3\rho_i^2+|B_i|^2)\psi_i-\kappa\rho_i B_i&=0,\\
(\partial_t^2-\partial_x^2)A+\sum_i\rho_i B_i&=0 .
\end{aligned}
$$

With zero initial wave the source is $\kappa\sum_i\rho_i\psi_i$. Its orientation now matters. Initially preparing undressed matter in this coupled theory stores interaction energy. Radiation can leave the cores without a subsequent external switch. These equations assume a positive interaction and a common speed. They do not establish which interaction acts in nature.

For $q_i=\operatorname{Im}(\psi_i^*\dot\psi_i)$ and $j_i=-\operatorname{Im}(\psi_i^*\partial_x\psi_i)$, direct substitution gives

$$
\partial_t q_i+\partial_xj_i=\kappa\rho_i\operatorname{Im}(\psi_i^* A).
$$

The wave has the opposite sum of the two sources. One common phase symmetry remains and it is **total** charge that is conserved. Spatial and time translations give the integrated momentum $-\sum_f\int\operatorname{Re}(\dot f^* f_x)\,dx$ and energy, including the interaction. The detector channels include the local factor determining the torque. The first channel alone is the density of the material at the receiving station.

## Evolution and checks

Use the resting profiles in [the launch experiment](../interaction.md), with a cosine-to-the-fourth taper from radius 16 to 20. Both clocks have the same frequency in each experiment. They occupy distinct matter channels so they can exchange information only via the wave. The slower-hand trial uses frequency 0.90. Prepare a left phase of $-m\pi/8$ for $m=0,\ldots,15$ and repeat zero at 16. The main hand at 0.96 would complete exactly 16 turns during 15 of the slower one's undisturbed turns. The ratio is a calibration of two separate preparations. Neither oscillator is forced to maintain it after release.

At each tick the restoring terms equal $H(U)U$ with $U=(\psi_1,\psi_2,A)$ and

$$
H_{ii}=1-2\rho_i+3\rho_i^2+|B_i|^2+\kappa^2\rho_i,\qquad
H_{iA}=H_{Ai}=-\kappa\rho_i,\qquad H_{AA}=\sum_i\rho_i .
$$

The other entries are zero. The quadratic form of this matrix is a sum of nonnegative terms because $1-2\rho+3\rho^2>0$ and the coupling part contains $\sum_i \rho_i|v_A-\kappa v_i|^2$. The local solve is well defined. For pitch and time step $h$,

$$
(I+h^2 H(U_j)/2)(U_j^++U_j^-)=U_{j-1}+U_{j+1}.
$$

Solve by eliminating the two material components and dividing by the remaining scalar at the same site. The initial lower layer is half the computed neighbour sum after inversion minus $h\dot U_j$. This enforces the specified centred initial derivative. The independent step uses ordinary explicit leapfrog with $\Delta t=h/2$, the same spatial stencil and $H$ evaluated on the present fields. The two updates share the force implementation. The ends of the computational domain stay outside the reach of the initial fields throughout the flight. The energy diagnostic uses bond differences, momentum uses centred gradients and the velocity uses both time neighbours. The quoted balance errors are maxima at intervals of eight time units.

## A signed response at a price

At spacing 56 with $\kappa=1/8$ the following are receiver intensities for $m=1$ minus $m=0$. The central sample is at launch-chart time 96. Each extremum uses the largest absolute difference on integer samples, with its sign retained.

| Step | Pitch | Time 96 | 80–112 | 120–144 |
|---|---:|---:|---:|---:|
| Two layers | 1/16 | −0.00176926 | −0.00250747 | −0.00779838 |
| Two layers | 1/32 | −0.00166738 | −0.00231845 | −0.00709018 |
| Two layers | 1/64 | −0.00164173 | −0.00227025 | −0.00690930 |
| Half step | 1/64 | −0.00163215 | −0.00226683 | −0.00683860 |

The two primary maxima in the middle window both occurred at 112. The finer maximum moved to 80. The delayed window permits the common wave to travel back to the first clock. At 1/32 the sign at 96 reverses at spacings 52 and 60, giving +0.00077902 and +0.00079773. The primary time is an external diagnostic. [The next test](contact.md) dispenses with the common sampling time.

At time 96 and 1/32, the least separation between two of the sixteen material intensities was 0.00013465. Including both quadratures of $\psi_R^*A$ raised the minimum maximum-coordinate separation to 0.00225275. The smaller number was only 0.00002167 at 1/16. All passed the $10^{-6}$ within-grid screen. Separation within one grid does not imply reliable transfer to another.

At 144 for $m=1$, spacing 56 and pitch 1/32 the two matter momenta are +0.019955 and −0.030085. Radiation carries +0.010133. It has energy 0.163894 and charge 0.184120 while the total matter charge changed by −0.184057. The receiver's intensity centre moved −1.302 units. The following absolute drifts compare the same preparation.

| Trial | Energy | Total charge | Momentum |
|---|---:|---:|---:|
| Reciprocal, 1/32 | 0.00002330 | 0.00006297 | 0.00000329 |
| Reciprocal, 1/64 | 0.00000581 | 0.00001576 | 0.00000081 |
| Half step, 1/64 | 0.00000022 | $<2\times10^{-13}$ | 0.00000024 |
| Emitter reaction removed, 1/32 | 0.089934 | 0.099965 | 0.007314 |

Removing the force on the emitter still gives a visible response while spoiling all three balances. The extra source of energy and charge would need its own dynamics. The common rotation, absent emitter, reduced coupling, density-only and full-turn controls remain in the [record](link.json).

## Was there an early signal?

The first exact comparison failed twice. Before the earliest allowed central arrival, two half-step pairs on different workers differed by $3.44\times10^{-15}$ and $7.08\times10^{-15}$ at pitches 1/8 and 1/16. The first difference appeared by the first time unit. Retain the review flag.

At release the two lower layers can differ at most out to radius 20. A local inverse reads only the current site and immediate neighbours. Induction therefore gives the support bound $|x|\le20+kh$ after $k$ updates at fixed arithmetic. The half-step diagnostic has a **numerical** bound at speed two. It cannot certify exact physical light-speed causality. For the primary step the bound is one.

In [paired executions](cone.cpp) every site beyond this bound agreed exactly, including both initial layers. All 612,896,512 site comparisons passed and all 28 intentionally changed local controls were detected. Compiling the original solver and running both phases together also removed the early discrepancy. The native repeats recovered both earlier numerical variants at 1/8. At 1/16 the five native repeats recovered only the second early record exactly. Disabling contraction with a generic build gave a common third result at each resolution. This locates a dependence on numerical implementation. It does not isolate a particular processor instruction or recover every earlier variant.
