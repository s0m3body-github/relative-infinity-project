# Can a clock and an electric receiver distinguish delayed changes?

[One delay, two training distances and two reserved clocks](baselines.md) · [Queue and published-data comparisons](../../../../../repo/continuity/composition.md)

[Production run on Brain](https://scheduler.invalid/?study=19be398a316147d29aed81b20a602b9e#studies) · [Frozen grid and criteria](protocol.md) · [Solver](solve.py) · [Automated comparison](../../../../../rip_queue/field_wave.py) · [Static study](../README.md)

**15 December 2026 · [Four completed studies on timing, refinement and support](followup.md)** · [Collection instructions](runs.md) · [Detector errors](instruments.md) · [Spatial convergence and support dynamics](spatial.md)

## Read the work in this order

The [eight static controls](https://scheduler.invalid/?study=3daac0da97c74e2b99b04f419ef6710f#studies) reproduced the earlier field tests and solar clock analysis. The [19-job pulse pilot](https://scheduler.invalid/?study=bc1744377e914a00a656f1d2137fdc5b#studies) verified the numerical accounting. It completed before the larger calculation began. At 128 cells per side all six pilot sequences favour retarded propagation over the instantaneous prediction on all five sensors. Both clocks prefer the input speed to the alternative. The worst error for each sequence is still 2.02% to 3.87% of the corresponding peak. The [pilot evidence](https://scheduler.invalid/api/runs/1209ca5db3da412792753c515824234c/evidence) records both resolutions.

**15 December 2026, completed at 19:42 UTC.** All 397 jobs finished. The [final comparison](https://scheduler.invalid/api/runs/1a91fe3307874707989281b8c574ca40/evidence) records a numerical gap. All 96 finest runs favour delayed propagation on all five sensors, and both clocks distinguish the two simulated speeds given the source motion. Only 59 meet the 1% limit on every sensor. The largest error fell from 6.949% at 256³ to 1.729% at 512³.

**[What the records teach us](results.md).** Without the emitter history, two synchronized clocks distinguish the speeds in all 96 finest runs. A time shift of 1/32 at one site makes every run favour the same speed. Setting the timing from the two electric receivers recovers all 96 for either sign of the shift. [Try the timing comparison](../../../../../build/field-and-observer/pulse/timing.html) · [Signed discrepancies](../../../../../build/field-and-observer/pulse/records.csv)

These are synthetic small-signal tests. The retarded integral and the field update share a physical model. Favouring the input speed tests the implementation and the proposed measurement protocol. It does not measure nature's speed of gravity or demonstrate a preferred global time. Nothing here changes the [binary radiation exclusion](../../../../../gravity/compact_binary/strong_fall/moving_shell/kick/README.md).

## What moves

Use a periodic cube of side 8 in empty reference units with $c=1$. The physical clock is an ideal, neutral, supported test oscillator. Its first-order fractional rate change at fixed position is $-\phi$, where $\phi$ is the perturbation of positive gravitational depth. Integrating between the start and the end at $t=4$ gives the local clock difference per impulse relative to the quiet run. These are local records, prior to transmitting the readings to a distant observer. The electric receiver records $E_x$. No receiver is fitted.

A relative material mode $q$ with unit effective inertia starts with $q=0$, unit velocity and both perturbation fields zero. Displacements are derivatives with respect to a small launch amplitude. The electric polarization is $qP\hat x$ with $P=g f_a$, $g=0.75$ and $f_a$ a normalized compact radial profile proportional to $(1-r^2/a^2)_+^p$. Its charge is $-q\partial_x P$, and its current is $\dot q P\hat x$. The mass perturbation is $qJ$ with $J=-b\partial_x(f_a-f_1)$ and $b=0.5$. The wider material moves oppositely. Each profile is normalized independently on the lattice. Both integrated source changes vanish and the supported mass dipole vanishes. The unsupported control drops $f_1$. This model specifies a single prepared normal mode. It assumes rigidity within the prescribed profile and does not model how a local trigger sets up that mode.

## Local update and feedback

With the empty initial fields and no incoming disturbance, use

$$
 \dot E=\nabla\times B-\dot q P\hat x,\qquad
 \dot B=-\nabla\times E,\qquad
 \dot\phi=v^2\pi,\qquad
 \dot\pi=\Delta\phi+qJ,
$$

$$
 \ddot q=-\omega^2q+\int(P E_x+J\phi)\,d^3x .
$$

The velocity and electric source are updated with the same displacement increment. The divergence of $E+qP\hat x$ therefore remains zero with the paired backward divergence and forward curl. The scalar potential has a hypothesized wave equation. Linearizing around empty fields removes quadratic electric energy from its first-order source. A finite background field, tensor stress and the gravitational effect of the energy of the wave are open extensions. The model describes a prescribed support and relative recoil. It has no separate dynamical elastic support medium.

At integer time levels define $X=(E,\phi,q)$ and at intervening half levels $Y=(B,\pi,\dot q)$. In the quadratic potential use $\int(E^2+|\nabla\phi|^2-2qJ\phi)+\omega^2 q^2$. The kinetic form is $\int(B^2+v^2\pi^2)+\dot q^2$. The staggered invariant is half the kinetic form on $Y_{n-1/2}$ plus half the bilinear potential form on $(X_n,X_{n-1})$. Subtracting successive values cancels the paired curls, gradients and source forces. When prescribed motion suppresses both returning forces, subtract the external work, minus the omitted force times the average of the two half-step velocities and the time increment. The code checks this invariant and Gauss's law every quarter of the simulation. The initial reference energy is $1/2$.

## Independent observation calculation

For a radius $r>a$ and recorded $q(t)$, the scalar convolution with a normalized spherical profile is

$$
 \psi(r,t)=\frac{1}{r}\int_{-a}^a K(w)q(t-(r+w)/v)\,dw,\qquad
 K(w)=\frac{\Gamma(p+5/2)(1-w^2/a^2)^{p+1}}{4\pi a\sqrt{\pi}\Gamma(p+2)} .
$$

It follows by integrating the retarded kernel over solid angle. The solver uses zero prehistory. Integration by parts moves time derivatives onto the kernel. Ten-point Gauss quadrature integrates each polynomial segment of the linearly interpolated source. The interpolation error remains. With $\mu=x/r$, Maxwell propagation has $v=1$ and

$$ E_x=g[(\mu^2-1)\psi_{tt}+(1-3\mu^2)\psi_r/r]. $$

The clock record is $b\mu\,\partial_r(\psi_a-\psi_1)$ at the trial scalar speed, with the second term absent for the unsupported source. The purely instantaneous control sets the source history to its current value in the entire integral and drops the derivative terms of that history. It predicts zero supported clock response outside the source. Compare the signed traces at $(2,0,0)$ and $(1.5,1.5,0)$, plus the transverse electric receiver at $(0,2,0)$. The nearest periodic image cannot contribute by $t=4$ at continuum speed. The lattice stencil admits short early tails. Each packet preserves their maximum before the corresponding continuum front, including mesh effects at onset.

## Continue from any project session

Use the [queue guide](../../../../../ansible/README.md#queue-a-whole-study). The read-only status command needs no submission credentials. The fetch option verifies and saves completed evidence without acknowledging or deleting it.

~~~sh
python3 -S -m rip_queue.client studies 19be398a316147d29aed81b20a602b9e
python3 -S -m rip_queue.client studies 19be398a316147d29aed81b20a602b9e --fetch
python3 -S -m rip_queue.client fetch 1a91fe3307874707989281b8c574ca40
~~~

The last command fetches only the final comparison. Use the full collection for the [receiver analysis](results.md#reproduce-the-review). For a pinned replay use the original revision and default key to locate the existing study. Give an explicit new request key only for a deliberate repeat. The numerical tests use the locked NumPy and Numba environment. On this controller run the following from the root.

~~~sh
OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 build/lunar-rotation/env/bin/python -B -m unittest rip_queue.test_field_pulse
~~~

The [production graph](../../../../../rip_queue/studies/pulse-production.json) orders the calculations. Rows at different temporal steps or mesh sizes share physical inputs. The pilot repeats some of them and never contributes extra measurements.
