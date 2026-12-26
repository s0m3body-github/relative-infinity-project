# What frequency does the clock measure?

22 December 2026 · [The colleague’s question and the model](../../../../repo/publication/drafts/hidden-phase/What-keeps-a-particle-together.md) · [Calculation](frequency.py) · [Signed results](frequency.json) · [Preparation study](identity.py)

**The receivers follow the energy change per unit of conserved amount at fixed momentum.** On this family of waves the distinction from total rest energy is large enough that the two interpretations predict opposite changes when we increase the size of the pattern. All the numbers here are dimensionless model results.

## What was independently checked

A colleague reported implementing the equations with a Fourier split-step method and inferring the initial norm 2.4 from the text. [Supplied numbers](reported.json) · [Our three meshes](gaussian.json). We have the reported numbers and a description of their method. We have not received or executed that code. This is a reported reproduction of two Gaussian preparations and their linear controls. It supplies no independent physical measurement or test of the other preparations.

| Reading | Project fine grid | Reported Fourier result |
|---|---:|---:|
| Width 1.4, retained, interaction on | 89.196005% | 89.196% |
| Width 1.4, retained, interaction off | 9.842619% | 9.842% |
| Width 2.8, retained, interaction on | 95.977091% | 95.978% |
| Width 2.8, retained, interaction off | 19.524181% | 19.523% |
| Width 1.4, predicted rate | 0.86017635 | 0.860179 |
| Width 1.4, measured rate | 0.86202582 | 0.862027 |
| Width 2.8, predicted rate | 0.83872166 | 0.838720 |
| Width 2.8, measured rate | 0.83883897 | 0.838823 |

The last discrepancy is +0.00001597, comparable with our last grid change of +0.00001582. A last grid change is a sensitivity check, not a rigorous uncertainty interval. Both implementations report the same sign of the narrow wave’s departure from the ideal stationary rate. This persists at roughly 0.00185, much larger than the difference between implementations. The input is still evolving. Repeating the rounded two-receiver arithmetic also gives 0.371360976 and 0.766317885. The colleague did not rerun the emission dynamics.

## Why the circle is interesting

For the isolated rest solution at unit coefficients,

$$
E_0=4\sin(Q/4),\qquad \omega_0=\cos(Q/4),\qquad (E_0/4)^2+\omega_0^2=1.
$$

This circle is an exact restriction on the branch. All three of our local interactions share it because the two intensities are equal at rest. The interactions give different moving clocks. Even the scale is conditional. At constant reversal rate $m$ and nonlinear strength $g$ the circle becomes $(g E_0/4m)^2+(\omega_0/m)^2=1$. The upper frequency is already the gap of the linear system. The relation by itself cannot explain that scale, select the interaction, or establish a universal computation budget. The maximum energy applies to this branch of a single pulse. The equations permit many separated pulses.

The identity $\omega_0=dE_0/dQ$ has a broader explanation. A steadily translating localized state with uniform phase rotation at its centre is stationary under variations of $E-VP-\Omega Q$ at fixed multipliers. Here $P$ generates spatial translations and $Q$ generates a common phase rotation in our Hamiltonian conventions. For nearby such solutions this gives

$$
dE=V\,dP+\Omega\,dQ,\qquad
V=\left.\frac{\partial E}{\partial P}\right|_Q,\quad
\Omega=\left.\frac{\partial E}{\partial Q}\right|_P .
$$

This uses translation and phase symmetry plus the travelling solution, without requiring the relativistic dispersion relation. The rest identity has precedents in other soliton systems, including [Q-balls in the review by Nugaev and Shkerin](https://arxiv.org/abs/1905.05146). For the opposite-direction branch substituting $E^2=P^2+E_0^2$ gives $\Omega=\omega_0/\gamma$. Varying $Q$ at fixed velocity instead also changes $P$ and gives a different answer.

The calculation varies the profile parameters $a,s$ in two directions, integrates $E,P,Q$ and solves the two equations for the two derivatives. It compares with pre-existing received phases. For $a=0.60$, $s=0.4$ and weak reciprocal coupling 0.001,

| Interaction | Energy slope at fixed momentum | Slope at fixed launch parameter | Reconstructed centre frequency |
|---|---:|---:|---:|
| Opposite only | 0.766305 | 0.888914 | 0.766318 |
| Same-direction share 1/3 | 0.731206 | 0.933159 | 0.731241 |

The second example matters. The derivative interpretation survives even where the usual relativistic clock factor fails.

## Could the resting clock count total energy?

For each strength, use one resting receiver reading at $a=0.60$ to calibrate a single proportionality constant. Transfer it to $a=0.85$ using either the ratio of slopes or the ratio of total rest energies. This is retrospective. The simulation readings were available before the comparison was designed.

| Coupling | Clock at 0.60 | Predicted by slope at 0.85 | Predicted by total energy at 0.85 | Receiver at 0.85 |
|---|---:|---:|---:|---:|
| Linear response limit | 0.825328 | 0.659977 | 1.098134 | 0.659979 |
| 0.001 | 0.825342 | 0.659988 | 1.098152 | 0.660047 |
| 0.004 | 0.825545 | 0.660150 | 1.098422 | 0.661071 |
| 0.016 | 0.828708 | 0.662680 | 1.102631 | 0.676568 |

This rules out one identification of this classical field phase with a total-energy clock. It says nothing against the quantum propagation phase $E_0 t/\hbar$ of a resting energy eigenstate. A real atomic transition compares levels separated by $\Delta E$ and its angular frequency is $\Delta E/\hbar$. See the [clock and propagation phase distinction](https://www.phys.ens.psl.eu/~cct/articles/Class_Quantum_Grav/0264-9381_28_14_145017.pdf). No quantization of $Q$, physical units for an increment of $Q$, transition selection rule or calibrated material receiver has been derived here. Strong readout moves the system off the undisturbed family.

## Why the next comparison holds energy fixed as well

[All 240 formation calculations and the reduction](formation.json) cover 80 settings with three meshes each. Thirteen met the late diagnostic and [twelve passed in both windows](second.json), all with smooth, equal-phase, overlapping inputs. The screen selects a stationary object at the origin. Other preparations can leave moving or oscillating remnants that it misses. Each nonlinear law produced qualifying examples. Known results on [soliton resolution under specific assumptions](https://arxiv.org/abs/1807.00623) give an additional reason to be cautious about calling this creation of a particle.

At equal initial norm the two original widths **did not have equal energy**. Write $u=f(x)e^{ikx}$ and $v=f(x)e^{-ikx}$ with $f$ proportional to $\exp(-x^2/2w^2)$ and $\int 2f^2 dx=Q$. Momentum and net current vanish by symmetry. For all three nonlinear laws,

$$
E(w,k)=Q[k+\exp(-k^2w^2)]-\frac{Q^2}{4\sqrt{2\pi}\,w}.
$$

The energy at zero gradient therefore depends on width. For each larger width choose the unique nonpositive gradient giving $E(1.4,0)$ and check the resulting integrals before scoring. The derivative with respect to $k$ is positive on the negative half-line. The linear controls share the launch fields and have a different Hamiltonian. This matching fixes three integrated quantities, leaving other possible invariants and phase structure free.

The [scheduled comparison](identity_score.py) measures the retained energy, amount, phase and escaped energy as well as receiver readings at two distances. It compares widths 2.8 minus 1.4 with time, aperture and grid sensitivities. The other widths test whether any apparent clustering persists. A stable difference would show that these three totals alone cannot select one stationary object under these preparations. Agreement would be a reason to test more preparations. It would not prove a discrete spectrum.
