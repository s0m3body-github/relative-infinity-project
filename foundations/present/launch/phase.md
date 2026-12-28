# Can two balanced beams steer a clock?

[Phase forecast](phase-plan.md) · [Scattering and evolution](phase.py) · [Controls](phase.json) · [Duration forecast](turn-plan.md) · [Intermediate lengths](turn.json)

Send equal pulses from opposite sides. Each contains the same energy and carries the opposite momentum. Rotate the two real components of just one pulse by a quarter turn. Before overlap the incoming energies, intensities and momentum densities are unchanged everywhere. Once they meet, the force can tell the difference.

This is a classical example of [Hidden Phase](../../process_budget/realization/README.md). Local energies fail to specify what will happen in a future encounter. A joint rotation of both components leaves the coupling invariant. A relative rotation can change the light returned to each side. The two preparations agree on isolated stress readings and differ in their full state.

## An independent prediction

Freeze the resting matter density to leading order in incident amplitude. Each signed component of the weak wave obeys

$$
A_k''+[k^2-g\rho_0(x)] A_k=0 .
$$

Write the time dependence as $\exp(-ikt)$ and the right-moving wave as $\exp(ikx)$. Let $r,t$ be the reflection and transmission amplitudes of this real, even potential. For incoming amplitudes $1/\sqrt 2$ and $e^{i\phi}/\sqrt 2$ the outgoing left and right amplitudes are

$$
L=\frac{r+t e^{i\phi}}{\sqrt2},\qquad B=\frac{t+r e^{i\phi}}{\sqrt2}.
$$

With zero incoming momentum, the matter receives the opposite of the outgoing radiation momentum. Per incident energy its impulse is

$$
|L|^2-|B|^2=-2\,\operatorname{Im}(r^*t)\sin\phi .
$$

The energy that moves the body comes from the beams. There is no reactionless propulsion. Separate radiation channels that couple only through the sum of their intensities have no interference term.

The [stationary solver](phase.py) propagates even and odd solutions across constant-density slices out to 48. At the endpoint each parity amplitude is $e^{-2ikx}(ikA+A')/(ikA-A')$. Their half-sum and half-difference give $r,t$. Weight the impulse by $k^2|\widehat A(k)|^2$ including the negative-frequency tail. The transform of the cosine-to-the-fourth envelope is a sum of five shifted sinc functions. The integration uses signed frequencies from −4 to 4. Check spectral normalization, flux, relative quadrature and two resolutions. No observed displacement enters this calculation.

| Relative phase or control | Matter momentum / incident energy | Outgoing radiation momentum / incident energy |
|---|---:|---:|
| +π/2 | −0.784599 | +0.784959 |
| −π/2 | +0.784599 | −0.784959 |
| 0 | Within $10^{-15}$ of zero | Within $10^{-15}$ of zero |
| π | Within $10^{-15}$ of zero | Within $10^{-15}$ of zero |
| Separate channels | Within $10^{-15}$ of zero | Within $10^{-15}$ of zero |

For $g=3$, $u=1$, $D=56$ and $a=0.4$, the weak static forecast for +π/2 was **−0.781634**. Doubling scattering resolution changed it by −0.0000263. The table uses incident energy 1/256 and pitch 1/32 in the nonlinear field. Radar saw velocities ∓0.003124 in the first two rows. At energy 0.2 the transfer fell to −0.636884 for the positive turn. The static scatterer has a limited range of validity.

Radiation pressure and long-lived internal excitations of charged solitary waves have established precedents. [Perturbations of Q-balls](https://arxiv.org/abs/2405.06591) investigates radiation in a nonlinear scalar theory. Here a separate two-component field scatters through a density coupling. This test makes no claim of experimental novelty or quantum coherence.

## The pulse duration can reverse the sign

With energy fixed at 0.2, the positive quarter turn gave total matter momenta −0.127377, −0.079522, −0.011795 and **+0.044136** at lengths 56, 112, 224 and 448 on pitch 1/32. The opposite turn reversed each. The two long pulses do not preserve an interference pattern at a moving point. At position $X$ the relative phase is $\phi-2kX$. This supplies a feedback mechanism even without modifying the source.

We tested a reduced model before opening 17 additional lengths. Use $R=|r|^2$ and $C=-2\operatorname{Im}(r^*t)$ at the central carrier, and let $J_\pm$ be the local incident intensities of the two pulse envelopes. For $\phi=\pi/2$ integrate

$$
\dot X=\frac{P}{\sqrt{M^2+P^2}},\qquad
\dot P=2R(J_+-J_-)+2C\sqrt{J_+J_-}\cos(2kX).
$$

A second moving model also multiplies $J_\pm$ by $(1\mp v)/(1\pm v)$. The body mass is its independently prepared rest mass. Both models neglect internal motion and the delay and frequency dependence of the scattering amplitudes. The comparator is the total matter momentum of the field at pitch 1/16.

| Prediction | Mean absolute error in momentum | Wrong signs out of 17 |
|---|---:|---:|
| Stationary spectrum | 0.19912 | 12 |
| Moving point in the pattern | 0.02938 | 6 |
| Also transform local intensities | 0.03008 | 6 |

The field first changed sign between the new samples at **240 and 248**. Both moving approximations turned positive between 72 and 144, then incorrectly turned negative again between 384 and 416. Each missed 144, 192, 232, 240, 416 and 480. Position feedback improves the scale but fails to predict the reversal reliably. The [separate momentum test](signs.md) asks which momentum a physical clock actually follows.
