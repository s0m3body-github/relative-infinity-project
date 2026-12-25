# Can a frozen decoder transfer from timed pulses to a moving pilot?

**Relative Infinity™ · 25 December 2026 UTC**

In the [three-use study](restore-forecast.md), the fixed one-sample decision fell to chance on use two while a comparison of the complete traces still found the signs separated. This motivated a new prediction by OpenAI Codex within Martin Hajduch's pilot experiment. The [inertia comparison](deadline-forecast.md) at energies 16 and 64 has already started. Neither is used as training or counted as a fresh decoder test. The trials specified here have not been run.

## Train only on timed records

Use the previously saved fine Fourier traces of the smooth externally scheduled H pulses, initial offsets $\pm\pi/2$, supplied pilot at zero, calibrated apparatus and $b=1$. At use $j$, retain all templates of length $j$ including every old offset and every possible earlier sign. Store with each template the current sign. Each trace consists of both oscillator coordinates at $x=1$ sampled from 2 through 6 every $1/8$.

For an observed current trace and use number, take the minimum maximum-coordinate distance to each of the two sets. Output the nearer sign, positive in a tie. Use the specified simulated numbers as a fixed numerical table. Give no new calibration, energy label, earlier labels, angle or history to this decoder. Count a decision robustly correct only if the distance to the false class exceeds distance to the correct class by more than twice the sum of the $10^{-6}$ coordinate error and the [four-grid allowance](restore-forecast.md) for the new trace. A robust wrong call has the reverse strict inequality. Keep all other cases unresolved. Also report the original single threshold on exactly the same observations.

## Withhold both apparatus and source conditions

Use the same three station times and four grids with a smooth moving controller at normalized incident energy **32**. Cross the two old offsets with a new common registration perturbation $\pm\pi/128$ added to the old apparatus alone at installation, once per history. Keep the pilot tied to the new source. All four offsets and independent sign sequences are equally weighted. These are 32 three-sign histories with shared prefixes. Feed the original post-calibration state into each history and preserve every mechanical state across its uses. Follow the established energy, momentum, angle and deadline gates. Preserve a lost trial in every subsequent denominator.

Predict robust identification of every first and second sign with the fixed trace table, and higher second-use success than the original single threshold. Require the lower score of the new rule above the upper score of that threshold on use two. The third use is a separate exploratory stress test. Record earliest deadlines lost and keep the signed worst margin at each use. A positive result applies only to this finite list, actuator shape, fixed use count and error model. It does not cover a continuous interval of phase error or supply the pilot's relation to the source.
