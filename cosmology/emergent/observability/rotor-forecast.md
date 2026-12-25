# Can a phase reference survive its own measurement?

**Relative Infinity™ · Active Observability · 25 December 2026 UTC**

The [binary test](reference-forecast.md) used saved traces of a [fixed sensor](selective-forecast.md). Its exact score and randomized replay are already known. We now give the reference local inertia. These dynamics and all comparisons below are untested at registration. OpenAI Codex contributed to this candidate mechanism and test.

## A physical reference

Retain the [closed system](local-forecast.md), positive $g$, and both directions of the material–field interaction. Each point has its own angle $\phi(x)$ and conjugate momentum $\ell(x)$. Write $b=1/I$ for inverse inertia per unit length. Add $b\ell^2/2$ to the density. Replace $Y$ everywhere by

$$
B(\phi)=\begin{pmatrix}0&-i e^{-i\phi}\\i e^{i\phi}&0\end{pmatrix},\qquad
R=-2\operatorname{Im}(u^\dagger Bv),\qquad
\phi_t=b\ell,\quad \ell_t=-gf^2\partial_\phi R.
$$

There is no angular spring, external alignment field or transport between rotors. Initial $\phi$ is uniform and $\ell=0$. Preparing that order may cost work outside the model. The actuator, material and field start as before. Initially $c^\dagger Bc=2h\cos\phi$. This initial projection alone need not describe the later signal.

Check total energy including the rotors and translation momentum including $-\int \ell\phi_x\,dx$. The matter impulse now integrates $-2gff_xR-gf^2(\partial_\phi R)\phi_x$. Check conservation of $\int(\ell-|u_2|^2-|v_2|^2)\,dx$ from simultaneous shifts of the angle and component-two phase. The rotor acquires power $b\ell\ell_t$. Check it against its energy change. These equations make the reference susceptible to the preparation it measures.

## Predictions fixed before simulation

* Holding $g$ fixed, all 14 interior inputs on the previous 16-angle grid at $(b,\phi_0)=(0,\pi)$ must reproduce the archived opposite sign at $(0,0)$ to $10^{-8}$ on the fine Fourier grid. For the finite dynamics with $b=1$, compare both signs at $p=1/2$ at zero and $\pi$, including the strongest angular excursion and centroid at each sample. Require the paired records to agree to $10^{-8}$ on all three grids. A sign reversal accompanied by $\phi\mapsto\phi+\pi$ leaves the torque invariant.
* With $\lambda=0$, $p=1/2$, $\phi_0=0$ and $b=16$, predict no angular excursion above $10^{-8}$ for either sign. The incident vector stays in one eigenspace of $Y$. Restore $\lambda=1/3$ for all other tests.
* For $p=1/2$, $b=1$, sample initial offsets $0,\pm\pi/8,\pm\pi/4,\pm3\pi/8,\pm127\pi/256,\pm\pi/2$. For a single uncalibrated shot and each nested grid of offsets, compare every positive template with every negative template at possibly different offsets. Predict separation by 6 through $\pm\pi/4$. At $\pm\pi/2$ the complete grid must admit an ambiguity even with perfect instruments, since the two extreme offsets are a half-turn apart. Test the endpoint equality to $10^{-8}$. Also report the case of one common but unknown offset and a fresh known-positive calibration copy as an exploratory comparison. Require separation at zero offset also for the two weakest occupations $j=1,7$ on the old grid.
* For $p=1/2$ start with a positive calibration, hidden angle zero or $\pi$, and $b=1,16,256$. After six time units keep the actual $\phi,\ell$ arrays. Release all other subsystems and allow free rotation for a gap of 0 or 24, then install fresh material of either sign and fresh apparatus except the rotors. Account for energy and momentum across replacement as external. Evolve another six units. A simultaneous sign and half-turn transformation allows simulating the $\pi$ branch by reversing both preparation signs at initial angle zero. At $b=1$ predict that the full pair of oscillator records identifies the test sign for both gaps and that the first shot stays within $\pi/8$ through its first resolved sample. Other inertias and the direct matching rule are exploratory. Keep every failure.

## Measurement and stopping limits

Use only the sampled $(q,s)$ at $x=1$ for decisions, every 1/8 from 2 through 6 in each shot. Clock phase, angular motion and internal energy stay hidden. For each alternative compare the largest coordinate difference with $2\,10^{-6}$ plus both numerical allowances. For a two-record comparison take the larger allowance for each history. For direct matching, report whether the largest possible distance for same-sign pairs lies below the smallest possible distance for opposite signs, allowing both errors in each distance. This tests existence of a common distance threshold. Also test the original preset threshold of twice the largest single-record error radius.

Record the first sample where any rotor departs from its initial orientation by more than $\pi/8$ and $\pi/2$ in unwrapped angle. Include the gap in the excursion history, using linear drift during free flight. Report unresolved crossings under the grid allowance and censor at the last observation. Distinguish loss of alignment from loss of decoding. These cutoffs are diagnostics. They do not define a universal alignment requirement.

Use Fourier 128, Fourier 64 and sixth-order spatial differences at 64 as in the [preceding comparison](bridge-forecast.md) on $[-24,24)$ with RK4 and two steps per cell. For each observable use four times the largest absolute discrepancy from fine Fourier across the full sampled trace plus $10^{-10}$. For the two $b=256$ reuse branches include a Fourier 64 four-step check. The $b=0$ replay uses fine Fourier only. Retain the original charge, energy, translation, matter force, oscillator work and fixed-position splitting checks. Apply the same $10^{-6}$ absolute bound to the new balance defects and retain early silence at $10^{-8}$ through time 1 on fine solutions in each shot. A failed gate blocks physical interpretation of that comparison. Report any clock tap failure separately. A numerical margin is a sensitivity estimate. No continuous angular interval, optimum inertia, laboratory lifetime or physical switching rate is inferred from this finite test.
