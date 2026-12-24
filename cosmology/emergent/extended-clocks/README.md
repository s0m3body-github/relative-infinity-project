# How Extended Clocks Measure Spacetime

*Why different clocks can agree about time and disagree about motion.*

[![Shared Geometry. An amber clock and a blue clock sit on the same curved sheet of light.](cover.png)](How-Extended-Clocks-Measure-Spacetime.pdf)

**Martin Hajduch · Relative Infinity Project**

Mathematical research article · 24 December 2026 · [How we worked with AI](#how-we-worked-with-ai)

[Illustrated PDF](How-Extended-Clocks-Measure-Spacetime.pdf) · [Build your own clock](https://github.com/s0m3body-github/relative-infinity-project/releases/download/v2026.12.24/Build-a-Clock.html) · [Forecasts and evidence](record.md) · [Reproduce the figures](#reproduction)

**Why should different physical objects agree about the passage of time?**

Imagine two clocks on a workbench. One ticks three times while the other ticks once. That needn't be a problem. Mark every third tick on the faster clock and you have two ways to count the same interval.

Now change the room around them. Will every third tick still land where it should?

We made two clocks out of waves and changed their surroundings. At first we thought we knew why the clocks drifted apart. A simple test proved us wrong. Eventually we learned how to choose two very different clocks so that the first effect we could measure disappeared.

Then we asked how the same two clocks would move under a weak force. **The difference between their mechanical responses grew by about 61%.**

Both results came from one feature of the waves. To see it, we had to look inside a tick.

## 1. What is a clock, really?

A pendulum swings. A quartz crystal vibrates. An atomic clock uses an atomic transition to keep an oscillator on frequency. Each gives us a recurring event we can count.

Relativity gives an ideal clock a precise job. It measures the proper time along its path. Compare two calibrated ideal clocks that follow the same path between the same events, and their elapsed times agree. A real instrument occupies a region around that path.

**What happens when one side of the clock experiences a different environment from the other?**

Our earlier study, [Hidden Phase](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.22/foundations/hidden_phase/README.md), asked what a detector misses when it records a wave's brightness and loses its phase. Here we put that phase to work. A wave can look perfectly still in a photograph and carry a clock inside it.

## 2. Building a clock from waves

One question took us from our early Gaussian wave packets to a more enduring object. *What keeps a particle together?*

Picture two waves travelling in opposite directions along a line. Each can turn into the other. The strength of each also shifts the phase of its partner. Choose their shapes carefully and the waves sustain a localised pattern. The centre stays put. The phase there turns steadily.

![Four equal snapshots of a stationary density. Above each, the phase hand advances a quarter turn.](anatomy.svg)

The orange curve locates the object and shows its width. The blue hand records the phase of the sum of the two waves at the centre. We count a full turn as one cycle. The hand is a diagram of a calculation. We assume an ideal instrument can read that phase.

The [massive Thirring model and its solitary waves](https://arxiv.org/abs/1312.1019) already exist in mathematical physics. We chose this family because it lets us calculate the inside of a clock as well as read its face.

<details>
<summary>Show the waves, the units and the clock reading</summary>

With propagation speed, background mass and nonlinear coefficient set to one, our sign convention gives

$\displaystyle i(\partial_t+\partial_x)u=v-|v|^2u,$

$\displaystyle i(\partial_t-\partial_x)v=u-|u|^2v.$

The derivatives carry the two waves in opposite directions. The first term on the right converts one wave into the other. The cubic term changes phase. A positive external coefficient $m=\exp(\sigma)$ multiplies the conversion terms alone.

At unit mass, write $s=\sin a$ and $\omega=\cos a$ with $0<a<\pi/2$. One stationary solution has

$\displaystyle u=\frac{s\hspace{0.16em}e^{-i\omega t}}{\cosh(sx-ia/2)},$

$\displaystyle v=\frac{s\hspace{0.16em}e^{-i\omega t}}{\cosh(sx+ia/2)}.$

The angle $a$ labels the object. Its conserved charge is $Q=4a$ and its rest energy is $E=4\sin a$. Here charge is the integral of $|u|^2+|v|^2$. No electric charge is implied. The clock reports $y=-\partial_t\arg(u+v)/\omega$ at $x=0$, with phase unwrapped. We normalise by the undisturbed rate, so every bare clock starts at one.

</details>

## 3. Two clocks enter a changing universe

Place two wave clocks at the same centre. Give them different widths and frequencies. They experience the same field and can be read separately. In the first preparation, the number of cycles one counted during a cycle of the other changed by as much as **0.106%** relative to the first interval.

![Two normalised wave profiles of different widths sample the same illustrative cosine field.](field.svg)

Perhaps the environment changed too quickly for the wider clock to adjust. If that was the main effect, doubling the time available should roughly quarter the error. We recorded the field, replayed it for fresh clocks, and slowed its evolution all the way to one sixty-fourth speed. The spatial pattern stayed in place.

![The forecast falls towards zero. The largest signed departure turns negative. A comparison at the same stage stays positive.](slowdown.svg)

| Time stretch | Forecast in parts per million | Largest signed departure | Original interval, followed through the replay |
|---:|---:|---:|---:|
| 1× | +1,057.5 | +1,057.54 | +1,057.54 |
| 4× | +66.1 | −215.79 | +148.39 |
| 16× | +4.13 | −189.04 | +136.72 |
| 64× | +0.258 | −194.46 | +136.15 |

The largest departure changed sign. **It also moved to a different part of the journey.** At the stage where we first saw the big positive reading, a smaller positive reading survived. Both comparisons contradicted our forecast.

We had slowed the field down. We had done nothing about the difference between the field at the centre and the field at the edges of a clock.

<details>
<summary>Examine the control that separated space from time</summary>

For each complete cycle of the first clock, count the second clock's cycles, divide by the first interval's ratio and subtract one. Select the largest absolute departure and retain its sign. The last column follows the original cycle-14 window stretched with the recording. The peak moves from cycle 14 to cycle 38 at 64×.

At 64× we also froze each spatial snapshot, solved for both clocks in equilibrium at their own fixed charges and integrated the resulting frequencies. This gave **−193.50 ppm** at the same peak cycle. Replacing the whole spatial field by its centre value reduced the frozen peak below 0.001 ppm. At the original speed the frozen calculation gave only +143.75 ppm. Fast dynamics mattered there.

The 64× evolving peak changes by about 0.75 ppm on the last grid refinement. [Full readings, controls and sampling](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/record_findings.md) · [Time-only forecast](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/speed_forecast.md)

</details>

## 4. What does a clock's shape have to do with time?

Try swinging a hammer while holding it near the head. Now grip the end of the handle. The same material resists rotation differently because its distance from your hand matters.

Our clocks gave us a related calculation. First we had to identify which part of the wave responds when we alter the conversion between its two components. Call that distribution the **source**. It differs from the brightness used to locate the clock.

Weight each little piece of source by the square of its distance from the centre and add them up. This gives a second moment. Now move along the family of clocks and ask how quickly that moment changes with energy.

That slope, with a factor of one half, gave us a number we had encountered in a completely different calculation.

| How we obtained the coefficient for the ordinary pair | Signed result |
|---|---:|
| Stationary shape and its energy derivative | +0.47343104938169 |
| Equations driven in time | +0.47343104938161 |
| Equations driven in space | −0.47343104938169 |

We knew the rough value **0.473** before deriving the formula. Its agreement with the separate time calculation to about thirteen decimal places was a powerful check. The real opportunity was to use the formula to design a clock we hadn't yet tested.

Why the minus sign? A special wave-like change in the environment can be absorbed exactly into a change of coordinates. It makes both clocks speed up or slow down together. In the weak, smooth limit the contributions from variation in time and variation in space have to cancel on that wave.

<details>
<summary>Derive the moment and the opposite signs</summary>

At unit mass the energy source is $j=2\operatorname{Re}(u^*v)$. For a centred perturbation of fixed shape, first vary the stationary energy at fixed charge. The result is the integral of the perturbation against $j$. Reflection symmetry removes odd powers. A quadratic perturbation $x^2/2$ measures $I_2/2$.

$\displaystyle I_2=\int x^2j(x)\hspace{0.16em}dx=\frac{\pi^2/3-a^2}{\sin a},$

$\displaystyle K=\frac{1}{2\omega}\frac{dI_2}{dQ}.$

The frequency is $dE/dQ=\omega$. Interchange the energy derivatives along a smooth constrained family, keeping the centre, the external probe and all other controls fixed. For a static cosine, the term of order $k^2$ in the fractional response is $-Kk^2$.

For a weak standing perturbation $\sigma=\epsilon\cos(\nu t)\cos(kx)$ write $\Delta\chi$ for the second clock's fractional rate response per unit amplitude minus the first's. In the regular even forced solution the exact diagonal zero at $\nu=k$ fixes the temporal coefficient.

$\displaystyle \Delta\chi=\Delta K(\nu^2-k^2)+O((\nu^2+k^2)^2).$

This argument determines the quadratic term. Higher temporal terms still require dynamics. [Moment and transform](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/moment_response.md) · [Analyticity near zero](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/analytic_response.md) · [Resolution checks](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/moment_findings.md)

</details>

## 5. Can we build two clocks that agree?

Keep the first angle at 0.60. Our usual partner had angle 0.85. The formula suggested a new partner at **1.29877495384**. Its natural frequency is only about a third of the first clock's. We wrote down that angle before testing it.

With the original pair, halving a slow driving frequency reduced the difference about fourfold. With the new pair it fell **sixteenfold**. We could do even better by choosing how the spatial wavelength changed with the frequency.

![From fourfold to 1,024-fold suppression. Each added block multiplies the ideal factor by four and the final column shows recorded ratios.](staircase.svg)

The last three steps each need a carefully chosen relationship between the drive's frequency and its spatial pattern. They describe a particular linear response. Shaking either clock arbitrarily will give other answers.

**[Build your own clock](https://github.com/s0m3body-github/relative-infinity-project/releases/download/v2026.12.24/Build-a-Clock.html)** · Save the file and open it in a browser. It works offline. Select **Choose ordinary clocks**, then **Find a matching clock**. Leave the two angles alone and select **Compare their motion**. Watch which number stays different.

<details>
<summary>Why the staircase continues, and what limits it</summary>

For exact matching the next terms factor as

$\displaystyle \Delta\chi=(\nu^2-k^2)\left[T\nu^2-Jk^2+O((\nu^2+k^2)^2)\right].$

For this pair the numerical coefficients are $T\approx39.02501904$ and $J\approx2.76041878054$. Put $r=\nu/k$ and $z=k^2$. After dividing by $k^4(r^2-1)$ the analytic extension at zero is $Tr^2-J$. Its positive zero near 0.26596 is simple and distinct from one. The implicit function theorem supplies a local second curve of zeros. Truncating its series in $z$ after degree $n$ gives a response of order $O(k^{2n+6})$. A nonzero omitted coefficient is required for the exact leading order.

The result assumes the centred, spatially decaying, even forced solution at fixed charge, local analyticity and the stated nondegeneracy. The [proof](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/analytic_response.md) handles the phase and translation freedoms. The size of the neighbourhood and rigorous bounds on the fourth coefficients remain open.

There is a cost. On the chosen branch $K(a)$ is strictly concave. Distinct partners with equal $K$ sit on opposite sides of its maximum. Increasing both charges by the same small amount between preparations moves the two sensitivities apart at first order. For this pair the change is about $-2.04648$ times the added charge. A small fixed mismatch eventually restores a quadratic term. [Classification](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/clock_mechanics.md) · [Preparation test](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/extended_clocks.md#32-a-preparation-limit-for-every-distinct-matched-pair)

</details>

## 6. The clocks agree. But do they move together?

Imagine a force that pulls a little harder on the far edge of an object than at its centre. How much does that unevenness matter? It depends on how much of the source lies out near the edges.

We kept the first clock, A, and swapped its usual partner, B, for the matched clock, C. We calculated the response to a weak gradient with range 64 in our model units. All differences in this table are magnitudes.

| Pair | Leading clock difference | Leading mechanical difference | Full mechanical difference |
|---|---:|---:|---:|
| A and B | 0.473431 | 0.000141633 | 0.000141676 |
| A and C | 0 for an exact match | 0.000227720 | 0.000227776 |

Both mechanical differences are small. The second is **60.77% larger** than the first. That percentage compares the two small gaps. The objects' total responses are all close to one.

The calculation predicts the weak force per unit inertia for translation of the whole wave. A movie of two falling objects would be a different experiment.

![The source moment divided by two has parallel tangents at the two matched energies. The normalised moments on the right have different heights.](slopes.svg)

The left curve shows half the second moment of the source. Its slope is the clock response. The right curve shows the same quantity divided by energy. Its height is the mechanical coefficient.

Here is the relationship that joins the two experiments. The letter $B$ in this equation stands for the mechanical coefficient of **any** of the clocks.

$$
\boxed{K=\frac{d(EB)}{dE}}
$$

A force probes how the source is distributed. A clock probes how that distribution changes as we move between nearby objects in the family. **Two points can share a slope and sit at different heights.**

In this family the result is stronger. Every pair of distinct clocks matched in this way has different mechanical coefficients.

<details>
<summary>Show the derivation and the assumptions about motion</summary>

Assume a regular stationary family, common centre and source, fixed external controls, and isolated translational inertia equal to rest energy. Take the normalised even part of the external gradient to be $\cosh(x/L)$. The weighted source integral gives

$\displaystyle R_L=\frac{1}{E}\int j(x)\cosh(x/L)\hspace{0.16em}dx =1+\frac{B}{L^2}+O(L^{-4}),$

$\displaystyle B=\frac{I_2}{2E}.$

The clock experiment weights the **field**. The force experiment weights its **gradient**. Both use the same second moment. With $dE/dQ=\omega$, differentiation gives $K=d(I_2/2)/dE=d(EB)/dE$. In our family

$\displaystyle B(a)=\frac{\pi^2/3-a^2}{8\sin^2 a},$

$\displaystyle K(a)=-B(a)-\frac{a}{2\sin(2a)}.$

On this branch the numerator of $B$ decreases while its denominator increases. No distinct pair shares a value of $B$. For the full linear force integral set $z=1/(2L\sin a)$. When $z<1$, $R_L=\pi z\cos(az)/\sin(\pi z)$. The numerical table also uses an independent stationary boundary calculation. The rounded matched angle gives a residual leading clock coefficient of order $10^{-11}$. Even a perfect leading match leaves higher terms in the response to a finite-range probe.

[Proof and boundary conditions](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/clock_mechanics.md) · [Raw force and frequency derivatives](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/moment_tangent_results.json) · [What changes when matter sources a field](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/crossed_findings.md)

</details>

## 7. When does a common spacetime emerge?

We could finally repair the slowdown test. This time we stretched **both** the duration and the spatial pattern of the recorded environment. We left the clocks at their original size. We also lengthened the signal journey so the echo sampled comparable stages of the history.

The local instrument counts cycles. Its radar distance is half the elapsed clock reading between sending a signal and receiving its echo, in units with signal speed one. We compared the first and last of three early radar distances.

![Clock disagreement falls from 0.45 to 0.0069 parts per million while growth in radar distance stays near 2.118 percent.](common.svg)

| Joint stretch | Ordinary clocks, RMS difference in ppm | Radar growth |
|---:|---:|---:|
| 16× | 0.452574 | +2.117800% |
| 32× | 0.107778 | +2.117784% |
| 64× | 0.027296 | +2.117780% |
| 128× | 0.006945 | +2.117779% |

The clocks became much harder to tell apart by their calibrated readings. The long echo still changed by about the same fraction.

This result belongs to a **prescribed history**. We supplied the recorded field to the test clocks. We also extended the path. The calculation shows how a measurable change over a long journey can coexist with very small local differences. What produces such a history in a self-contained universe is a separate question.

<details>
<summary>How the replay differs from the original signed peak</summary>

The table uses the root mean square of 29 signed interval readings, including the initial calibration. On each common window we compare accumulated phases relative to the first ratio. The clock solver uses a periodic neighbourhood of length 96. Signal propagation uses the long prescribed path and an ideal relay. The clock estimates include a mesh extrapolation. Extra digits identify the run.

At 128× doubling the detector region gives 0.006922 ppm. Changing the source resolution gives +2.117753% radar growth. The separate whole-ring check at 32× gives 0.108817 ppm and +2.117743%. The controls measure numerical sensitivity. They supply no statistical confidence interval. [Definitions](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/joint_history.md) · [Signed histories and controls](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/common_findings.md)

</details>

<details>
<summary>What geometry do the clocks share?</summary>

Write $\sigma=\ln m$. The effective line element and our curvature convention are

$\displaystyle ds^2=e^{2\sigma}(dt^2-dx^2),$

$\displaystyle \mathcal R=2e^{-2\sigma}(\partial_x^2-\partial_t^2)\sigma.$

Near the unit background, to first order in the drive and leading derivative order, the local fractional difference is $\Delta K\hspace{0.16em}\mathcal R/2$. This gives the earlier opposite signs. The nonlinear extension to arbitrary changing fields remains open.

One case is exact. Put $p=t+x$, $q=t-x$ and $2\sigma=F(p)+G(q)$. Choose $U'=e^F$ and $V'=e^G$. The metric becomes $dU\hspace{0.16em}dV$. Given a constant-mass solution in those new null coordinates, set

$\displaystyle u=\sqrt{V'}\hspace{0.16em}u_0(U,V),$

$\displaystyle v=\sqrt{U'}\hspace{0.16em}v_0(U,V).$

Direct substitution removes the background from the matter equations. For equal functions and aligned primitives the symmetry centre stays fixed. On the transformed preparation both normalised rates there equal $m(t,0)$, even for finite amplitude. An ordinary untransformed initial state can ring. [Proof](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/extended_clocks.md) · [Preparation counterexample](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/extended_controls.md)

</details>

## 8. What have we actually learned?

An ideal clock has no width. For the waves we studied, we can calculate the first price of giving a clock some width. The same source moment appears in the response to a force. A derivative separates the two readings.

**The mathematics** links the two coefficients under specific assumptions and classifies which bare clocks can match. A local analytic construction gives higher orders of agreement for selected weak drives. It also explains why errors in making the clocks matter.

**The simulations** check the coefficients, the selected cancellations and the way a common local rate develops in a smooth replay. They also tell us where the simple picture breaks down.

### Where we were wrong

| Idea we tested or were tempted to infer | What the evidence said |
|---|---|
| Give the clocks more time and the drift will vanish. | The 64× peak was −194.46 ppm. An equilibrium calculation captured most of it. |
| Doubling the spatial scale should take the slow peak from −193.50 to −48.38 ppm. | The peak became +54.57 ppm. Even at fixed cycle 38 the sign reversed, to +10.04 ppm. The [full spatial spectrum](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/extended_clocks.md#5-the-spatial-reversal-as-a-test-of-the-full-transform) explains the reversal. |
| Better agreement about time should mean better agreement about motion. | The gap in force response grew by 61%. By the time we ran the force comparison, we had already predicted that increase. |
| A ratio close to eight settles the case for a cubic law. | The matched histories gave a ratio of 7.991 and a similarity of −0.045. Sixteen intervals changed sign. The [shapes failed the test](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/common_findings.md). |

**The physical questions remain open.** These are classical waves in one dimension. Real particles, quantum clocks, three-dimensional gravity and the proposed limits on local computational capacity each require further work. None of the laboratory or astronomical comparison scores changes with this article.

### How we worked with AI

**Martin Hajduch** founded the Relative Infinity Project, originated the physical proposal and directed the inquiry. He kept returning to how observers inside a physical system could tell what was changing. He pressed for the expansion tests, brought successive mathematical proposals and counterexamples into the discussion, challenged interpretations and shaped this article.

**OpenAI Codex**, called Astra in the research conversation, worked with him on the mathematics, experiment design, simulation code, analysis, literature comparison and writing. AI-assisted conjectures were part of the search. Some failed. The cover is AI-generated art selected by Martin. The six scientific figures come from the formulas and recorded computations.

The collaboration mattered at every stage. We cannot reliably divide the ideas by percentage. Separate implementations within this project can share a mistaken assumption. We invite independent mathematical review and replication. [Detailed contributions and prior work](record.md#people-models-and-prior-work) · [Review a claim](https://github.com/s0m3body-github/relative-infinity-project/issues/new?template=extended-clocks.md)

We began by asking why two different clocks should agree. We ended with a way of calculating their first disagreement from what each clock is made of.

**Every measurement of spacetime is made with something that exists within spacetime. How much can we learn about the universe by understanding the instruments with which we measure it?**

---

## Reproduction

[Complete reader's kit](https://github.com/s0m3body-github/relative-infinity-project/releases/download/v2026.12.24/Extended-Clocks.zip) · [Prediction ledger and prior work](record.md) · [Mathematical manuscript](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/extended_clocks.md) · [Independent review guide](https://github.com/s0m3body-github/relative-infinity-project/blob/v2026.12.24/cosmology/emergent/clock_review.md)

Unzip the kit, enter the `Extended-Clocks` directory and run the following with Python 3.10 or later. These two commands use only the standard library. The second regenerates the six SVG files in that directory.

```sh
python3 -S verify.py
python3 -S figures.py
```

The verifier integrates the wave profiles, recovers the matching angle and force ratios, and checks the archived comparisons. It does not rerun the field histories. For the original reports, numerical solvers and controls, use the [full research record](record.md#reproduction).
