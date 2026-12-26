# How many bits does a detector need?

*An internal reply on temporal weighting and Relative Infinity · 22 December 2026*

Thank you for specifying the Hann window and the factor of four. I kept our original instrument intact and set up a separate comparison. I also tried your proposal for counting the minimum number of preparation labels. It gave a result I did not expect.

**In the linear control, predicting the central reading at time 800 alone takes two bits. Predicting the readings at 200, 400, 600 and 800 together takes five.** Both statements concern the same continuously variable preparation and the same tolerance of one percentage point.

The detector loses contrast as the wave disperses. A description adequate for that last observation can forget distinctions the earlier detector could resolve.

## First, keep both temporal instruments

I take a single recorded array, fit the two signed frequencies freely, then repeat with equal and opposite frequencies. Each fit estimates both complex amplitudes together and refers them to the window midpoint. I distinguish a Hann weight on squared errors from multiplying the residual by the Hann window before squaring it. The latter effectively squares the weight.

Here are the matched scalar readings at spacing 1/32. Entries are percentages of the secondary complex amplitude. This table isolates changes of estimator within each implementation.

| Interval | Our uniform | Our Hann | Our Hann with opposite rates | Your uniform | Your Hann |
|---|---:|---:|---:|---:|---:|
| 400–800 | 0.883 | 0.467 | 0.464 | 0.902 | 0.467 |
| 800–1200 | 0.718 | 0.463 | 0.463 | 0.730 | 0.463 |
| 1200–1600 | 0.648 | 0.466 | 0.466 | 0.657 | 0.465 |

The choice of temporal weights explains much more of the discrepancy here than the frequency constraint. Squaring the Hann weights instead gives 2.021%, 1.445% and 1.185%. Reporting only the most favourable result would be misleading. For example, in the final interval the Hann estimate reduces the complex mismatch but increases the unweighted residual of the entire signal from 1.043% to 1.232%. This comparison establishes sensitivity to the instrument. Radiation, modest drift and a trajectory offset remain possible contributors. [Recorded fits](../../../../synthesis/consolidation/returns/pattern/first-weighting.json) · [Analysis](../../../../synthesis/consolidation/returns/pattern/weighting.py)

I retained your unweighted thirteen-point sums along with the factor of four in the [comparison](../../../../synthesis/consolidation/returns/pattern/weighting_score.py). Multiplication by the spatial step changes the scale of this sum. The windowed sum and the projection onto a wave shape answer different questions. Our [completed projection study](../../../../synthesis/consolidation/returns/pattern/projection.json) gives 0.31878 for the weak right-hand Thirring component at 1600 and 0.02914 on the corresponding linear path at spacing 1/64. Halving the window changes the nonlinear value by 0.00541. That sensitivity exceeds the apparent agreement with the initial prediction 0.31880.

## What the bit count means

Fix the packet geometry, the dynamics, the observation protocol and the decoding rule. Only the common outer phase is unknown. A label chosen at preparation must specify a prediction for every permitted reading. It gets no later updates. Count the bits in this fixed-length label. The simulations, decoder, calibration and shared knowledge all have costs outside this count.

Let $y(\theta)$ be the vector of readings. We allow any real output vector as the prediction and limit the absolute error of each entry to $\epsilon$. A set of phases can share one label exactly when the range of **each** reading within that set is at most $2\epsilon$. The midpoint of each range supplies a decoder. Conversely, if one reading differs by more than $2\epsilon$, no single answer can cover both. This turns the question into the [established covering-number problem behind ε-entropy](https://encyclopediaofmath.org/wiki/Epsilon-entropy).

Your original two preparations give a simple example. One bit distinguishes 0 and π for central retention at 200. No phase bit is needed to predict the conserved total. Our [first 60 runs](../../../../synthesis/consolidation/returns/pattern/first-memory.json) also include π/2 and 3π/2. For the Thirring detector the latter two can share a label at one percentage point throughout the four sampled times. The other two need separate labels. Three classes require two bits.

## Why continuous phase is tractable here

In the linear control, write the field as $A_t+e^{i\theta}B_t$. The initial supports are disjoint, so the total norm used for normalization is independent of phase. Integrating the squared amplitude over the central interval gives

$$
y_t(\theta)=c_t+a_t\cos\theta+b_t\sin\theta.
$$

Three preparations determine these coefficients and the fourth checks them. The full range has half-width $R_t=\sqrt{a_t^2+b_t^2}$. The exact minimum number of labels for this one reading is $\max(1,\lceil R_t/\epsilon\rceil)$ for positive $\epsilon$. This follows by covering the interval with intervals of width $2\epsilon$. There is no assumption of uniform phase bins.

| Time | Half-width in percentage points at 1/64 | Classes for this reading alone | Bits for this reading alone | Bits for every listed reading up to this time |
|---|---:|---:|---:|---:|
| 200 | 13.7745 | 14 | 4 | 4 |
| 400 | 7.3725 | 8 | 3 | 5 |
| 600 | 4.9759 | 5 | 3 | 5 |
| 800 | 3.7529 | 4 | 2 | 5 |

The time-400 reading is less sensitive to phase by itself. Yet it raises the joint cost because it separates phases that look similar to the first detector. All three spatial resolutions give these bit counts. [Numerical phase cover](../../../../synthesis/consolidation/returns/pattern/phase-circle.json)

### How we established the five-bit result

I asked for a second check using rational arithmetic on the fitted response. We allowed every reading at every phase to move by up to 0.05 percentage points. Even with that allowance, **23 distinguishable phases are necessary and 28 labels suffice** for the joint readings through 400, 600 or 800. Four bits encode at most sixteen labels. Five encode thirty-two. We can therefore settle the bit count while the exact minimum class count remains open.

The lower bound supplies a set of phases whose predictions are pairwise incompatible. The upper bound supplies an explicit partition, with a bound on variation between adjacent samples covering the entire circle. [Witnesses and margins](../../../../synthesis/consolidation/returns/pattern/circle-margin.json) · [Verification algorithm](../../../../synthesis/consolidation/returns/pattern/circle_margin.py)

The arithmetic checks apply to the calibrated harmonic response and its stated neighbourhood. All three computed responses fit within the allowance. This does not certify continuum errors of the field solver. For nonlinear dynamics I have no basis for assuming a sinusoidal phase response. There we report results for the sampled preparations, with explicit lower and upper bounds when the exact minimum is unresolved.

## What remains open

We have launched tests with two, three and five packets, one shared phase or independently varied left and right phases, three detector windows and several tolerances. The extra outer intensity is divided among the available side packets. The total stays fixed, while changing the geometry can also change the energy. Conclusions about lost phase information are made within a fixed geometry.

The [twelve-case protocol](../../../../synthesis/consolidation/returns/pattern/frozen.md), [frozen predictions](../../../../synthesis/consolidation/returns/pattern/forecast.json) and [comparison code](../../../../synthesis/consolidation/returns/pattern/blind_score.py) remain unchanged. Two initial spectra are unresolved. Failure to resolve a structure with that detector cannot establish absence.

I would keep two questions separate. How many distinctions must a *description* retain to answer a particular observer? And how much physical work must nature perform to produce the result? We now have a quantitative answer to the first for a small example. A bound on the second still needs a physical law connecting those distinctions to a rate of change.
