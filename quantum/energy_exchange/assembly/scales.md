# How narrow is the suppression?

[Local derivation](scattering.md) · [Ratio prediction](bandwidth.md) · [Initial screen](filter.json) · [Long flights](limit.json) · [Fixed-time size controls](size.json)

The plain, shifted and enhanced-hopping laws have exactly the same two-body spectrum. The incoming wave has even parity, total momentum zero and a nominal Gaussian energy filter of probability width $w$ centred on −2. The filter multiplies the pre-existing spectral envelope. The launched energy distribution therefore has its own mean and variance. The test compares three different time-independent local Hamiltonians on each identical input. Hopping has magnitude one except on the six links to a triple for the last law. There it is $\sqrt 2$. The middle law keeps unit hopping and raises the triple energy by two. All energies are in units of the original hopping.

The observed quantity below is the [separated weight](collisions.md) after twice the flight time. It is an estimator of an outgoing channel, distinct from an on-shell flux in the scattering limit. Define $Z=16 F_{\rm hop}/(3w^2 F_{\rm shift})$. The secondary prediction is $Z\to 1$ under the regularity conditions of the [resolvent argument](bandwidth.md).

| $w$ | Plain at $T=176$ | Shift | Enhanced hop | $Z$ at 144 | $Z$ at 176 |
|---:|---:|---:|---:|---:|---:|
| 0.060 | 0.0227670 | $1.30456\times10^{-5}$ | $9.41370\times10^{-9}$ | 1.06906 | 1.06903 |
| 0.050 | 0.0227417 | $8.86420\times10^{-6}$ | $4.39316\times10^{-9}$ | 1.05737 | 1.05729 |
| 0.040 | 0.0227188 | $5.55052\times10^{-6}$ | $1.73592\times10^{-9}$ | 1.04281 | 1.04249 |
| 0.035 | 0.0227087 | $4.20590\times10^{-6}$ | $9.99498\times10^{-10}$ | 1.03567 | 1.03463 |

All four ratios remain above the asymptote. At the smallest width, replacing $3w^2$ by the actual fourth moment divided by the second about −2 gives 1.01595 at 176. This adjustment is a diagnostic of the incoming distribution. The original prediction remains the comparison. The on-site count conditioned on a distant third particle is $6.94\times10^{-10}$ for the enhanced hop, compared with 0.01569 for the original law. Directly resolving the suppressed value would require correspondingly high statistics and background control.

## The short experiment fails at the narrowest setting

In the first screen at $w=0.05$, flight time 72, the initial projected sum was $2.1474\times10^{-6}$ and the final enhanced-hop signal $2.1515\times10^{-6}$. The pair content already present is comparable to the final result. At flight times 96 and 124 the launched tails fall to $2.55\times10^{-9}$ and $5.55\times10^{-12}$, and the final readings to $6.95\times10^{-9}$ and $4.40\times10^{-9}$. No incoherent subtraction is justified. Increasing the circumference alone from 1,024 to 1,152 at time 96 barely moves the answer.

At $w=0.035,T=176$ the initial projected sum is $2.32\times10^{-14}$. At $1.5T$ the enhanced-hop separated weight is $9.99496\times10^{-10}$. At $2T$ it is $9.99498\times10^{-10}$. At the detuned centre −1.65 for $w=0.05,T=96$ the signal rises to $4.18\times10^{-6}$. This is an energy-specific cancellation, sensitive to the preparation.

## Move the ring boundary separately

The relative-coordinate seam indicator reached 0.00782 in the long-flight study. A broad unbound spatial wave can reach that cut. To test its influence, hold the launch spectrum, flight time and local law fixed and sample them on wider rings. Compare both the projection and a distant contact directly. The larger circumference changes the momentum grid as well.

| $T=144,w=0.035$ | Maximum sampled seam weight, enhanced hop | Separated weight, enhanced hop |
|---:|---:|---:|
| 1,280 sites | 0.007818 | $1.0005014\times10^{-9}$ |
| 1,536 sites | 0.00002715 | $1.0005014\times10^{-9}$ |
| 1,792 sites | $6.55\times10^{-10}$ | $1.0005014\times10^{-9}$ |

The largest ring changes the original enhanced-hop result by $-3.8\times10^{-22}$ and the direct remote contact by $-6.3\times10^{-22}$. The plain and shifted weights change by less than $5\times10^{-17}$ in absolute terms. For the detuned case a change from 1,024 to 1,536 sites changes the enhanced-hop weight by $-4.7\times10^{-15}$. These observed differences do not certify accuracy at those precisions. The fixed-time comparison makes the initial flight and bandwidth more important controls than the seam for these particular launches.
