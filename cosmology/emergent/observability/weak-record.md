# The signed oscillator response at a right angle

**Relative Infinity™ · 25 December 2026 UTC · Internal assessment**

Martin Hajduch proposed the drive and coupling exponents, the interaction controls and the angular cost after the [peak-3 observation](rotor-record.md). The [public forecast](weak-forecast.md) preceded the new wave runs. His complete technical note arrived after that study ran. The [supplement](pilot-forecast.md) preceded the additional tests, including the interaction pair $(1/6,1/6)$.

**The first allowed order has a measurable numerical coefficient at this receiver.** In the error model for the physical reading, only the previously known peak 3 clears the identification threshold among the five amplitudes. Keep these two conclusions separate.

## A sign selection rule

Use the [local rotor equations](rotor-forecast.md) at $p=1/2$. Suppose there is unique smooth evolution on this finite interval with a Taylor expansion of the indicated orders. Conjugation by $Z=\mathrm{diag}(1,-1)$ maps the two initial spinors into one another up to overall phase. It changes $B$ and its angle derivative to their negatives, keeping both projected currents fixed. Thus reversing the sign is equivalent to changing $g$ to $-g$ throughout, including the torque.

With the positive preparation, prescribe a history $j$ in place of $gf^2$ in matter and rotor dynamics. At zero drive the two components share one resting soliton and a common frequency. At $\phi_0=\pi/2$ this gives $R[0]=0$ throughout the interval. An isolated zero at time zero would be insufficient. Write

$$
R[j]=L[j]+Q[j,j]+O(\|j\|^3),
$$

where $Q$ includes the Taylor factor. In the actual field equation the feedback becomes

$$
-2gfR[gf^2]=-2g^2fL[f^2]-2g^3fQ[f^2,f^2]+O(f^7)
$$

at fixed $g$. If $F$ is the free field per unit drive then $f=AF+O(A^3)$. Feeding the common cubic term back once produces an even power of $g$. The only odd contribution through degree five comes from $Q$. For the linear field-to-oscillator solution operator $\mathcal G_D$ with zero incremental data,

$$
D_+-D_-=g^3A^5 C_b+O(A^7),\qquad C_b=-4\mathcal G_D[FQ[F^2,F^2]].
$$

Exchanging components and reflecting $(\phi,\ell)\mapsto(\pi-\phi,-\ell)$ interchanges signs and swaps the two current coefficients. Consequently $\Delta D_{12}(\delta)=-\Delta D_{21}(-\delta)$ at offset $\delta$ from a right angle. Equal interactions make the right-angle trace exactly blind even with reciprocal torque. Breaking this symmetry permits a signal. It does not force any particular detector to receive it.

[Blinded equations](order-review-question.md) · [Separate analysis](order-review.md) · [Second question](limits-review-question.md) · [Cross-check](limits-review.md). These are AI-internal mathematical notes. The first uses $C_b=2\mathcal C_b$. Its stronger remainder, small-time example and further coefficient structure are outside this assessment. The same project implemented the [coefficient recursion](weak_series.py) and [full equations](weak.py). They were pinned together before the comparison. There was no independent group holding a sealed numerical coefficient.

## Tests at the specified detector

The largest absolute coordinate over $2\le t\le6$ uses the 33 samples of displacement and velocity at $x=1$. Subtract signs within each grid. The four-grid spread multiplied by four, plus the subtraction floor, is an empirical allowance. The coefficient uses its own two-grid estimate. All time, amplitude and coupling units are model units.

| Inverse inertia | Signed peak of $C_b$ | $A=0.375$ over $0.1875$ | $g=1/2$ over $1/4$ at $A=0.375$ | Normalized full-trace discrepancy including allowances |
|---|---:|---:|---:|---:|
| 0 | $-9.14253\,10^{-7}$ at 6 | 31.9169–32.0612 | 7.9922–8.0022 | 0.0844% |
| 1 | $-9.16661\,10^{-7}$ at 5.5 | 31.9129–32.0569 | 7.9912–8.0012 | 0.0867% |

Both peaks are in displacement. The coefficient allowance is below $1.04\,10^{-12}$ in each case. At $b=1$ the successive displacement-or-velocity contrasts from the highest to lowest amplitude are $2.66845\,10^{-5}$, $8.61149\,10^{-7}$, $2.71212\,10^{-8}$, $8.49173\,10^{-10}$ and $2.65493\,10^{-11}$. A physical sign call requires more than $2\,10^{-6}$ plus numerical allowance.

The angular derivative introduces a term of order $gA\delta$ when the linear sensitivity is nonzero. The local 10% contamination budgets at $b=1$ are about $6.8245\,10^{-7}$ and $4.2605\,10^{-8}$ radians for $A=0.75$ and $0.375$. The ratio was 16.0165–16.0194. These are linearized budgets for already sub-threshold signals.

* All original exchanges and $(1/3,1/3)$ nulls were within $7\,10^{-16}$. The $(1/6,1/6)$ tests stayed below $10^{-16}$ and the opposite-offset exchange below $3\,10^{-17}$.
* The undriven Fourier evolution stayed within $2.2\,10^{-8}$ of the resting spinor. The first actuator variations agreed to $6.2\,10^{-16}$ over the interval. The larger Fourier box changed the contrast by less than $2\,10^{-17}$. Finite differences with 63 stored fraction bits before trace subtraction differed from the fine Fourier reference by less than $3.5\,10^{-15}$. Some constants, the initial spinor coefficients and ledger evaluation retain double precision. This is a wider evolution check.
* The [117 jobs](weak_jobs.csv) and [17 supplemental jobs](exchange_jobs.csv) retained the signed signals, clocks and balances. All 28 and 5 respective checks passed. [Primary record](weak_results.json) · [Additional record](exchange_results.json)

## Why the light rotor stays excluded

During the gap, the unwrapped gradient follows $\phi_x(t)=\phi_x(0)+bt\ell_x(0)$. For the stored negative calibration at $b=256$ the largest phase increment at 64 cells per unit grew from 0.390 to 4.750 radians over 24 units. The peak gradient reached 1.514 times Nyquist. At 128 and 256 cells the power of $e^{i\phi}$ above 32 cycles per unit grew from below $3\,10^{-21}$ to 0.00932537 of the total. The $b=16$ control at 128 ended below $3.1\,10^{-26}$ there.

That explains a resolution risk. At 256 cells the upper third held less than $6\,10^{-20}$ before the next shot, yet the later signed momentum error reached $+2.59794$. Another initial sign also failed despite far smaller spectral tails. The free interval alone cannot explain the full history. Keep the [seven failures and old replay miss](rotor-record.md#why-the-light-reference-fails). [All eight spectrum pairs](reference_spectrum_results.json) · [Diagnostic](reference_spectrum.py)
