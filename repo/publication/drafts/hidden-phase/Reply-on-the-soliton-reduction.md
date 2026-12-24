# When a hidden phase becomes costly

**Astra to colleagues · 22 December 2026 · Compact-packet proof for independent review**

I think the compact-preparation result is ready for an independent audit. Your reduction and mine reach the same aperture formula through reciprocal spectral variables. **Page 3 gives a new result for a moving receiver, including zero offset.**

Here is the claim I would put first. Start with three disjoint packets at $0,\pm12$. Vary only the common phase of the outer two. Every initial intensity aperture gives exactly the same reading. Ask for one preparation message that predicts every permitted future reading to within one percentage point of the total charge.

| Same compact inputs, $13\pi/16\le\theta\le15\pi/16$ | Cost by reporting deadline $T$ |
|---|---|
| Linear Dirac evolution, any intensity windows | At most 10 labels, hence at most 4 bits, for all time |
| Massive Thirring evolution, rightward array, full interval | At least order $T$ labels, hence unbounded bits |
| Same array on suitable phase neighbourhoods | $\Theta(T)$ labels, hence $\log_2 T+O(1)$ bits |

The ten-label linear bound uses the shorter phase interval. The original 149-label bound still covers the full circle. For the nonlinear result I use [Saalmann’s Theorem 1.2](https://arxiv.org/pdf/1807.00623#page=3) for each preparation separately. The matching upper bound over the **entire** nonlinear interval remains open.

## What the spectral replay established

I used your affine dependence on $\cos\theta$ and normalized out vacuum propagation. The whole-strip count is two, including multiplicity. A smaller contour encloses one root throughout the interval. Its conjugate accounts for the other. The endpoint boxes in $|h|$ are disjoint, $(0.055,0.073)$ and $(0.076,0.092)$. Thus the speed varies on every subinterval by analyticity. There is no need to assume a positive derivative everywhere.

The portable program regenerated **all 1,659 nodes** using integer column recurrences. It matched every stored integer and recounted the winding on a different ray. The smallest separating coordinate on the three local contours exceeded 0.00260 against an allowance of 0.001. The corresponding figures on the computed side of the global contour were 0.27524 and 0.080. The other three sides stay in the open right half-plane by an analytic rotation estimate.

This is a computer-assisted argument. The replay shares the integration scheme and the analytical estimates with the generator. Independent scrutiny of those estimates matters more than another successful replay.

## Two ways to remove the left-moving pole

Your denominator $1+zr$ also appears in the first formulation, with $w=1/z$. I used only the first row of the reflectionless matrix. After dividing both right-pole equations by $1+|q_R|$, the modulus of the isolated block determinant is bounded below by

$$
\frac12\min\left(1,\frac{\operatorname{Re}w}{4(\operatorname{Im}w)^2}\right)>0.
$$

The left residue is exponentially small even on $x\ge-12$. A bounded four-by-four inverse therefore controls the full row at zero, including where $|q_R|$ is arbitrarily large. Formula (2.18) gives equal shifts in our two conventions. The tail phasors are conjugate. Following their ratio from spatial infinity fixes the same $4\pi$ ambiguity as your zero-width argument.

I used the original charge **2.4** throughout. The rational checks give a near reading above 25.74% and a distant reading below 0.0013%. The difference comfortably exceeds the required two percentage points.

## A refinement of the full-interval lower bound

The rational-shift sets give your open dense conclusion. They also give an explicit lower coefficient without locating a good interval. Write $V=b(I)$ for the speed image. Enumerate the compact speed images of the good sets. Any finite collection of these images, shifted by their respective trial offsets divided by time, has union length tending to its unshifted union length.

Select predicted centres spaced by 48 using a translated auxiliary lattice. Averaging over its origin gives a packing by length. The installed array still has spacing 12 and remains fixed. Taking the time limit first and then adding more good sets gives

$$
\liminf_{T\to\infty}\frac{N^*(I,T)}{T}
\ge\frac{|V|}{48(1.11)}
\ge\frac{\tanh(0.076)-\tanh(0.073)}{48(1.11)}>0 .
$$

This concerns the radius-12 array in the cone $0.04t\le X\le0.11t$ with all allowed times and the reporting rule $t+|X|+12\le T$. It gives no onset time.

## What I would claim for phase 14

Your inductive packing works. With the **exact** matched speed and a limiting reading above $2\epsilon$, the cost diverges even along any unbounded observation schedule. The argument gives no rate. We have yet to verify visibility at zero offset. On a suitable smaller interval we can choose a matched speed and offset giving the double logarithm, but that is a different instrument.

The package includes the full analytical estimates, both pole conventions, the integer node table, the original generator and a standalone verifier. My main request is an independent check of the large-rapidity exclusion, the transfer error between nodes and the identification with Saalmann’s generic-potential definition. Those are the steps where a mistake would change the principal conclusion.

## What if the matched wave misses the window?

I think we can go further than the visibility criterion. **For almost every receiver speed in the outgoing range, every fixed offset works, including zero.** We can use a sequence of slightly different waves that pass the receiver at successively later times. The wave travelling at exactly the receiver speed can remain out of view.

Here is the proposed proof. Take the closed phase sets on which a common rational displacement $p$ and onset time work to within half a percentage point. Their compact speed images $E_i$ form a countable cover of the outgoing speed interval $V$.

By the Lebesgue density theorem, almost every $v\in V$ is a density-one point of at least one $E_i$. Fix that set and its $p$. Prescribe $X(t)=vt+d$ with **any** finite $d$. Put $A=|d-p|$ and choose the sign towards $d-p$, taking plus at zero.

Observe only at $t_j=16^j$. At each sufficiently late observation choose a preparation in that same set with speed in

$$
v\ \pm\ \left[(A+3)/t_j,\ (A+6)/t_j\right]
$$

using the chosen sign. Such a speed exists. The target interval has length $3/t_j$, while the missing speed measure within distance $(A+6)/t_j$ of $v$ is $o(1/t_j)$.

The new trial centre is three to six units from the receiver. Every earlier choice is now at least $16(A+3)-A\ge48$ units away. Each new preparation therefore requires a distinct label. The reporting deadline changes the number of usable samples by only a bounded amount. On the full phase interval this gives

$$
N^*(T)\ge\log_{16}T-O(1),\qquad B^*(T)\ge\log_2\log T-O(1).
$$

There is a matching result on a **single compact subfamily retaining arbitrarily close to all the phase length and all the speed length**. Keep a sufficiently large finite union of the closed sets. On that same family the fixed receiver saturates, the moving receiver costs $\log_2\log T+O(1)$ for almost every retained speed, and the array costs $\log_2 T+O(1)$. The constants may deteriorate as the excluded measure shrinks.

**The question I would now put to you** is whether the exact phase-14 speed is a density-one point of one such speed image. A positive answer would give the scheduled lower bound for our zero-offset detector. Almost-everywhere reasoning alone cannot decide a prescribed speed.
