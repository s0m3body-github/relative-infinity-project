# The price of resolution

[Upper bound](bound.md) · [Rate calculations](countingrate.json) · [Ordered contacts](countingwalk.json)

Use the same isolated partners, one use per site, arbitrary fixed order, exact preservation on the basis words and an error of at most b on every count. Let $J_*$ be the largest achievable joint return (or its supremum). Write $d=n-2b\ge1$. With d = 1 only two extremes have to be separated. At d = n the count must be exact.

## Two constructions with equal inputs

**One simultaneous pass.** Prepare n meter bits in the equal coherent sum of all strings of weight at most b. At each site XOR in the signal before and after the operation. For word x this translates the meter by x without changing the intended signal, including its correlations with its reference. Reading the weight gives the required accuracy. The averaged translated vector is uniform, giving [the earlier construction](../imprint/restricted.md)
$$
J_{\rm ball}=2^{-n}\sum_{k=0}^b\binom nk.
$$
This requires a prepared correlated state, the two contacts per signal and a weight reader. Report size alone understates the apparatus.

**A chain of blocks.** Divide b into d nonnegative integer allowances $b_i$ as evenly as possible. Block i uses $l_i=2b_i+1$ consecutive sites, so $\sum l_i=n$. Use the [two-level travelling meter](../imprint/sequence-results.md) with a fresh blank in each block. At its jth site apply the same controlled reflection before and after the operation. Identity leaves the meter unchanged. Flip reflects it about a line at angle $\lceil j/2\rceil\pi/[2(l_i+1)]$. Both signal paths implement the specified basis operation exactly. In the initial basis the final meter reads zero on all I and one on all X. On every other word either answer is allowed.

Increment a sum initialized to b by each final bit. The count error in each block is at most $b_i$, so the bound holds deterministically for **every** placement of flips. The retained per-block records remain part of the apparatus even if the display shows only the sum. On coherent trials the blocks are independent. Averaging the optional reflections projects successively onto the programmed lines. Thus
$$
J_{\rm blocks}=\prod_i\cos^{l_i+1}\left(\frac{\pi}{2(l_i+1)}\right).
$$
Balanced odd block lengths maximize this product within this family. For $t=l+1$, $g(t)=t\log\cos(\pi/(2t))$ has $g''(t)=-(\pi/2)^2\sec^2(\pi/(2t))/t^3<0$. Transfer two sites at a time from longer to shorter blocks until lengths differ by at most two.

There are $2n$ interactions, d initial meter preparations, d final binary readings, programmed axes, a reference phase and an accumulator with $d+1$ possible increments. Independent blocks can run at once. With spacing a and speed limit v the slowest block needs at least $(\max l_i-1)a/v$ for transit alone. Bringing the answers together costs extra. A single travelling assembly can reuse hardware only with a fresh blank or a priced reset and enough travel time. The unitary gate model leaves energy, readout implementation and reset heat open.

## A transition with a necessary and sufficient condition

The [upper bound](bound.md) implies
$$
\frac{d^2}{2(n+1)}\le -\ln J_* \le \frac{\pi^2 d^2}{4n}.
$$

For the left inequality put $c=\lfloor n/2\rfloor$. The ceiling is $\binom nb/\binom nc$ for even n, with an additional factor $n/(n+1)$ for odd n. The negative log of the ratio is
$$
\sum_{i=b+1}^c\ln\frac{n+1-i}{i}
\ \ge\ \frac{2}{n+1}\sum_{i=b+1}^c(n+1-2i)
=\frac{d^2-(n-2c)^2}{2(n+1)} .
$$
Use $\ln t\ge 2(t-1)/(t+1)$ for $t\ge1$. In the odd case $\ln(1+1/n)\ge1/(n+1)$ covers the missing term.

For the right inequality use the blocks. On $[0,\pi/4]$, $\tan x\le 2x$ by integrating $\sec^2 x\le 2$. Thus $-\ln\cos x\le x^2$. If the lengths are l and $l+2$ with proportion u of the longer, then
$$
(1-u)/(l+1)+u/(l+3)\le 1/(l+2u)
$$
by multiplication, since $6u-4u^2\le9/4<l+3$. Hence $\sum_i 1/(l_i+1)\le d^2/n$, which proves the other side.

In particular $J_*\to1$ **if and only if** $n-2b=o(\sqrt n)$. With d proportional to $\sqrt n$ it stays bounded away from zero and one. For $d/\sqrt n\to\infty$ it tends to zero. This statement concerns the best devices with the stated resource freedom. A particular meter may perform much worse.

## At fixed fractional precision

Put $p=b/n$. The ball design is within a factor of $2^n/\binom nc\le n+1$ of the universal upper bound, since the ball contains the weight b shell alone. The discrepancy in negative base-two log return is at most $\log_2(n+1)$. The binomial coefficient obeys
$$
2^{n h_2(p)}/(n+1)\le \binom nb\le 2^{n h_2(p)}.
$$
Indeed, b is a mode of the binomial with parameter p, so its probability lies between $1/(n+1)$ and one. It follows that
$$
-\log_2 J_* = n[1-h_2(b/n)]+O(\log n).
$$
This holds for simultaneous and ordered contacts alike. It does not imply equality of their finite optima. These bits describe a log probability. They are neither memory bits nor bits of quantum randomness entering an organism.

| n at $b=n/8$ | Minimum loss from ceiling | Ball loss | Block loss |
|---:|---:|---:|---:|
| 8 | 3.129 | 4.830 | 5.457 |
| 64 | 28.625 | 31.744 | 43.655 |
| 1,024 | 466.794 | 471.899 | 698.482 |
| 32,768 | 14,955.884 | 14,963.487 | 22,351.435 |

## Adverse controls

At 1,024 sites with allowance 511 the two blocks have lengths 511 and 513. Ideal J is 0.995202. Reversing their schedules still separates the endpoints exactly, but J falls to 0.248805. Multiplying the meter off-diagonals by 0.99 after each site gives J of 0.076566 and a worst count failure of 0.587764. Alternating angular offsets of $0.1^\circ$ give **J of 0.972181 with a worst count failure of 0.997875**. A high return can accompany an almost useless count at an extreme.

Here all I always leaves the blank fixed, even with these imperfections. Only all X can exceed an individual block allowance, by undercounting by one. A global failure requires some block to fail. The all-X word saturates this union bound in the sense that any such failure spoils the sum, giving $1-\prod_i(1-p_i)$ under independent block noise. The [calculation](walk.py) checks this formula against the complete distribution for short words, including all dephasing paths. It also checks local and joint return from the Gram matrix and short ideal contacts against explicit Bell amplitudes. Signed floating residuals around zero remain in the data. A nonzero physical error is disqualifying for the strict task.
