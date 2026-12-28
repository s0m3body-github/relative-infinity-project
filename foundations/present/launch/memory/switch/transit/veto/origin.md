# Can moving a meter boundary manufacture a perfect score?

[Issued challenge](origin-plan.md) · [Exact calculation](origin.py) · [Evidence](origin.json) · [Momentum inputs](guide.json)

Take the centred guide at nominal forward velocity. With a half-unit shift of the rounding boundaries the receiver gets **every answer right at 1/64 and two wrong at 1/128**. The ground truth, the fraction of a unit and the decision rule are fixed. The sign of a very small mechanical impulse has changed under refinement.

## Which instrument is being used?

Write $p_i$ for the individual outgoing momenta in the calibrated units and $S=p_0-2p_1+p_2$. The [collective guide](guide.md) reads $S/\sqrt2$ and rounds once. The alternative instrument uses the sign of
$$
m(c)=N(p_0+c)-2N(p_1+c)+N(p_2+c)
$$
where $N$ rounds to the nearest integer with even ties. A final rounding of $m/\sqrt2$ has the same sign for every nonzero integer $m$. A zero is unresolved. A common shift of the three inputs would cancel before rounding.

When $p_0=p_2$, the vote is twice a difference of two monotone functions of their respective readings. It can vanish, but it **cannot reverse the raw order** between $p_0$ and $p_1$. With perfectly centred motion the first and last impulses are equal and $p_1=-2p_0$. For a small nonzero $p_0$, the half-unit setting places the two signs on opposite sides of a rounding boundary. This makes an arbitrarily small sign visible, including the wrong one. The two older histories at separations 64.78125 and 66.78125 need negative signs. Their raw votes are positive at the finest pitch at all three speeds. Hence no common choice can give a perfect result there, even at an isolated tie.

## Exhausting the common setting

The interval $0\le c<2$ suffices because $N(x+2)=N(x)+2$. Between ties the vote repeats after one unit. At a tie it need not. For each triple include all points $c=1/2-p_i\bmod 1$ and their translates by one. Test the points themselves and one midpoint per open interval. Add zero and half a unit as explicit probes. Compute lengths from the printed decimal momenta with rational arithmetic. The joint sweep uses one and the same setting throughout all 1,152 decisions.

| Pitch | Speed divided by nominal | At zero | At half a unit | Fraction of offsets giving 128 correct |
|---|---:|---|---|---:|
| 1/64 | 0.99 | 126 / 2 / 0 | 128 / 0 / 0 | 16.73% |
| 1/64 | 1 | 126 / 2 / 0 | 128 / 0 / 0 | 3.90% |
| 1/64 | 1.01 | 126 / 2 / 0 | 128 / 0 / 0 | 14.87% |
| 1/96 | 0.99 | 126 / 2 / 0 | 128 / 0 / 0 | 1.38% |
| 1/96 | 1 | 125 / 3 / 0 | 126 / 0 / 2 | 0 |
| 1/96 | 1.01 | 126 / 2 / 0 | 126 / 0 / 2 | 0 |
| 1/128 | 0.99 | 126 / 2 / 0 | 126 / 0 / 2 | 0 |
| 1/128 | 1 | 125 / 3 / 0 | 126 / 0 / 2 | 0 |
| 1/128 | 1.01 | 126 / 2 / 0 | 126 / 0 / 2 | 0 |

Counts give correct / blank / wrong. These are fractions of a calibration interval. Interpreting them as probabilities would require a distribution for the offset.

The joint sweep visited 4,610 points and the intervals between them. Zero gave 1,132 correct and 20 blanks. Half a unit gave 1,142 correct, no blanks and ten mistakes. Exactly $34371364601177427/50000000000000000$ of the offset range, about 68.74%, had no errors. With that restriction we maximized the least correct count among the nine groups, then minimized total blanks. The optimum was 126 with 15 blanks in total. One open interval attaining both is
$$
0.38990004667636 < c < 0.39078699741573 .
$$
Across all nine, 126 individual histories remain correct everywhere. Selecting this interval used the labels. The unmodified collective guide already achieved the same 126 joint passes. No single record has an isolated tie decision differing from both neighbours in these data. The [synthetic control](test_origin.py) has just such an isolated blank.

At half a unit the distance to a rounding boundary is the distance of the original component to its nearest integer. Both decisive histories pass the 0.001 guard on the coarse and fine nominal grids. For the older 66.78125 reading at 1/96 and speed 1.01 the minimum is only about **0.0003223**. The arithmetic result at that setting has less margin than requested. The guard covers neither new field solutions nor unknown apparatus errors.

On the positive affine launch at coarse nominal speed, the initial 128 correct fall to 126 with two blanks after the half-unit shift. About 20.4% of offsets give perfect performance and some give mistakes. Neither sign of a disturbance in the measured mode admits even one error-free setting. All eighteen gradient cases and both signs of the affine and active controls appear in the [comparison table](origin.json).

## Two independent adjustments

Suppose the offsets can vary as $(c+s,c,c-s)$. This can leave the unrounded vote exactly unchanged while changing the rounded sign. The full set of possible integer votes for one triple is
$$
|m-S|<2\quad\text{or}\quad |m-S|=2\ \text{and }m\text{ is even}.
$$

**Necessity.** The three individual rounding errors have magnitude at most $1/2$. Weighting by $(1,-2,1)$ bounds the total by two. Equality requires three ties. All three rounded integers are then even.

**Construction.** Put $e=(S-m)/4$. Aim for pre-rounding values $(m+e,-e,e)$. Their second difference is $S$, so their difference from $p$ has vanishing second difference and is an allowed offset. The rounded triple is $(m,0,0)$, including the equality case when $m$ is even. Reducing either adjustment modulo two into $[-1,1]$ preserves the vote even at ties. This argument assumes no clipping.

The calculation verified 15,872 constructive witnesses over 31 groups. In the centred coarse nominal group both ambiguous histories admit either sign or a blank under these two adjustments. Each witness concerns a single triple. Combining separately chosen witnesses would give a classifier an answer key. Only the common-offset study above scores one calibration across an entire group.
