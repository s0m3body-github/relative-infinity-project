# How many repeat readings can an intervention replace?

[Earlier lower bound](../photons/depth.md) · [Question](protocol.md) · [Integer test](split.py) · [All splits](loopsplit.json)

Pair $2r$ pixels, $r\ge2$. The gate receives $x_i=s_i\lor f_i$ with stored $s$ held over the group and new independent occupancies $f$ for each reading. Gate A accepts every mask choosing exactly one pixel per pair with even right-side parity. Gate B takes the odd ones. Both also accept the $r$ masks with every pixel except one right pixel fired.

The earlier argument implies that the gates have identical binary histories whenever $t+\ell\le r$, with $t$ readings and $\ell$ named positions. It requires the joint law of the input columns outside those positions to be permutation invariant. For a table of successful rows at least one pair is untouched by a name and by the omitted rights of the common rows whenever there is a parity row. Swapping the two columns in that pair exchanges the parity gates and leaves common rows fixed. Choose the first eligible pair, so the map is an involution. Inclusion and exclusion gives all output words. If a fixed earlier record has conditioned the preparation, the symmetry must still hold **conditional on it**.

**Every split at $t+\ell=r+1$ suffices for this pair of gates.** Thus a named position can replace one repeat for exact distinction. This does not imply comparable statistical power or a universal sufficiency theorem about other devices.

Clamp the right member of each of $\ell$ different pairs high throughout the group. Put $m=r-\ell$. Stored and incoming probabilities on each other pixel are $a$ and $q$ respectively. Set

$$
b=(1-q)^r,\quad c=q^{r-1}(1-q),\quad t=m+1.
$$

A stored one on a clamped pixel's partner or two stored ones in any free pair preclude a transversal. A free pair with both stored bits zero balances even and odd by symmetry. Thus the only noncancelling stored words have zero on every clamped partner and one per free pair. Each has probability $a^m(1-a)^r$. If $j$ of these ones are on the right, the possible transversal contributes $b$ to one gate with sign $(-1)^{\ell+j}$. Each of $m-j$ common masks contributes $c$ to both. The gap A minus B in the probability of all ones on $t$ reads is

$$
(-1)^\ell a^m(1-a)^r \sum_{j=0}^m(-1)^j {m\choose j}
\big[((m-j)c+b)^t-((m-j)c)^t\big]
=(-1)^\ell a^m(1-a)^r (m+1)!\,b c^m .
$$

This is an $m$th finite difference of a degree-$m$ polynomial with leading coefficient $(m+1)bc^m$. At smaller positive depths it vanishes. Expanding every failure factor gives the same absolute gap for each length-$t$ word. Total variation is $2^{t-1}$ times the absolute displayed gap. With full independent renewal every time, the two gates have identical product laws at any length if $\ell<r$.

For this fixed clamp and constant independent illumination, maximizing the two monomials separately gives

$$
a=\frac{m}{m+r},\qquad q=\frac{m(r-1)}{r(m+1)}.
$$

At $m=0$ set both to zero. This last mask perfectly distinguishes the two gates. Retuning changes the preparation. It identifies a gate in the known pair and cannot be substituted for an entropy measurement at the original preparation.

| Pixels | Addressed | Reads | TV, fair | TV, retuned |
|---:|---:|---:|---:|---:|
| 4 | 0 | 3 | 0.0234375 | 0.032922 |
| 4 | 1 | 2 | 0.03125 | 0.0625 |
| 4 | 2 | 1 | 0.0625 | 1 |
| 20 | 0 | 11 | $3.00\times10^{-29}$ | $8.71\times10^{-19}$ |
| 20 | 9 | 2 | $1.86\times10^{-9}$ | $1.48\times10^{-7}$ |
| 20 | 10 | 1 | $9.54\times10^{-7}$ | 1 |

The independent count transformed each truth table over supersets of the stored mask and accumulated exact rational moments and count probabilities. All 63 splits from two to ten pairs agreed at fair, optimized and deliberately uneven settings. There were 2,794,148 stored configurations per gate across splits. The short four-pixel result reproduces the previous $3/512$ all-ones difference.
