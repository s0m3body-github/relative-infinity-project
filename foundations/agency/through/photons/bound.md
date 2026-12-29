# How much input variation must a binary answer retain?

[Study](README.md) · [Registered question](protocol.md) · [Tests](lightlimit.json) · [Application](observations.md)

## Two exchanges

In one trial a fair command $X=1$ places the high mean first, $X=0$ second. Let $P,Q$ be the resulting laws of the two counts. Let $H$ include the detector's preparation and all independent nuisance tapes. At fixed $H$ the device chooses the first interval on some set $A_H$ of count pairs. The device may be nonlinear, noisy and history dependent. Conditional on the design, $H$ must be independent of the current assignment and count draws. Any other marks must be simulable from the counts and independent randomness, without knowing $X$. This permits, for example, the same normalized spatial and temporal illumination profiles at both intensities. It excludes a timing cue, different spectra or a command wire.

Write $p=P(A_H)$ and $q=Q(A_H)$, $d=E_H(p-q)$ and $V=\mathrm{TV}(P,Q)$. Keeping $X,H$ fixed, resample only the counts. Average equally over the two command orientations. Then

$$
U=E_H\frac{h_2(p)+h_2(q)}{2},\qquad
D=E_H[p(1-p)+q(1-q)].
$$

$U$ is the remaining answer entropy, in bits. $D$ is the probability of changing the answer on an independent redraw. These are counterfactual properties of a specified source and detector. Repeating the experiment on another day also changes the detector. No two observations in this archive hold the rest of the world fixed.

## A bound requiring only overlap

Set $v=|p-q|\le V$. At fixed $v$ both costs are concave along the segment from $(v,0)$ to $(1,1-v)$, after interchanging coordinates if necessary. The endpoints have equal cost. Thus the costs are at least $h_2(v)/2$ and $v(1-v)$. Use the chords from zero to $V$, then $E_H v\ge |d|$.

$$
U\ge |d|\frac{h_2(V)}{2V},\qquad D\ge |d|(1-V).
$$

If $V=0$ the only possible $d$ is zero and both minima vanish. If $|d|>V$ the model is inconsistent. At $V=1$ a perfect command reader mixed with constant responders can cost zero. For $0<V<1$ both bounds decrease as the allowed $V$ increases at fixed $|d|$.

For independent Poisson means $a>b\ge0$ the square-root overlap of one marginal is $\exp[-(\sqrt a-\sqrt b)^2/2]$, by summing the exponential series. The pair overlap is its square. Cauchy–Schwarz applied to $|\sqrt P-\sqrt Q|(\sqrt P+\sqrt Q)$ gives

$$
V\le\sqrt{1-\exp[-2(\sqrt a-\sqrt b)^2]}.
$$

This upper limit alone suffices for the [schedule control](observations.md#giving-the-observer-the-past). With $b=0$, $V=1-e^{-a}$ exactly. Choose first only for a positive first count. Then $(p,q)=(V,0)$ and mixing with constants achieves both chords. For a very bright pulse the command is almost perfectly encoded and a good score may force very little sensitivity to count noise.

## Sharp answer from one released contrast

For each integer $k\ge1$ evaluate $p_k=P(N_1-N_2\ge k)$ and $q_k=Q(N_1-N_2\ge k)$. Plot each of the two costs against $p_k-q_k$. Add the origin. The lower convex envelope for each plot separately is the exact minimum at $|d|$, in the model permitting arbitrary randomization over response laws.

**Proof.** On finite support the convex hull of all $(p,q)$ is a sum of segments from zero to $(P_i,Q_i)$ for each count cell $i$. To maximize a linear functional, include the cells where its coefficient on that segment is positive. Vertices therefore come from likelihood thresholds or constants. Tied cells give edges whose endpoints suffice. For any interior point, mixing its vertices can only reduce the average of either concave cost. Conversely, every vertex mixture is implementable with a nuisance draw fixed over the counterfactual redraws. Reflection in the diagonal or complementation preserves cost. Mixing positive and negative contrast cannot improve the lower boundary since one can instead scale a mixture of absolute contrasts toward the zero-cost origin.

For positive means, the likelihood ratio is $(a/b)^{N_1-N_2}$. Interchanging the counts and complementing replaces any threshold $k\le0$ by $1-k$. The finite proof extends by truncating on symmetric squares, or directly by compactness of the sum of absolutely summable segments. The limiting points at infinite thresholds are constants. At zero low mean the preceding dark-interval construction suffices. This result uses the contrast alone. Fixing both response rates, restricting the memory, or requiring a common response function across intensities can further constrain the minimum.

**A failed shortcut.** The $k=1$ point maximizes contrast. Mixing it with constant responders can be suboptimal. In 204 positive-mean designs, five entropy envelopes and 134 change envelopes improved by more than $10^{-8}$ somewhere. At $a=0.140625,\ b=0.125$ and $|d|\simeq0.00171157$, a cost of 0.0610945 bits beats 0.0619223. See [the complete reduction](lightlimit.json).

## Numerical limits and failure retained

A first implementation subtracted rounded proportions to compare coordinates. At weights $(30,6,30)$ and $(2,1,2)$ for the two three-outcome marginals, identical exact contrasts could be assigned different horizontal positions. The [first run](first.json) gave a worst cost discrepancy of 0.352003. Taking the absolute difference of integer numerators first gave zero on that example. The float regression includes $0.4-0.3$ versus $0.1-0$. A subsequent missing test import also failed and was corrected before the final comparison.

On 4,096 pairs of finite laws, each with 512 decision maps, the largest difference at a hull breakpoint was $2.23\times10^{-16}$ or less. A separate HiGHS linear program over all 512 response costs at $0.6 V$ differed by at most $1.12\times10^{-16}$. The check includes the two cost functions separately.

For Poisson means the [solver](overlap.py) uses mode-centered recurrences. The lower cutoff is at most $\mu-12\sqrt\mu$ or zero. The upper cutoff is at least $\mu+72+12\sqrt{\mu+36}$. The standard exponential-moment bounds $\exp(-t^2/(2\mu))$ below and $\exp[-t^2/(2(\mu+t))]$ above bound each discarded tail by $e^{-72}$. Conditioning on the retained counts changes any set probability by at most $\tau=4e^{-72}$. For a fixed rule the entropy and change errors are bounded by $h_2(\tau)$ and $2\tau$. These bounds cover truncation. Roundoff and a change of hull segment at an endpoint need separate checks. With distinct supports after truncation the code may report an exactly zero floor. At $k=1$ the direct sums and an independent Skellam distribution calculation agreed within $5\times10^{-15}$ on the 204 designs. The reported estimates are floating-point diagnostics. Values below $10^{-10}$ should be treated as unresolved.

## What breaks the inference?

An independent channel giving the command to a fraction $e$ of responders can contribute up to $e$ of the observed contrast for free. If $g$ is the cost curve, the sharp remainder at a fixed allowed fraction $e<1$ is

$$
(1-e)\,g\!\left(\frac{(|d|-e)_+}{1-e}\right).
$$

A larger required residual contrast than $V$ rejects that mixture. Split the population according to channel access and apply the original bound to the rest. A perfect command response or its reversal on the informed trials achieves the required contribution. For $e=1$ any conditional response frequencies can be produced using the label and a fixed independent uniform tape. An unrelated replay alone gives zero expected contrast. With perfectly disjoint input laws, a noiseless detector requires no fresh entropy.

Finally a pair of preloaded independent uniform numbers can be transformed by the quantiles of the two selected Poisson laws. This reproduces the full count and response law without the responding gate ever seeing the command. Predetermining the uniforms removes openness conditional on the complete initial state. These calculations bound sensitivity to replacing the input realization. Identifying that sensitivity with genuinely open alternatives requires a separate physical premise.
