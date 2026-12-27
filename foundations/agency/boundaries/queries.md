# How many interventions identify every independent block?

[Forecast](query-protocol.md) · [Inference criterion](contacts.md) · [Design and enumeration](queries.py) · [Exact results](queries.json)

**For a binary line with a known radius and independent programmable outputs, the worst-case number of simultaneous preparations can be fixed even as the line grows.** This prices repetitions. A longer line still costs more prepared bits, detectors, storage and collection time per repetition.

## Contract

There are $n\ge2$ labelled sites. A trial sets all their initial bits and delivers one output bit per site at a fixed deadline. Repeat the same law from the same blank conditions. Output $i$ is an unknown deterministic Boolean function of the sites within distance $R\ge1$ of $i$, truncated at the ends. Its multilinear polynomial over the binary field has degree at most $r\ge1$. Include arbitrary constants and independently chosen functions, including laws with only one nonconstant output. No free reference trial or observations on the way. We seek every partition in which each block's outputs depend only on inputs in that block.

This is a larger class than the identical XOR elements in the first experiment. It is an input-output promise. It imposes no separate gate count, translational symmetry, conserved quantity, bandwidth inside a neighbourhood, or bound on preparation precision. Giving the investigator prior knowledge of a common microscopic rule can reduce the cost.

### Bound

Set $w=\min(n,2R+1)$. The exact minimum worst-case number of trials, even with adaptive choice of the next preparation, is

$$
D(w,r)=\sum_{j=0}^{\min(w,r)}\binom{w}{j}.
$$

**Sufficiency.** Colour the sites periodically with $w$ colours. Each allowed interval contains at most one site of any colour. For each set of at most $r$ colours, turn on exactly those colours. Each output thus sees every local input of weight at most $r$. In the multilinear expansion, evaluating at a set $S$ gives the XOR of coefficients of subsets of $S$. Subtract the coefficients already recovered for smaller sets. Induction determines every coefficient, including the constant. An input is essential exactly when some nonzero monomial contains it, since the finite difference in that variable then has a nonzero multilinear expansion. Compute all compatible partitions using the [edge criterion](contacts.md).

**Necessity.** Follow the branch of an arbitrary strategy on which all outputs always vanish. Every input bit must have taken both values on this branch. Otherwise another allowed device at a neighbouring site can output that bit XOR its fixed value. The strategy would see the same answers but the singleton partition would fail.

Choose a site with a full $w$-input interval. Its possible laws form a vector space of dimension $D(w,r)$. Fewer trials leave a nonzero polynomial in the kernel of evaluation on the chosen inputs. Such a polynomial cannot be a function just of the site's own bit. It vanishes on examples with both values of that bit. Thus a device producing it here, and zeros elsewhere, has a cross-site dependency. Its entire transcript is identical to that of the zero device, which keeps even an adaptive algorithm on the same branch. The required sets of partitions differ. This proves necessity even for deciding whether the all-singleton partition works.

Notice why charging for the baseline matters. Constants never cross a boundary. Yet a nonzero constant can cancel a cross-input term precisely on the tested preparations. The proof needs the freedom to choose that offset.

## A challenge independent of the proof

At each of four sites enumerate truth tables on its actual neighbourhood, filtering by parity on every $(r+1)$-dimensional face. This detects degree above $r$ through finite differences. Expand each function onto the sixteen full inputs and remove all functions of the site's own bit alone. A set of trials fails if a remaining function is zero on every tested word. One such function supplies an indistinguishable pair against the all-zero device. Conversely any two laws agreeing on the tested inputs differ there by a vanishing function. If all such differences are local to the same site, no change of their cross-site dependencies is possible.

A second implementation computes nullities of the full evaluation map and its restriction to functions of the site's own bit. Equality at each site gives the same criterion. We compared both implementations on every one of the 65,536 subsets at each degree and geometry, for 393,216 comparisons.

| Degree bound | Line minimum | Line designs at minimum | Four-site ring minimum | Ring designs at minimum |
|---:|---:|---:|---:|---:|
| 1 | 4 | 448 | 4 | 112 |
| 2 | 7 | 128 | 7 | 16 |
| 3 | 8 | 16 | 8 | 2 |

The ring has the same minima here, although **the proposed periodic line design fails on the ring**. Sites 1 and 4 always agree under the repeated three-colour preparation. On the ring, output 1 can XOR these two inputs and hide the dependence. This counterexample is already affine. Separate ring minima above come from enumeration only.

We checked 144 additional design settings across lengths 3, 7, 17 and 65, radii 1 to 4 and degree promises 1 to 9, including removal of the first, middle or last trial and increasing the allowed degree when possible. The four-site affine design saves a trial compared with five individual baseline-and-singleton tests. Raising the promise to quadratic breaks that guarantee.

The full-degree case is closely related to covering arrays for selected interactions, as studied by [Moura, Raaphorst and Stevens](https://arxiv.org/abs/1901.05386). Boolean interpolation and the kernel dimension argument use established mathematics. This is a result under the declared boundary contract with no claim of historical priority.

## Time and physical cost

If influences move at most one site per tick, $R=T$ is a safe upper bound after integer time $T\ge1$. For fixed degree and a line longer than the causal interval, the sufficient trial count grows polynomially in $T$. Unrestricted local functions give $2^{2T+1}$ trials under that promise. Necessity for a particular physical apparatus requires it to admit the adversarial functions used above. A propagation bound alone cannot provide that premise.

A common clock, independent preparation at each site, perfect readout at the same deadline, a return to the same initial conditions and joint collection are expensive assumptions. The procedure identifies response dependencies. It cannot certify which material components persist, how many subjective perspectives exist or how an embedded observer can afford the survey.
