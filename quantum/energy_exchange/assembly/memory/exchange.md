# Can exchanges alone produce a memory?

[Study](README.md) · [Task and source](response.md) · [Pinned trials](swaps.json) · [Feedback](loops.json) · [Motion](motion.json) · [Classical control](order.md)

## Remove the direct conversion

Use a tagged carrier M and two identical visitors. The spin label is binary. Each visitor hops to adjacent sites with amplitude −1. On a hop entering or leaving M's site interchange the two spins. Call the transposition $S_i$. It is its own inverse, so the two directions of a link are Hermitian conjugates. No term asks whether the other visitor is there. Start with zero hopping for M, retaining its position in the wave. Give each coincident pair energy $U$ and also test $U=0$. Even at zero, hopping with exchange is an interaction.

This device conserves the total count of each spin. If the carrier and visitors already agree, the motion is ordinary. Otherwise track the minority spin in the three possible positions. Moving it off M is the event that changes M. A raw reading takes its spin directly, even during a contact. For the decoded reading first exchange at each site containing M and exactly one visitor. This is an extra local operation on the outgoing state. It requires resolving single from double occupancy. The raw control dispenses with it.

The [launch](swap.py) has the disjoint momentum supports of the [incoming waves](response.md). Rephase the three beams for the actual free dispersion with the nominal focus at $T$. To remove initial M contact while retaining support, project the symmetric visitor momentum array $F$ to zero row sums. For support matrix $W$, subtract $W_{ij}(\lambda_i+\lambda_j)$ with $(\operatorname{diag}(W\mathbf1)+W)\lambda=F\mathbf1$ on its range. Renormalize. This is an orthogonal projection before normalization. The change in the main case was $6.12\times10^{-7}$ in norm. The visitor pair is allowed to coincide. This preparation differs from the dimer projection used in the direct conversion study.

## Why the odd wave is protected

Change basis by the decoder at each configuration. With a single visitor every exchange is cancelled. With two, away from triple coincidence only one visitor changes contact on a hop. That exchange is again cancelled. In relative coordinates the exceptional vertex is the origin. A hop from a single contact with $j$ to the triple by visitor $i$ has spin factor $S_iS_j$ in the new basis. These products in opposite orders are distinct three-cycles. Only four undirected links touch the origin. They need no explicit three-particle term in the original dynamics.

Reflection reverses both relative positions. The decoder commutes with it. An odd wave vanishes at the origin, and contributions into it cancel in opposite pairs with equal spin matrices. The exceptional links therefore have no effect on the entire odd subspace. This proves an exact zero for decoded changes from a contact-free launch for every flight time. It does not imply a zero raw spin at a contact. The control obtained by conjugating **all** ordinary links with the decoder cancels even for bright inputs. The symmetric spin component propagates with the plain kinetic operator in both cases.

At angle 0.55 and width 0.075 read at $2T$. The listed inputs all have M initially different from the two visitors. The last column is a different experiment, averaging over a stream.

| $U$ | $T$ | Sites | Even decoded change | Odd decoded change | Correct after 128 pulses |
|---:|---:|---:|---:|---:|---:|
| 0 | 48 | 384 | 0.05586678 | below $10^{-28}$ | 0.98669358 |
| 0 | 48 | 512 | 0.05586687 | below $10^{-28}$ | 0.98669366 |
| 0 | 72 | 512 | 0.05586649 | below $10^{-28}$ | 0.98669333 |
| 0 | 96 | 768 | 0.05586673 | $3.64\times10^{-32}$ | 0.986694 |
| −2 | 96 | 768 | 0.01423987 | $2.10\times10^{-32}$ | 0.799664 |

The unbound illustration gave raw changes 0.05586990 even and $1.34\times10^{-13}$ odd. At $T=72$ displacing the carrier by 36 cells in the incoming lobe before reflection cut the even value to 0.00770547. The prepared wave and collision geometry matter.

## What changes because of the stored spin?

Now a write makes M agree with the visitors. Give each pair colour $b$, even if $b=H$ and odd otherwise, with fresh fair $b$ and fixed hidden target $H$. Let $x,y$ denote the even and odd mark probabilities when M differs from both visitors. Orthogonal visitor spin records remove the off-diagonal term between a retained and a changed M on tracing the visitors. With $a_n=\Pr(m=H)$,

$$a_{n+1}=[1-(x+y)/2]a_n+x/2,\qquad a_0=1/2.$$

Thus for $x+y>0$ the limit is $x/(x+y)$, and the next change probability is $[(1-a_n)x+a_ny]/2$. A large change probability with $x\simeq y$ is useless for this task. If the source loses its relative phase, both rates are replaced by their average. The [map](loop.py) is conditional on a fresh joint spatial wave each time. The delivery apparatus transfers the spin only. A change to this assumption requires following the outgoing modes.

In the zero-energy pinned example the chance of a change on the next pulse fell from 0.01396668 to 0.00037169 after 128 pulses. Mean carrier–visitor contacts fell from 0.00008644 to 0.00000230. The two visitors' coincidence probability fell from 0.00010994 to 0.00000299. At 1,024 pulses the contact reading was below $2\times10^{-13}$ and flipping M raised it to 0.000172885. Replacing just M by its marginal fair distribution restored the initial law. There was no success filter or detector feedback. The same spin that stores the past controls how it will be changed. The rule that implements this control stays fixed.

Even without decoding, the 1,024-pulse accuracy exceeded 0.99999 for $U=0$. With decoding the same task at 90% visibility approached 0.95 and complete dephasing gave 0.5. At perfect visibility and independent spin-error probability 0.0001 after each pulse the accuracy was 0.996445. At $U=-2$ the decoded accuracy after 1,024 pulses was 0.999668 and the visitor coincidence probability **increased** from 0.00036458 to 0.00038040. This is an occupation reading, with no projection onto an outgoing bound pair.

## Can M move?

Allowing M to hop without exchanging breaks the proof. At $T=72,N=512,U=0$, hopping 0.01 gave $x=0.0559875,y=0.00037365$ and 1,024-pulse accuracy 0.993370. Hopping 0.1 gave $x=0.0910589,y=0.0365421$ and accuracy 0.713622. Hopping 1 gave accuracy 0.500400 but the probability near the periodic seam reached 0.0468. [We kept that run](swaps.json) and repeated it on larger rings.

A [new attempt](motion-plan.md) uses equal hopping −1 and a second binary state $q$ of M, initially $(|0\rangle+|1\rangle)/\sqrt2$. A carrier hop toggles $q$. A contact $C_i$ is active when visitor $i$ is at M and $q=0$. Keep the spin-independent energy $U$ on **all** coincidences. On each hopping edge use the negative of

$$I+\sum_{i:\,C_i\ {\rm changes}}(S_i-I)$$

in addition to any flag toggle. The terms add, including when both act. For a double change the matrix $S_1+S_2-I$ has norm 2 in the minority sector. This is Hermitian Hamiltonian evolution. Individual edge matrices need not preserve norm. An isolated carrier in the symmetric flag state has ordinary dispersion $-2\cos k$ and site variance $2t^2$ from a localized start.

Now decode only single **active** contacts. If a carrier hop changed both indicators while trading one visitor for another, a contact would have to be active at each end. The toggle forbids this. Both can change together only on entering or leaving an active triple. All remaining exceptional edges touch that vertex. Reflection pairs the incoming edges, so the same odd-subspace proof applies, including carrier motion. It uses translation momentum zero. The [solver](motion.py) evolves both flag states before decoding and checks against an independent matrix on the three positions.

There is a price. On the even rings $q\oplus(x_M\bmod 2)$ is conserved. In each sector activation is equivalent to an alternating set of sites. The initial wave supplies both sectors. A translation does not select a preferred site, but this design retains the parity reference. One cannot delete the flag for arbitrary future probes. For example, an isolated carrier initialized in the symmetric flag state has unit X expectation, whereas dephasing between these sectors at a definite site erases it.

### Results for free motion

At $T=72$, on 896 sites the **original** rule with no spin exchange on M hops still gave $x=0.96244530,y=0.96090460$ without attraction. The seam probability at read fell below $6\times10^{-10}$. Accuracy remained 0.500401. With $U=-2$ it was 0.497768. The failed contrast survives the size check.

| Toggle on every M hop | $T$ | Sites | $x$ decoded | $y$ raw | Accuracy at 128 decoded | At 1,024 decoded | At 1,024 raw |
|---|---:|---:|---:|---:|---:|---:|---:|
| $U=0$ | 48 | 640 | 0.05387699 | 0.00015342 | 0.984832 | >0.99999 | 0.997186 |
| $U=0$ | 72 | 896 | 0.05362493 | 0.00000215 | 0.984579 | >0.99999 | 0.999960 |
| $U=0$ | 96 | 1024 | 0.05364424 | $6.85\times10^{-8}$ | 0.984598 | >0.99999 | 0.9999987 |
| $U=-2$ | 48 | 640 | 0.00186998 | 0.00012957 | 0.556422 | 0.808147 | 0.954443 |
| $U=-2$ | 72 | 896 | 0.00161837 | 0.00000242 | 0.549215 | 0.781745 | 0.968413 |
| $U=-2$ | 96 | 1024 | 0.00161378 | $8.73\times10^{-8}$ | 0.549082 | 0.781230 | 0.968726 |

All decoded odd probabilities with the ideal toggle were below $5\times10^{-32}$. At $T=96$ changing 896 to 1,024 sites shifted decoded $x$ by less than $4\times10^{-9}$ for either energy. The larger differences across $T$ include a change of incoming wave. Agreement across sizes is a check on these finite calculations, with no assertion of a certified scattering limit.

### A perfect zero can slow acquisition

The last row shows a cost of decoding. It eliminates the odd writes and also takes the even rate from 0.00540724 down to 0.00161378. At 1,024 encounters the direct spin reading does better. For a fixed target, the ideal decoder ultimately wins because $y=0$ and $x>0$.

As an adverse control, add $-\gamma X_q$ acting at rest without a spin exchange. At $T=72,N=768$ and $U=0$, $\gamma=0.1$ raised $y$ to 0.049178 and reduced decoded accuracy at 1,024 to 0.679588. With attraction a smaller perturbation had the opposite effect over the finite window. For $U=-2$ and $\gamma=0.01$, $x=0.00554476,y=0.00003888$ gave 0.964880, up from 0.781744. This perturbation is a **coherent Hamiltonian term**. It supplies no random choices.

For any two records with $0<x+y<2$, the fixed-target error is

$$1-a_n=\frac{y}{x+y}+\left(\frac12-\frac{y}{x+y}\right)\left(1-\frac{x+y}{2}\right)^n.$$

The first term prices false changes, the second the time to acquire a useful bit. This explains how the imperfect case can win early and lose late. A future test can vary the persistence time of the source independently of the read deadline. If the target flips after each encounter with independent probability $r$, the same model gives stationary excess accuracy

$$a_\infty-\tfrac12=\frac{(1-2r)(x-y)}{8r+2(1-2r)(x+y)}.$$

This follows by multiplying the centred recurrence by $1-2r$ after each transition. It prescribes no mechanism for adjusting $\gamma$ and does not establish that the system can choose its own sensitivity.
