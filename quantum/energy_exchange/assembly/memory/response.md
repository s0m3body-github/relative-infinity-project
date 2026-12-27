# Can a record change the next collision?

[Study](README.md) · [Single pulse](writes.json) · [Intermediate level](binary.json) · [Position controls](links.json) · [Repeated pulses](sequences.json) · [Interventions](loops.json)

## Which information arrives?

Work on a periodic chain, $\hbar=1$, nearest-neighbour hopping −1 and on-site energy −2 per unordered pair. One particle M is distinguishable, with two identical visitors. Every pulse has total momentum zero. Write $C_i$ for coincidence of M and visitor $i$, and $Q=C_1 C_2$. The [earlier launch](../phase.py) restricts each particle to momentum quadrants disjoint from their reflection. The [cleaning step](../node.py) removes initial coincidence and dimer projections within that support. Write $f$ for the normalized wave, $P$ for spatial reflection and

$$f_\phi=(f+e^{i\phi}Pf)/\sqrt2.$$

Tracing out **any** particle kills the cross term, since its two supports are disjoint. The result holds also for the [exchange preparation](exchange.md), which uses different projections. Thus even and odd can carry a difference invisible to every initial one- and two-particle measurement. No such restriction applies to later interactions of the three. Changing the relative phase at the source changes the joint state.

For the repeated task supply a fair persistent bit $H$ and a fresh fair colour $b$ per pulse. Set both visitor spins to $b$. Pick the even wave for $b=H$ and the odd one otherwise. At fixed input M spin, the two-body reductions cannot see $H$. Even full spatial data alone averaged over $b$ lose it. This statement concerns the source before learning. A retained spin correlated with $H$ can itself reveal the target.

A spin is transferred to a blank bus by taking it past every site once and swapping with M wherever present. In the one-carrier sector this implements exactly one exchange in every position branch, without measuring position. The [circuit check](write.py) includes entangled inputs. A second traversal on fresh material can transfer the spin back. Count a supply of blank registers, time, fresh orbital preparations and isolated outgoing packets. The long runs use the reduced map with those boundary conditions. The [deterministic control](order.md) instead evolves its whole sequence as one freely propagating preparation.

## Direct conversion

Add $-h Q (|000\rangle\langle111|+|111\rangle\langle000|)$ to the ordinary generator $H_0$. An all-equal input separates into the sum and difference channels $H_0\mp h Q$. Their outgoing difference divided by two is the amplitude of a mark on M. Odd waves have a node at triple coincidence, so this amplitude vanishes exactly. The even component of $f_\phi$ carries weight $\cos^2(\phi/2)$. Mixed spin strings are inactive.

In the declared example $h=2$, angle 0.55, $N=1024,T=96$, read at $2T$. The mark probability was 0.00510121459 even and $1.47\times10^{-26}$ odd. All inputs count. The even separated dimer weight dropped from 0.01552042 to 0.01158967, of which 0.00487567 carried a mark. This [finite-distance projection](../collisions.md) is a diagnostic on the wave. The spin reading requires no inference about binding. A stored spin can be read even if there is no outgoing dimer.

## Two pair interactions in succession

[Binary implementation](binary.py). Give M one extra level $e$ of energy $\Delta$. At each carrier contact couple $00\leftrightarrow e1$ and $e0\leftrightarrow11$ with $g=\sqrt{h\Delta/2}$. Add $h/2$ per $00$ or $11$ contact in the compensated version. The four channels reached from 000 are 000, 111, $e10$, $e01$. Take equal-sign combinations of each doublet. For sign $\sigma=\pm1$ the generator is

$$
\begin{pmatrix}
L & \sqrt{\Delta}B\\
\sqrt{\Delta}B & \Delta+H_0
\end{pmatrix},
\quad L=H_0+\tfrac h2(C_1+C_2),\quad B=\sqrt{h/2}(C_1+\sigma C_2).
$$

The low generator is $G=L-B^2=H_0-\sigma h Q$. There is a direct error estimate. For $u(t)=e^{-itG}u_0$ of unit norm insert $(u,-Bu/\sqrt{\Delta})$ into the full equation. The upper row is exact and the lower residual is $(H_0 B-BG)u/\sqrt{\Delta}$. Unitary propagation bounds the norm distance from the exact solution starting at $(u_0,0)$ to $(u(t),0)$ by

$$\frac{2\|B\|+|t|\|H_0B-BG\|}{\sqrt{\Delta}}.$$

The norms are bounded independently of ring size for fixed particle count and hopping. This proves convergence for bounded times. It gives no uniform long-stream approximation. Omitting compensation leaves an extra $-h(C_1+C_2)/2$, even in the limit. The increase of $g$ with gap is a real cost. Effective three-body terms from virtual excitations have precedents in lattice physics, including [Johnson et al.](https://arxiv.org/abs/0812.1387). The internal levels and compensating shifts here are hypotheses.

At $T=24,N=256,h=2,\Delta=512$ the **same-input** direct comparison is 0.00564945618. The compensated mark was 0.00565894047 even and $6.94\times10^{-10}$ odd. The even intermediate weight was 0.00001485173, with full-state error 0.004761. Omitting compensation gave 0.000191145 even. On the isolated pair the two state errors were 0.001188 and 0.255394. Keeping an inactive output for the excited level, after 1,024 compensated encounters the wrong, right and parked populations were 0.027262, 0.970379 and 0.002358. None was selected away.

## Is the result more than filtering survivors?

Let $p$ be the even mark probability and $a_n=\Pr(m\ne H)$ after $n$ direct encounters. Only $m=b=H$ can change, with chance $p$ conditional on those values. Thus

$$a_n=1-\tfrac12(1-p/2)^n.$$

With even/odd visibility $v$ the two transition probabilities toward and away from success become $p(1+v)/4$ and $p(1-v)/4$. A symmetric bit flip or an environmental switch after the encounter with probability $r$ multiplies the centred accuracy by $1-2r$. [The calculation](sequence.py) cross-checks the recurrence against a path expansion and retains the whole population. The 95% goal at 1,024 pulses was set **after** the single-event results.

| Carrier before an identical next challenge ensemble | Correct | Next change | Conditional change entropy, bits | Contact count | Separated weight |
|---|---:|---:|---:|---:|---:|
| Fair | 0.5 | 0.00127530 | 0.0115465 | 0.00493089 | 0.00677752 |
| After 1,024 | 0.963422 | 0.00009330 | 0.0008447 | 0.00559583 | 0.00768832 |
| Then flipped | 0.036578 | 0.00245731 | 0.0222484 | 0.00426595 | 0.00586672 |

Entropy conditions on $H,m,b$ and averages the binary entropy of the next spin change. It is model uncertainty. It does not certify fresh physical randomness. Contact counts sum the three coincidence indicators. No training event is removed. Replacing the carrier by a fair independent one restores the first row. Replacing it by a fresh copy of the same conditional spin distribution given $H$ reproduces all readings in the second row, even though no history entered the replacement. The unconditional distribution of the trained bit is still fair by symmetry.

A fixed alternating colour supply gave 0.963544. Visibility 0.9 gave about 0.917. Switching $H$ after training dropped success to 0.036578, recovering to 0.929520 after 1,024 more pulses. Loss of all phase contrast or shuffling the target independently gives chance. These are examples of a [repeated-interaction model](https://arxiv.org/abs/2106.11974).

For these diagonal inputs, inaccessible outputs and fresh motion, a classical population transition suffices. To probe the limit, [two whole small packets](sequences.json) were propagated together with M for all 16 bit assignments. Reduced and full answers agreed within $2.3\times10^{-15}$. The all-zero example gave 0.01414983 on the second read. Undoing both pulses restored the initial vector within $1.1\times10^{-14}$ over all cases. With access to the outgoing fields, interposing a spin phase of $\pi$ in the example gave return probability 0.944202 and an unread copy gave 0.972101. The expressions are $(p_0-p_1)^2$ and $p_0^2+p_1^2$ for the final spin populations. Identical population readings do not justify removing amplitudes from a world with this return experiment.

## A readable spin can fail to influence the next event

[An alternative](link.py) has spin only on M. Write $S_i=I-C_i+C_i X_M$. Compare $H_0$, its full conjugation by $S_1 S_2$, and the sum of binary changes

$$H_0+\sum_i(S_i H_0 S_i-H_0).$$

On an isolated pair the two modifications coincide. All position projectors commute with the conjugation. For a definite initial contact status the change on entry is just a fixed spin operation. It cancels out of all spin-blind position histories, even with repeated projections. The four [Preiss et al. walks](../walks.md) including the calibration and gradient variants reproduced the archived positional predictions to $1.61\times10^{-13}$. The old measured discrepancies remain. In the separate probe a spin reading gave 0.062348, and a coherent superposition of contact and separation without the matching entry operation changed the position law by 0.334882 in total variation. Matching the input restored it.

Decode by applying both contact operations. In the $X=+1$ sector nothing changes. In the negative sector, a hop changing just one contact has its sign restored by decoding. A hop changing both receives two additive corrections of +2 to the original −1, giving +3. These are two carrier links to the triple and two crossing between neighbours. Full conjugation cancels on all four. Decoded even and odd flips for the sum were 0.00367718 and 0.000403371. Only the crossings produce the odd signal.

For initial spin zero let $z=\langle u_+|u_-\rangle$ for the two outgoing waves. The spin after $n$ identical fresh pulses has Bloch vector $(0,-\Im z^n,\Re z^n)$. The one-pulse even and odd records differ in trace distance by 0.005156. Yet the next spin-blind contact reading depends only on the conserved $X$ populations. There was **zero** contact difference without intervention. Rotating by $\pi/2$ about Z before an even challenge gave even-history minus odd-history difference −0.00186028 after 128 pulses. Reversing the rotation reversed its sign. Z dephasing before that rotation removed the effect. The [rotation costs an additional operation](loop.py). Starting with a fair mixed spin, this device cannot learn the bit by itself.
