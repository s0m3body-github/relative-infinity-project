# How to tell which part remembers

[Overview](README.md) · [Registered crossover](protocol.md) · [Late-choice registration](late-plan.md) · [Fixed results](cross.json) · [Late results](late.json)

A pass can be caused by an arriving system or by the detector's own state. The [previous reliability control](../routes/stability.md) gave a precise example of persistent and renewed modes with the same one-contact response. We now keep persistence and vary its **location**. All numerical rates in this study are hypothetical. The eleven published spin fidelities in the previous study lack the matched crossover histories needed here.

## Two sources, two instruments

In each independent block label the receivers left and right. Read them both once. For the second reading send the two inputs to the opposite receivers. Keep the four records $(i,j,k,l)$ in **receiver order**. Under S each source carries its own mode and the receivers read faithfully. Under D each receiver carries its own mode and can ignore its inputs. These alternatives have equal prior weight, independent units, and the same two-reading law $J$ on whichever side has a memory. With no exchange, both probabilities are $J_{ik}J_{jl}$. With exchange the likelihoods become

$$
P_S=J_{il}J_{jk},\qquad P_D=J_{ik}J_{jl}.
$$

With perfect-mode weight $w=2v-1$ and half-pass otherwise, a stored mode is kept with probability $r$ between visits. Each reading is reversed independently with probability $e$. Its mean is $p=e+(1-2e)v$. The covariance is $c=r(1-2e)^2(v-1/2)(1-v)$, since the noiseless conditional means have variance $(v-1/2)(1-v)$. Thus $J_{11}=p^2+c$, $J_{00}=(1-p)^2+c$ and $J_{01}=J_{10}=p(1-p)-c$.

**Local computation.** Add $(i-j)(l-k)$ to a signed counter. If either pair agrees both probabilities coincide. Otherwise the likelihood ratio is $a/b$ or $b/a$ according to the sign, where $a=2J_{00}J_{11}$ and $b=2J_{01}J_{10}$. Under S the step probabilities are $a,b,1-a-b$ for $+1,-1,0$. Their signed difference is twice the covariance. Under D the signs exchange. Choose S for a positive total and D for a negative total, with an independent fair tie. This minimizes both the average and the larger of the two error probabilities. Each block contributes even when its score is zero. At $v=0.64$ with no faults and full retention the two nonzero probabilities are 0.1656 and 0.0648. One chosen reading per round gives the same single-block total variation here as all four, but loses the ability to identify ties within the block. The repeated test uses the full counter.

### Exact deadlines

Let $t_n$ be the probability of a zero total after $n$ blocks under S, $c_0=1-a-b$, and $R_n$ the risk. The mass at score one is $a/b$ times the mass at minus one, by interchanging the signs. The contributions at these adjacent scores cancel in the change in risk. The zero mass gives
$$
R_0=1/2,\qquad R_{n+1}=R_n-(a-b)t_n/2.
$$
For $b=0$ the same formula follows directly. Sum the central coefficients of $(az+c_0+b/z)^n$ by the number of opposite-step pairs. Their ordinary generating function is $[(1-c_0 x)^2-4abx^2]^{-1/2}$. Differentiate and compare powers to get
$$
(n+1)t_{n+1}=(2n+1)c_0t_n-n(c_0^2-4ab)t_{n-1},\qquad t_0=1,\quad t_1=c_0.
$$
[Integer arithmetic](cross.py) clears the probability denominator at each step. [Independent enumeration](cross_study.py) builds $J$ by summing latent preparations, checks all raw likelihoods and all retained subsets, and propagates the walk directly through 32 blocks.

| $v=0.64$ | $r=1$ | $r=3/4$ | $r=1/2$ |
|---|---:|---:|---:|
| Perfect read | 117 | 206 | 460 |
| Each read reversed with probability 1/16 | 204 | 362 | 811 |

At the first boundary the risk falls from 0.01002415 to 0.00975803. Four readings cost one block, and these deadlines require new independent modes every block. Renewal between the two visits, sharing the same mode across the entire bank, and randomizing the readout can each destroy the distinction. An instrument with an advance table distributed like S can also match its **entire** fixed-swap law. [Keeping the same hardware](cycles.md) changes the answer again.

## Choose the second route privately

Two packets leave sites $-2,+2$, reach the central switch after two steps and reach receivers at the two sites after four. Reflection sends each back to its original site. Transmission exchanges them. The first pair always reflects. A new setting at the second meeting selects between reflection and transmission. The [flight calculation](late.py) follows four unit hops per pair, stores the returned bits in receiver order and compares them with the switch record afterwards. It models the two receiver tables, the two packet flights and the switch. Trusted storage, return of the switch record, and joint scoring are supplied. A separate path carrying the setting can reach the receivers in the last two steps. The side-path control lets each use that bit to choose between two stored answers.

Call a block informative if the first two bits differ and the second two differ. A win means the two pairs match **under the actual routing**. This criterion applies to both straight and crossed blocks. In the source model the yield $d=a+b$ and conditional win chance $y=a/d$ are independent of the setting. At the example preparation they are $144/625$ and $23/32$.

Grant a rival all previous records, adaptation, common causes and joint instructions. Require that conditional on these resources, including everything fixing its four replies, the probability of each setting is at most $x$. Allow any reply pattern. It can supply an uninformative record or guess one setting, since the same informative record wins under just one. Thus the conditional win probability on informative blocks is bounded by $x$ even after previous settings are disclosed. This needs the bound given **joint** information and an intact flag for every trial. A loss selected using the current setting or leakage of that setting can invalidate it.

Use the first $k$ informative records. Stop unsuccessfully if the limit on all blocks is reached first. Adaptive rejection of opportunities cannot raise the false-positive probability above the upper binomial tail with parameter $x$. To see this, complete any missing trials after the cap with auxiliary fair guesses for an upper bound and apply backward induction to the increasing win event. Equivalently, on each raw block abstaining uses up time without reducing the outstanding requirement. The [finite games](late_study.py) maximize over both guessed values and abstention.

For a rule requiring at least $h$ wins choose the first $k$ allowing a false positive of at most 1% and conditional miss $b_0$ of at most 0.5%. The [integer check](late.py) first allows a randomized tie at size 1%. Its best power is monotone in $k$ because one can ignore the last observation. The boundary and preceding failure certified in integers bound all earlier nonrandomized rules. Check each successive strict threshold until one works. For independent source blocks the total miss probability at cap $N$ is
$$
b_0+(1-b_0)P[\mathrm{Binomial}(N,d)<k].
$$

| Maximum conditional guess $x$ | Required informative blocks $k$ | Accept at $h$ | First cap with at most 1% miss | False positive bound | Miss |
|---|---:|---:|---:|---:|---:|
| 1/2 | 116 | 71 | 616 | 0.009940 | 0.009776 |
| 9/16 | 226 | 145 | 1,134 | 0.009477 | 0.009901 |

These are sufficient designs at 0.64 for the stated split of the error allowance. Other sequential rules could cost less. The independent alternative governs the miss rate. An instrument suppressing every informative record can prevent a detection. A lost switch record scores zero and a reversed one reverses the signed score. No positive result identifies the physical route uniquely.

## How much prior correlation buys a perfect statistical replay?

The setting $Z$ is fair. Given the four bits $R$, its posterior remains fair on ties and otherwise has probabilities $y,1-y$. Hence
$$
I(Z;R)=d[1-H_2(y)]=0.0329130000165\ \text{bits per block}
$$
at full retention, 0.64 and zero damage. This is information about the setting in the full record, averaged over repeated preparations. It is not a storage size.

Let an isolated replay have prior instructions $L$ including all private coins. It can use the earlier settings. To imitate the independent source law over $n$ blocks, apply the chain rule, since $R_i$ is a function of $L,Z_{<i}$,
$$
I(Z^n;L)=\sum_i I(Z_i;L\mid Z_{<i})
\ \ge\ \sum_i I(Z_i;R_i\mid Z_{<i})=nd[1-H_2(y)].
$$
Equality is possible. Jointly prepare the entire reply tape and setting tape with the target distribution, then emit the prewritten replies without reading the current setting. This uses four stored output bits per block in the direct construction. It has worst conditional guess $y$, so the pointwise condition also becomes sharp. The [checks](late.json) verify the joint law by enumerating every reply and setting. If a separate path transmits the current choice the prior-information lower bound no longer applies. This differs from pricing just [one threshold event](../delft.md).
