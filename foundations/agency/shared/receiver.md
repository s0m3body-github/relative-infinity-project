# Can a controller find the connection it can do without?

[One-page law](law.md) · [Test plan](probe-plan.md) · [Gate census](jointarms.json) · [Controller](probe.py) · [Evidence](jointprobe.json)

A source emits $B$. Each arm copies it. A chosen mask $e$ inverts selected copies before they reach a common Boolean receiver. With delivered word $Z=B\mathbf1\oplus e$ the memory update is

$$
M'=M\oplus u\oplus f(Z).
$$

Call an arm a contributor if there exists a delivered word for which changing just that arm changes $f$. This asks what can matter under the full intervention menu. Removing an arm may be safe for a narrower menu. There is no assumption that a contributing wire experiences anything.

## Why ordinary observation can miss every difference

On four arms require only $f(0000)=0$ and $f(1111)=1$. All $2^{14}$ programs reduce to the same register on clean inputs. Even matching histories one emitted bit at a time works, whether the source is fresh or sealed, with a working or muted display and with writes enabled or held. By induction the result survives every adaptive command sequence at those ports.

Give the diagnostic observer a source reference and both register states. It can recover the sampled entry of $f$. With at most $k$ inversions per round the reachable words have weight at most $k$ or at least $4-k$. Both source values must be possible for this menu. No retries are free.

| Allowed inversions | Distinct response tables on reachable words | Among monotone receivers |
|---|---:|---:|
| 0 | 1 | 1 |
| At most 1 | 256 | 35 |
| At most 2 | 16,384 | 166 |

For instance the majorities of ABC and BCD agree under every single inversion. They disagree when A and B alone invert. Of 256 single-edit classes only 81 fix the contributing set. One class allows five different sets even after imposing monotonicity.

**Sharp worst-case radius.** For $n\ge2$ copies, $\lfloor n/2\rfloor$ simultaneous changes suffice to reach every input from one of the clean words. Put $r=\lfloor n/2\rfloor$. For a lower bound take majorities of two different sets of $2r-1$ arms. With fewer than $r$ inversions both always return $B$, including after any earlier history. Inverting exactly $r$ arms contained in one set but not wholly in the other separates them. Thus even learning which arms contribute in the worst case requires that radius. The upper statement concerns reachable inputs, with no bound on a random wait for the desired source bit. The next family avoids that wait.

## A controller that uses its discovery

Fix $n=2r$. One unknown arm $i$ is omitted at the majority gate. Nothing else can fail in the basic test. With fewer than $r$ changes the output is always $B$. With more it is $1-B$. **Only at exactly $r$ changes can the missing connection matter.** The incoming word is then tied. Omitting one bit makes the opposite value win, so

$$
f(Z)=1\oplus B\oplus e_i.
$$

Command zero during diagnosis. A reference copy of $B$ arrives at the receiver alongside the register change. It computes $1\oplus B\oplus M\oplus M'=e_i$ with no view of $i$. The problem now reduces to [separating a finite set with binary questions](https://www.sciencedirect.com/science/article/pii/S0021980066800248).

Let $d=\lceil\log_2 n\rceil$. Label the arms in pairs with the $d$-bit integer $j=0,\ldots,r-1$ and its bitwise complement. Each column has exactly $r$ ones. Test columns low bit first. For $k<d$, reduction modulo $2^k$ covers every pattern because the lower $r$ and upper $r$ labels meet or overlap. At $d$ all labels are distinct. Under uniform installation the optimal identification probability after $k$ queries is $\min(2^k,n)/n$. A deterministic adaptive binary tree has at most $2^k$ leaves. Conditioning on any independent source word and controller coins gives the same upper bound. The supplied nonadaptive masks attain it.

**The test of use.** Reveal a balanced mask $e$ and desired clean command $u$ only after diagnosis. The receiver chooses $u'=u\oplus1\oplus e_i$ from its stored label before a new emission. Its actual next state equals $M\oplus u\oplus B$ for either emission. Every pair of omitted arms is separated by some balanced mask. Consequently at least $n$ distinguishable controller states are necessary for the full future challenge menu. If the ordinary register is also available, it can have the same final value for every omission with fair emissions. It cannot remove this worst-case requirement.

| Arms | Diagnostic rounds | Balanced masks never tested, excluding complements | All correction paths | Paths on those unused masks |
|---:|---:|---:|---:|---:|
| 2 | 1 | 0 | 64 | 0 |
| 4 | 2 | 2 | 768 | 256 |
| 6 | 3 | 14 | 7,680 | 5,376 |
| 8 | 3 | 64 | 35,840 | 32,768 |
| 10 | 4 | 244 | 322,560 | 312,320 |
| 12 | 4 | 916 | 1,419,264 | 1,406,976 |

Every omission, initial bit, diagnostic word, final mask, command and emission is included. Each path is evaluated once conditional on the emissions. This couples the open and sealed sources exactly. All 1,786,176 paths succeeded, including 1,757,696 on unused masks. This is exhaustive verification of a supplied design. These are neither independent experimental trials nor evidence that a learner discovered the design.

## Adverse controls

* **Cut the reference and every arm tap.** With independent fair emissions each new register value is fair given the entire history, command, mask and omission. Every diagnostic transcript has the same law for every omission, even adaptively. Identification stays at $1/n$. At a biased source the exclusion need not hold. A single delivered arm plus its known mask would also recover the reference.
* **Reuse a bit.** Send one bit first through a clean round and then through a masked round. The clean register difference supplies the missing reference. The second difference identifies membership. All diagnostic words yielded the same labels as the separate-wire design. The repeated source needs physical storage or an equivalent delay. It changes the ordinary temporal statistics.
* **Corrupt a learned response.** With four arms allow at most one wrong membership response and reliable physical updates. Four questions give only 16 possible transcripts. For each of four omissions the truthful transcript and four distinct first divergences are possible, even with adaptive questions, so at least 20 are required. Five suffice. Ask AB twice, AC twice and AD once. The four response strings have pairwise distance at least three. Nearest-string decoding corrected all 1,536 combinations of omission, starting memory, source word and zero or one error.

## What was supplied

Each diagnostic round needs $r$ inverters and two propagation ticks, plus the charged reference or an additional two-tick clean round in the repeated-bit variant. The challenge itself takes another two ticks and $r$ inversions. The ideal controller needs the input and output of the physical register transition, a $d$-bit diagnostic record in the basic design, fixed schedule and progress state, a decoder and a channel for the later mask. Fault correction here uses five response bits. Probe selection and comparison occur at the ideal node boundaries. Remote distribution of the mask, synchronization, circuit fanout, heating, erasure and survival costs are unsolved. No unlimited-speed physical controller was demonstrated.

The experiment resolves which interventions distinguish control connections. It leaves open how to define a continuing individual when several controllers use the same event. See also the [return-path controls](../boundaries/README.md).
