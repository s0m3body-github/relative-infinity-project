# Can a receiver tell when the answers were settled?

[Stored-order proof](README.md) · [Test plan](records-plan.md) · [Three executions](records.py) · [Exact records](jointrecords.json) · [Joint scores](../../agency/shared/math.md)

**A receiver can detect a particular kind of reuse without establishing when the first answer was settled.** This is a finite model of recorded events. There is no assumption that a laboratory can copy an unknown quantum state or switch the time order of spacelike events.

## What exists in each model?

Hold the settings $t=(x,y,z,w)$ fixed. Call the [four-station cluster distribution](cluster.py) $P_t$. A receiver eventually collects four local bits with station labels. The recorder has no access to the simulator's sampling order, random stream, prospective outputs or private state.

| Mechanism | Before the event | Update rule | Complete-state openness of this word |
|---|---|---|---|
| Stored answers with an order | A private response program independent of schedule and settings | Call stations irrevocably in order, giving each its setting and earlier transcript | Zero once program, schedule and inputs are fixed |
| Fresh draws with an order | Prepared law, no tickets fixing outcomes | Draw each bit from the next conditional distribution given the transcript and available settings | $G(P_t)$ at the start |
| One fresh joint event | Prepared law, no tickets or internal order | Draw one word from $P_t$, deliver each component to its site | $G(P_t)$ at the start |

The score $G(K)=2(1-\sum_y K(y)^2)$ compares two independent realizations from one complete prior state. The fresh rows postulate unresolved draws. A deterministic program enumerating their probabilities cannot establish that postulate. Only the first two rows assign a physical order to the answers. None requires a preferred order for the entire universe.

All three produce the same **whole** word distribution for the 16 settings, 24 schedules and two visibility levels. For the fresh sequential row, fill the settings still absent with zeros to compute each marginal. The [calculation](records.py) checks that the two child masses sum to the actual prefix weight, divides only along positive branches and checks the full distribution against the target. For the stored row it sums the [same programs and weights](cluster.py) as in the order proof. All comparisons use rational coefficients of $1,\sqrt2$. Agreement extends by induction over independently renewed trials when future inputs depend only on previous public records.

## A discrepancy the ideal experiment hides

At setting 0000, let $U=(-1)^{a+b}$ and $V=(-1)^{c+d}$. Write $v$ for visibility and $r=v/\sqrt2$. Each word has probability

$$
P_t(a,b,c,d)=\frac{1+rU+vV+rUV}{16}.
$$

Thus $\mathbb EU=r$, $\mathbb EV=v$, $\mathbb E(UV)=r$. Within each pair, the first bit is fair and the other reports its parity given that first bit. Summing ordinary conditional binary variance scores along the chain ABCD instead of CDAB changes the total by

$$
\frac{r^2(1-v)^2}{(1-r^2)(1-v^2)}(v^2-r^2)
$$

for $0<v<1$ by the [pair identity](../../agency/shared/math.md). At $v=1$ the second parity is constant and the difference is zero. At $v=4/5$ the totals are $1284/425$ and $676/225$, differing by $64/3825$. The ideal law hides the problem at **all** settings. At 80% visibility the ordinary sum varies with order at 0000, 0011, 0100, 0111, 1000 and 1100.

The joint score gives $2[1-(1+2v^2)/16]$ at 0000 in either order. The squared-branch calculation matched the direct joint value throughout. This is a requirement on an accounting convention for the same word. It does not identify a physical cause of the noise.

## Which change can reach a receiver?

Install a latch that keeps the program for one more trial with probability $h$, independently of every other variable. Otherwise renew it independently. Keep the settings unchanged. Start with BACD. Either repeat BACD or request ACDB on the next trial. The comparator stores the first four-bit word, waits for the second, and reports a mismatch. Order control, delivery of the records, and preservation of the hidden program are additional physical capabilities. Latency and energy are unpriced.

For the uniformly distributed losing input in the [attaining construction](README.md), put $\lambda_v=\max(0,\sqrt2v-(1+v)/2)$. A retained program always agrees on repetition. On switching, only a repaired program with the actual losing input disagrees, with probability $\lambda_v/4$. Renewal gives independent words with mismatch probability $G(P_t)/2$. Therefore

$$
P_{\rm repeat}=(1-h)G(P_t)/2,\qquad
P_{\rm switch}=P_{\rm repeat}+h\lambda_v/4.
$$

These equations describe that implementation. A different coupling of successive preparations can change them.

| Setting 0000 | Retention | Repeat mismatch | Switch mismatch |
|---|---:|---:|---:|
| Ideal | 0 | $13/16$ | $13/16$ |
| Ideal | 1/2 | $13/32$ | $9/32+\sqrt2/8$ |
| Ideal | 1 | 0 | $(\sqrt2-1)/4$ |
| 80% visibility | 0 | $343/400$ | $343/400$ |
| 80% visibility | 1/2 | $343/800$ | $253/800+\sqrt2/10$ |
| 80% visibility | 1 | 0 | $\sqrt2/5-9/40$ |

The receiver compares physical trials in one history. The [minimum disagreement](README.md) compares hypothetical executions at the same program. The [forced signal](../../../repo/publication/diligence/papers/bancal.md) changes a distant setting under a different restriction on the late stations. It vanishes at 80% visibility even though this latch contrast can be positive.

### Why reuse cannot date the first decision

Consider a competing world that first draws a program **during** the first event, then uses the very same latch. Its joint law of both words is identical. Equivalently, if $J(x,y)$ is the retained pair distribution, a fresh first word $x$ followed by a draw from $J(x,y)/P_t(x)$ on retention reproduces $J$. Zero-mass histories need no conditional draw. The comparison checks all ordered word pairs in both schedules. There is no independent experimental confirmation in this refactorization. It is an explicit existence proof.

Two further controls test the access assumptions.

* **Change the repeat coupling.** For the second BACD execution complement both entries of A and B and the second entry of D. The operation flips the common coin of the local tables and permutes equally weighted quiet tables. Every parity constraint is preserved. B answers first and must change. The full second marginal stays $P_t$ while mismatch is now certain. Mixtures with exact repetition span the whole interval from zero to one.
* **Export a pre-event record.** Physically copy B's two prospective first answers before any settings arrive. After the trial compare the cell indexed by $y$ with B's delivered answer. With B first this succeeds surely. An independent donor with the same two-cell distribution agrees half the time. This distinguishes the stated preparations given a new wire. A model could store just B's two entries and still leave later choices open.

## What the comparison assumes about time

[Gisin](https://arxiv.org/pdf/1002.1390) compares deterministic results required to agree between frames, with the first output independent of a later input. [Laudisa’s critique](https://arxiv.org/pdf/1307.3179#page=12) questions what imposing that particular structure tells us about concrete alternative theories. Here prefix access is part of an explicit simulator contract. A stored random number evaluated against a joint distribution after **all** settings arrive evades that contract. A schedule need not even correspond to an inertial frame. The three rows are constructions, not an exhaustive taxonomy.

[Dürr and colleagues](https://arxiv.org/pdf/1307.1714) discuss deriving a privileged foliation from the wave function. [Tumulka](https://arxiv.org/pdf/quant-ph/0406094) gives a relativistic flash model for a restricted noninteracting system. Neither dynamics is implemented here. These records alone force neither a unique present nor fresh physical alternatives.

For [Hajduch’s hypothesis](../../agency/aspect/README.md), a fully predetermined world fails the proposed openness requirement even with a preferred present. A fresh process in either of the other rows can satisfy the openness requirement. Neither row supplies a subject, a capacity to use the alternative or a test of experience.
