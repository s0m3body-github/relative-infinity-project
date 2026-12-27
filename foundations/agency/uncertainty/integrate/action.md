# A receiver that can shut off an unreliable channel

[Overview](README.md) · [Local meters](meter.py) · [Motion and logic](receiver.py) · [Delayed requests](feedback.py) · [Runs](runs.md)

## From a local pointer to an output collision

Each station holds its returned logical spin, last emission and earlier emissions. For each of $ZY,XX$ on the pair, a blank meter undergoes a Hadamard, the two controlled letters, then a Hadamard. Read the meter in Z. Multiply the second sign by its earlier letters using local pointer toggles. [Both meter orders](meter.json) give the simultaneous projectors on all input columns. A short measurement preserves the opportunity for the second check. Resolving both individual short letters instead erases the complementary correlation.

One flight lasts 12 model units (12 ring periods, 156 meetings). Place the four sets of pointers at sites 1 through 4 on a separate readout track starting from receiver 0. Supply the delivery and station clocks. Reserve 40 ticks for local meters. Flights start 64 ticks apart, using distinct racks. At times 52, 116, 180 and 244 two shuttles traverse $0,1,2,3,4,3,2,1,0$. Negative pointers toggle the travelling bit on the outward path only. A presence signal has to arrive within 16 ticks. Slots have isolated paths so a late reply cannot affect the next one. This assumes calibrated access to the stored outputs at the four stations. The conversion from ring outputs to parked racks and their synchronization are supplied apparatus features.

Let $x,y$ be the received positive flags for $P,Q$. Initialize $a=b=1$. At each slot the controls toggle two fresh blank cells to

$$
a'=ax,\qquad b'=bxy\oplus b(1-x)a .
$$

On a missing slot both blanks stay zero. The first flag means all short results are positive. The second permits at most one negative and requires every positive to have passed the long check. The output $a\oplus b\oplus ab$ selects the 310-bit source. Two live bits suffice. The numbers of distinct remaining Boolean response tables at successive common depths are $1,3,4,4,2$. Hence any exact deterministic one-pass implementation of this decision with that input alphabet needs at least four live states at the middle depths. This bound allows the slot number free. It excludes retrieving discarded inputs. One bit suffices for the short decision alone.

The flag controls a barrier of height $2/3$ or zero, with profile $\cos^2(\pi r/2)$ for $|r|<1$. A unit mass with speed 1 reaches the stationary unit target's contact at time 268. Relative kinetic energy $1/4$ is on opposite sides of the two heights. The particles exchange speeds on reflection. The target moves for reuse and stays still for renewal. [Trajectories](receiver.json) use equal and opposite forces, three step limits and the earlier [independent crossing time](../../../../synthesis/consolidation/world/relational/observer/barrier.py). Across speeds 0.8, 1, 1.5 and 1.8, errors in separation time, energy, momentum and target velocity were below $4.5\times10^{-13}$. At 1.8 even the raised barrier fails.

All 256 possible station sign configurations for a flight were checked for delivery. Only the two products reach the memory. The physical response on all 256 four-flight product words agrees with the separate exact likelihood calculation. The mathematical scorer sees the source distributions. The circuit has no contact with the scorer, launch label or sign log. This is a composition of quantum instruments, timed reversible gates and a simulated collision. The gates, clocks and signals do not yet have a common conservative Hamiltonian.

## Delay as a resource

Store all four short flags. After the fourth slot, all positives select reuse directly. Four mutually exclusive controls arm a further test only for exactly three positives. Visit the racks in fixed order. While armed, request $Q$ only on a positive rack. Stop on the first failure. The [late circuit](feedback.py) sends an outward trigger, starts local measurement upon receipt, then sends a shuttle 40 ticks behind the trigger. In slot $j=0,\ldots,3$ the trigger starts at $268+64j$. Each reply must return in strictly less than 64 ticks. The output is available after the four slots at tick 524, plus any final transport and collision. The same striker map scores the latch.

The two measurements commute even locally. Their joint signs can therefore be sampled in advance to verify the controller by conditioning on each common eigenstate. Only the enabled contact reads the parked long sign. Under reuse this costs 0.304135 long products on average and under renewal 0.437500. The equal-prior cost is **0.370817**, against four immediate products. Destructive individual short readout followed by using fair long signs scores 0.888812. Falling back to short alone gives 0.895857.

A hop takes $h$ ticks. The short deadline is $8h\le16$, the long deadline $40+8h<64$. We incorrectly predicted that $h=2$ would already lose a long reply. [The first experiment](policy-first.json) contradicted that. At two ticks the reply arrives in 56. Setting only the long hop to three loses the additional evidence and recovers the short-only decision. Setting both to three leaves the target stationary on every word. [All corrected routes](feedback.json) preserve the earlier two-tick disagreement as a control.

For independent extra flips of the long product with probability $t\in[0,1/2]$, put $S=1+a$, $H_t=S+2c(1-2t)$, $M_t=2S-H_t$. The change in success from enabling the frozen controller is
$$
g(t)=(H_t^3 L-1)/64 .
$$
Only the three double positives and one short negative can change its answer. Under renewal their total probability is $1/32$. At 1% depolarization $M_t>1$ and $H_t^2 M_t L\le(32/27)S^3 L<1$. Even two short negatives cannot be rescued since $H_t^2L^2<1$. Thus the optimum falls back to short exactly where $g(t)$ ceases to be positive, near **23.7348%**. The [original exact bracket](policy-first.json) uses 60 bisections. This extra sign error differs from per-qubit depolarization. Independent flips of the six live memory cells between flights at 2% reduce immediate success to 0.891539. The unprotected short comparison above uses perfect memory.

## A one-bit calibration policy

Supply an independent, persistent hardware mode with equal prior. In good mode $t=0$, in bad mode $t=1/2$. Present $k$ known positive long products in separate earlier slots, one per 64 ticks. Each returned positive ANDs into a fresh copy of the previous ready bit. A failure closes the extra input. No source label is involved. A perfect run occurs with probability 1 or $2^{-k}$ in the two modes. On that run the gain has the sign of $g(0)+2^{-k}g(1/2)$, positive even at $k=0$. Otherwise short alone is optimal. The [exact comparison](policy-first.json) sums the best action conditional on every calibration outcome and flight word. The one live flag attains it.

| Controls | Trained | Mode redrawn | Mode reversed | Mean long requests on unknown flights |
|---:|---:|---:|---:|---:|
| 0 | 89.68321% | 89.68321% | 89.68321% | 0.35485 |
| 1 | 89.85933% | 89.65883% | 89.45834% | 0.27013 |
| 4 | 90.01342% | 89.63750% | 89.26157% | 0.19600 |
| 8 | 90.03406% | 89.63464% | 89.23521% | 0.18607 |

Perfect information about the mode gives 90.03544%. Always closing gives 89.58568%. After independent redraw, calibration cannot improve on always opening. If the hardware reverses after calibration the trained rule actively hurts. The ability to veto evidence helps only with an appropriate connection between past and future.

## Physical budget and remaining assumptions

Charge four source preparations, each with 312 effective addresses and four logical spins, plus the underlying code and blanks. For immediate readout each rack needs eight pair meters and access to 82 earlier factors with local controls, two product returns, presence rails and clocks. The two-bit design uses eight fresh update cells per four flights. Eight old decision cells remain after the last update, including the initial pair. The moving flag also needs a blank. The deferred design stores four short flags and needs up to four racks with their complementary bases intact, four reserved return slots and a separate receiver for the enable history. Calibration adds $k$ prepared reference products, slots and update blanks. Old signs and controls remain in the world. The incoming striker supplies kinetic energy $1/2$ and momentum 1. Neither erasure, reset, preparation energy, gate power nor autonomous repair has been demonstrated. These are costs and limitations of each design, separate from the live logical memory bound.
