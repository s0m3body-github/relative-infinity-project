# Can the isolated body still use what it acquired?

[Question and results](collection.md) · [Calibration track](collection-math.md) · [Program forecast](program-protocol.md) · [Interruption forecast](cut-protocol.md) · [Evidence](collection-runs.md)

## Specify the future

Let $r$ be the true calibrated rank. Start with the same nine moving pairs as in the direct readout. Prepare a different downstream apparatus. At a candidate time $t$ prevent any further station influence without replacing, measuring, rephasing or rounding the received pairs. After collection, supply any string $W^n$ followed by STOP, $0\le n\le3072$. Require the original launch bit $Y_r(n)$ to agree with the physical response at both registered late observations. Every supply for the same requested string is identical across gains. No access to the count, the station logs, the gain or a decoded rank enters the observer's evolution.

We ask for the infimum of common cut times that succeed for every allowed input and continuation. Earlier times may work for many of them. A uniform guarantee requires them all.

## A physical program with expensive preparation

The collector has 353 extra pairs of action 0.1, initial angle $-2^\circ$. Each incoming W carries a pair of population difference $w_j/2$ for every fabricated catalogue row $j$. Complete isolated crossings at relative speed one rotate the corresponding pair by $10w_j$ degrees, using the existing write interaction. The counter populations give

$$
c_j(n)=\tfrac14-0.1\cos(20nw_j-4)
$$

when the counter difference is subtracted from the prepared offset. The cosine here uses degrees. All 353 hypotheses advance on every W. The program has a large physical cost even though an external machine can perform the task in [18 bits of working state](cost-math.md).

A STOP brings 353 leftward probes at speed one. At relative speed $3/2$, the contact factor is $\alpha=2\pi/27$. Each probe starts at $\pi/2-\alpha(9+1/4)$. Its ten permanent inputs consist of its counter and the nine population differences $C_k$ in the collector. Reversing the order of the supplying pair reverses the sign of a difference. Provide that orientation at fabrication according to the Gray word of row $j$, with $\sigma_{jk}=1$ for zero and $-1$ for one. The final angle in radians is

$$
\phi_j=\pi/2-\alpha\left[9-\sum_{k=0}^8 \sigma_{jk}C_k+c_j(n)\right].
$$

All inputs to a probe multiply the same generator. The rotations commute. On the declared real preparations the reciprocal phase terms and forces vanish. The motion still determines whether each contact occurs. For a fully delivered word the square bracket becomes $2h_j+c_j(n)$ with $h_j$ the number of differing bits.

Use threshold $P_*=\cos^2(\alpha d_b)$ with $d_b=1/4-0.1\cos b$ at $b=10.41074^\circ$, the midpoint of the [earlier bracket](observer-writer-window.json). A probe of mass $8P_*/3$ meets its own initially stationary partner of the same mass at relative speed one. Its partner leaves at velocity $-1$ exactly when $\sin^2\phi_j>P_*$. Equivalently, the distance of the square bracket from $13.5\mathbb Z$ must be strictly below $d_b$.

* On a matching row the test reduces to the original angular comparison. The [integer audit](retention.py) finds every angular distance more than $0.001^\circ$ from $b$ on this finite catalogue, beyond the uncertainty of the original bracket. The smallest measured angular margin is about $0.00124445^\circ$.
* For $h_j=1,\ldots,9$, the intervals $2h_j+[0.15,0.35]$ stay at least 0.65 from $13.5\mathbb Z$. The periodic response cannot activate a mismatched row in a completed word.

Thus there is at most one moving partner on the completed input. It carries a first-mode tag of action $9/2$ and writes a quarter-turn at unit relative speed into one common target. If several partners fire on an interrupted input, the same rotations add and the output tests parity. No software chooses which partner moves.

## Why an earlier cut fails

It would be insufficient to check the ideal formula only at the end of the last turn. A partial input can activate multiple rows or a different row. Use rank 352 at its lowest allowed sample as a single adverse trajectory. It receives every turn and has the latest possible final centre.

During turn $j$ the current word changes continuously from the Gray word of $j-1$ to that of $j$. With $f$ the [completed fraction](collection-math.md) of this signed turn, put $D=1-\cos(\pi f)$. For any row $i$ the bracket follows

$$
2h_i^{\rm old}+c_i(n)+s_iD,\qquad 0\le D\le2 .
$$

Here $s_i=1$ if the row agrees with the previous bit in this lane, otherwise $-1$. The distance to the nearest multiple of 13.5 is 1-Lipschitz in $D$. This lets one wrong continuation exclude a **whole interval** of cuts.

The [coverage calculation](cut.py) uses a small set of possible stops to find witnesses. For each tested midpoint it checks every row and compares launch parity to the earlier terminal bit. If wrong, it extends the interval by at most the smallest threshold distance minus a guard. Angles are reduced by integer arithmetic to the first quadrant. Adjacent Taylor sums enclose cosine. The scaled offsets and cutoff are each within two ticks of their lower value on a $10^{12}$ scale. A 10,000-tick guard leaves at least 9,996 ticks after these errors. The review checks coverage without gaps. The [3,102 closed intervals](observer-cut.json) cover every turn, all intervening quiet states and the last turn through $D=1.99$. There were no uncovered intervals in this range. A witness need only give one allowed question per interval. It does not assert that every question fails there.

## The remaining hundredth

For the last turn let $e=2-D$. If $0\le e\le0.01$, every other row still misses by the mismatch bound. Row 352 now uses $c_{352}(n)+e$. A correct negative stays negative. The limiting required positive is **stop 2,478**, with

$$
d_* = d_b-\max_{n:\,Y_{352}(n)=1} c_{352}(n)
\in [0.000014680276,\ 0.000014680280].
$$

For $e\ge d_*$ the correct partner cannot launch on that query. A passage or critical orbit has partner speed at most 1/2. Even by the driver's first encounter it cannot reach the target 54 units away. The zero target population allows the driver to pass. Motion of a delayed tag after this encounter cannot supply a second driver.

For $e$ below the lower endpoint less $10^{-8}$, every needed positive has a finite time margin. For earlier witnesses the guard gives a distance of at least $9.996\times10^{-9}$ in the same angular units. Near the cutoff the absolute derivative of $\cos^2(\alpha x)$ exceeds 0.016, and between zero and half a period the function decreases. Hence all these separated cases have $|P/P_*-1|>10^{-10}$. By the [outward delay bound](observer-readiness.json) the comparison takes less than 16.424. The complete word has an even larger margin.

The STOP contact centre is local time zero and position zero. The partners are at $-10$, comparison entry is at 9 and the target is at $-64$. A launched partner finishes its target contact at $64+d/2$, before 80 even under the looser 32-unit delay budget. For a non-launching separated partner the displacement is at most $d/2$ in magnitude plus one. It cannot reach the target. A separate driver of mass $4/3$ meets the equal-mass target at 99. A high population launches it at $-1$, a low one leaves it at rest. Both encounters end by 101. The [direct checks](observer-program.json) read again at 115 and 130.

For the adverse rank let $u$ be time since the centre $c_*$. The loss is $1-\cos(\pi[1-f(u)])$. The [integer time check](readiness.py) uses
$$
\pi[1-f(u)]=\tfrac12(a-\sin a),\qquad a=\pi(2-u)/2.
$$
At $u=1.743308$ the loss is greater than the upper endpoint of $d_*$. At $u=1.743338$ it is below the lower endpoint less $10^{-8}$. Add the enclosed centre. Combining the exclusions with a guaranteed on-time response gives

$$
11293.89465<T_{\rm possess}^{\rm program}<11293.89469 .
$$

The [direct challenge](observer-cut.json) at about 11293.89436 gave zero target velocity. At about 11293.89495 it gave $-1$. The interval proof keeps the possible extra wait for a nearly critical orbit. A threshold equality alone would give an invalid completion time.

## Interpretation

The cut operation can remove a coupling with zero instantaneous interaction energy here because the receiving generator vanishes. It still changes the future dynamics and presupposes a controlled isolation operation. Without an intervention the apparatus reaches the same sufficient regime by free separation. No claim about the minimum over other physical observers, lower bounds on energy per bit or autonomous supply of fresh queries follows. The full identity and program are alternative downstream experiments. Their acquisition histories agree on the nine received pairs. They cannot both consume the same pair by a complete swap.
