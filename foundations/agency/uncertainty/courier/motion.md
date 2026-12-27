# What if the observer is just another passing body?

[Overview](README.md) · [First prediction](ballistic-plan.md) · [Unbounded speed extension](speed-plan.md) · [Evidence and failures](runs.md)

Remove the auxiliary controls and their schedule entirely. Add a fifth point body with one spin to the original [four paths](access.md). Every crossing uses the same symmetric gate on the two physical spins. Prepare the new spin in the maximally mixed state or in either eigenstate of X, Y or Z. Retain the original X sign on body 0 and three mixed spectators. Read the indicated local spins on fresh preparations. No collisions are switched on or off based on the input. Dynamics and recording are autonomous. Preparation, timing of inspection and interpretation of the record are still supplied.

## Transport or copying?

For launch sign $h=\pm 1$ and initial meter polarity $s$ along $M$, the initial density matrix is $(I+hX_0)(I+sM_4)/32$. Set $s=0$ for an unpolarized meter. Only the propagated $X_0$ and $X_0M_4$ terms are odd in $h$. A subset can recover the sign precisely if it contains the full support of at least one present odd term. Otherwise both reduced states are identical. A retained term is a calibrated product with definite sign. Two products can occupy the same bodies and still encode different correlations.

An unpolarized fifth body cannot produce two simultaneous perfect local readings. For each fixed input its joint density has rank 16. Two separate pure outputs would confine the state to a subspace of dimension eight. Unitary motion preserves rank. A pure fifth spin supplies the missing capacity.

We asked for an early sign on 4 at laps 1–10 and the signed X return on 0 at 12. A stronger condition adds the signed X on 1 at 11. Separately, a copy requires the signed home X and a calibrated reading on 4 **both at 12**. The last test adds the signed X on 1 at 11 to that copy condition. It does not require the early reading.

## Initial search and intervention

The [initial 41 speeds](ballistic.json) from −20 to 20 give 525 open launch cells. In 21 cell and preparation combinations the body acquired an early reading with the correct later return. None gave the stronger return or a simultaneous copy. At speed 4 with a mixed fifth spin the successful start interval is $(75/112,19/28)$, of width $1/112$. It gives X at lap 6. These are selected routes. With a uniform unrecorded launch position and one fixed time, polarity and axis, the best early guessing probability across this range was $31/56$ with a mixed spin or $107/168$ with a pure one. This calculation maximizes the absolute signed bias integrated over position, without requiring the home return.

In the [independent matrix calculation](replace.json) a local unread copy in the successful basis leaves all 21 later signs intact. Replace the fifth spin by a fresh mixed spin at the earliest read and isolate the outgoing one. Fifteen home results become fair. Six stay perfect. Each survivor has an additional product readable on the original bodies alone.

| Speed | Launch example | Meter | Lap | Additional signed product on 0–3 |
|---:|---:|---|---:|---|
| −5 | 15/56 | ±Y | 2 | −ZYXI |
| 1 | 33/56 | ±X | 6 | +XIZZ |
| 8 | 125/224 | ±Y | 5 | −IXXX |

The [full records](copies.json) retain the intermediate correlations. An isolated reference initially entangled with the input returns perfectly in 19 of 21 unperturbed cases. After an unread copy it returns with overlap 1/2 in all 21. After replacement the overlap is 1/4 in 15 cases and 1/2 in six. Restoring one classical reading can leave a detectable change in the quantum state.

## An exhaustive reduction for integer speeds

Hold the original positions $x_i$ and velocities $v_i$ fixed. For added integer speed $v$ a launch order can change only when the new position coincides at launch with one of the originals or there is a triple meeting. The latter cuts are
$$x=x_i+(v_i-v)t\pmod 1$$
at each original meeting of $i$ and another body at time $t$. Swapping the order of disjoint gates has no effect. Ring coordinates recur after one lap. We exclude cut points where this collision prescription is undefined.

Let $L=336$ be the common denominator obtained from the original meeting times. For $v\ge6$ or $v\le0$, increasing speed magnitude by $L$ leaves the cuts and the fifth position at every original meeting unchanged. In a gap $(t,u]$ between successive original meetings (include start and end), the original paths have fixed circular order. The new path passes them all in the same direction. Increasing speed magnitude by $kL$ adds $kL(u-t)$ encounters **per original body**. The list therefore gains exactly that many whole sweeps of the four in cyclic order. A disjoint hit at an endpoint is counted once. At the start of a gap a tied pair is ordered by its velocities just after crossing.

A sweep is a permutation on 2,048 signed five-spin products. [Enumerating its powers](speed.py) gives order 51, verified for every permutation of the four paths. Thus a change of $336\cdot51=17\,136$ in speed magnitude on either tail preserves the complete signed one-lap map. The period is sufficient. Minimality is unnecessary. Integer speeds 1–5 are separate. This reduction covers all integer speeds by 34,277 representatives. [The scan](speed.json) contains 438,346 open cells across those representatives. Counts below include each allowed initial polarization separately and use one period on each tail. They do not define a probability on speeds.

| Requirement | Mixed | Six polarized preparations |
|---|---:|---:|
| Early and home | 994 | 13,950 |
| Early and home, plus body 1 at 11 | 0 | 10 |
| Simultaneous home and fifth copy | 0 | 238 |
| Simultaneous copy, plus body 1 at 11 | 0 | 1 |

## Where the finite scan failed to find a copy

| Least absolute speed with this result | Fifth start interval | Initial spin | What happens |
|---:|---|---|---|
| −140 | $(11/14,23/28)$ | −Z | Both 0 and 4 carry +X at 12 |
| −880 | $(11/112,5/28)$ | −Y | Body 1 has +X at 11, then 0 has +X and 4 has −X at 12 |
| +3,335 | $(11/56,2/7)$ | +Y | Body 4 has +X at 2, 1 has +X at 11 and 0 has +X at 12 |

Signs refer to the product that reads the unknown input. The first two cases have Bell overlap $1/2$ at home. They copy an orthogonal binary distinction. The last has overlap 1 and no surviving local copy on 4. Reversing the initial −Z at speed −140 reverses the home result, leaves the fifth reading alone and makes the uncorrected overlap zero.

Direct winding and full matrix evolution checked the three intervals at their midpoints and near each end, plus changed meter preparations. Uncompressed winding checked all ten signed generators again one period farther out. See [the retained verification issues](runs.md). At −880 the ideal route costs 3,544 crossings per lap, with 44,064 and 44,046 independent opportunities for Z faults affecting the two final signs and 41,168 affecting their product. These are [back-propagated counts](copies.py). The period argument preserves the ideal map only. It gives no corresponding bound on energy, separation of contacts or physical noise. Arbitrary speed, point contacts without recoil, fixed geometry, externally prepared axes and a read deadline are substantial assumptions. No preference for an actual physical speed or a relativistic interpretation follows.
