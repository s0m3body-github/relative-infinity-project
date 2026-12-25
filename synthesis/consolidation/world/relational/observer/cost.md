# How long must a physical observer measure before it can predict?

**Relative Infinity™ · Universal physics simulator · 25 December 2026**

[State theorem](cost-math.md) · [Time and information theorem](cost-time.md) · [Early velocity certificate](cost-early.md) · [Evidence and reproduction](cost-runs.md) · [Physical assumptions](cost-inventory.json)

**In this apparatus, waiting can replace missing calibration information. It cannot replace the memory needed to use that information over an unknown number of writes.**

A moving writer rotates a pair of modes in a stationary body. After the last write a blank exports its contents, displacing another body. Two contacts read that displacement. The final target either moves away or stays at rest. Every experiment asks for the same single bit. The question is how much information an observer needs to predict it, starting **before the first write**.

Martin Hajduch proposed the joint investigation of calibration, measurement duration, predictive memory and future horizon. We tested the proposal with the [existing classical interactions](../../../../../simulator/observer_register.py). The time results concern a specific detector and idealized preparations. The seven computational studies are internal checks. Independent scientific review and experimental validation remain open.

## One bit of output, three different costs

The unknown gain $w$ is constant throughout a train and lies in $[0.99,1.01]$. One calibration message selects a starting state. The predictor then receives identical write symbols and one stop query at any count through $H$. It must retain everything it needs, including any counter or calibration record.

| Resource | Result under this contract |
|---|---|
| Different calibration messages across the continuum | $K(H)=\Theta(H^2)$ |
| States of one shared online predictor | $M(H)=\Theta(H^3)$ |
| Fixed-length storage for the current state | $3\log_2H+O(1)$ bits, including retained calibration information |

The [launch arc](writer-math.md) is slightly wider than the largest possible step. Every turn leaves a run of one or two consecutive launches. Counting runs recovers a rational writer's winding frequency even from a shifted binary record. Two distinct rational frequencies cannot indefinitely share a continuation. The [proof](cost-math.md) turns this into a lower bound and counts the gain boundaries for the upper bound.

For an exact finite check, permit every reduced $w/18=p/q$ in range with $q\le Q$, and set $H=3Q$. Each slope needs its own message and all $q$ of its phases. Every pair of selected phases has a distinguishing continuation within the common deadline.

| $Q$ | Writes $H$ | Messages | States | Message bits | State bits | Minimum gain gap in ppm |
|---:|---:|---:|---:|---:|---:|---:|
| 128 | 384 | 5 | 486 | 3 | 9 | 1,300.30 |
| 216 | 648 | 15 | 2,269 | 4 | 12 | 424.98 |
| 256 | 768 | 22 | 3,926 | 5 | 12 | 302.75 |
| 512 | 1,536 | 87 | 29,743 | 7 | 15 | 73.19 |
| 1,024 | 3,072 | 353 | 241,169 | 9 | 18 | 18.00146 |

These are exact minima for the restricted catalogues. The continuum statement gives growth orders. The 18 bits in the last row encode one of the shared states. Adding the nine message bits again would double-count the retained information. Constructing the table and providing the initial calibration still cost resources.

## What changes between 50 and 52 ppm?

For the [108-write calibration](writer.md), the fixed report is 0.99698052. Errors are millionths of **nominal gain**. The first and last rows below lie 52 ppm from the report. The second and fourth are the 50 ppm endpoints. The physical upstream and downstream registers and the separate terminal integration gave the indicated outcomes.

| Actual gain | After 91 writes | After 108 writes |
|---:|---|---|
| 0.99692852 | Launch | Still |
| 0.99693052 | Still | Still |
| 0.99698052 | Still | Still |
| 0.99703052 | Still | Still |
| 0.99703252 | Still | Launch |

At this report, 50 ppm selects **one** complete prediction string, so no additional bits are needed. At 52 ppm the same report allows **three** strings, requiring two additional fixed-length bits from an informed source. Over **all** possible reports the worst counts are two and three respectively. The [cut proof](cost-math.md) covers every stop and both exact ties. The [numerical histories](observer-ppm.json) check the difficult physical decisions. A longer computation cannot reconstruct a missing input.

## The reader can answer before the bodies separate

Take the 353-gain catalogue. One writer loads 352 barrier probes, each with a separate moving mass. Each probe receives the same sample of the true gain. Allow the sample to deviate by a quarter of the smallest gain gap, about 4.50 ppm. Allow any velocity error up to 0.1 in each channel. Time starts at simultaneous barrier entry, ten units after initialization.

At time ten the closest pair's two adverse samples give critical probe velocities near **0.26005** and **0.55571**. Both encounters are unfinished. Across the whole catalogue each pair of neighbouring gain bands is separated on at least one probe by more than **0.29566**, exceeding the required 0.2. The latest allowed separation is about **11.306** time units after entry.

Suppose an ideal helper knows the gain and can supply one extra symbol. How large an alphabet is necessary for earlier readings?

| Time after entry | Exact sample | Quarter-gap error | Extra bits with quarter-gap error |
|---:|---:|---:|---:|
| 0 | 353 | 353 | 9 |
| 2 | 353 | 353 | 9 |
| 4 | 232 | 232 | 8 |
| 6 | 29 | 30 | 5 |
| 8 | 5 | 5 | 3 |
| 10 | 1 | 1 | 0 |
| 12 | 1 | 1 | 0 |

One symbol means the message is constant. These are minima at sampled deadlines. Ten is the first successful time **on this grid**. The [outward calculation](observer-velocity.json) checks both a set of gains sharing a record and a complementary code across all five catalogues. The [order proof](cost-early.md) extends the endpoint calculations to every allowed sample error. At half-gap error the closest pair can supply the identical physical sample. Waiting then cannot distinguish them.

For this bank the [joint result](cost-time.md) is

$$
S(Q,T,\delta)=\Theta\left(1+Q^2[\delta+e^{-\lambda_0 T}]\right),
\qquad \lambda_0=\pi\sqrt{2/3}\sin(0.99\pi/6).
$$

$S$ counts additional symbols, $T$ is the duration after entry and $\delta$ is the possible gain sampling error. For fixed noise 0.1 and quarter-gap sampling error, the earliest guaranteed deadline without help is $(2/\lambda_0)\ln Q+O(1)$. Calibration supplies the starting state. The 241,169-state requirement still applies when the observer has to retain the consequences without further access to the velocity vector.

## What the apparatus spends

The 108-write comparison used the same fifteen interior gains, five close gains, writer law and cut locations for both mechanical architectures. The continuous register received the actual train for the close comparisons. The register has more access, which matters when comparing resources.

| Implementation | Physical inputs and retained output | Work and limitations |
|---|---|---|
| Earlier bank | 29 bodies with 14 threshold speeds. A velocity prefix encodes the class. | 14 barrier encounters. Checked at times 120 and 160. |
| Routed comparisons | 16 bodies with 14 prepared mode angles. One moving mass carries the branch choice. Its final identity encodes the class. | Three or four encounters. Checked at 600 and 640. Still needs all 14 references and a longer track. |
| Upstream register | Six bodies, all $n$ actual writers and a downstream comparison copy with a separate sampling pair in the test. The internal angle accumulates action. | Receives fresh information each write and performs one terminal read. It does not hand over a complete calibration string before writing. |
| Simultaneous catalogue bank | $2K_Q-1$ bodies, one writer, $K_Q-1$ thresholds and parallel access to the velocity vector. | The 705-body case has initial kinetic energy about 117.84 and internal action $352+s$ for sampled gain $s$. Co-location and the independent coupling graph are assumptions. |

The routed mechanism uses the existing Hamiltonian. For cut $g_j$ the prepared angle is $(1-g_j)\pi/6$. Loading adds $\pi s/6$. The initial driver moves at $\sqrt{2/3}$. Its relative kinetic energy is $1/6$, precisely the barrier height at $s=g_j$. On a low sample the driver passes. On a high sample an equal-mass collision transfers motion to the probe. Each possible moving body has fixed links to the lower choices along its own remaining search. The change in moving body selects the next physically reachable comparator. Past collisions leave positions and phases behind. No simulated branch instruction reads the correct label.

Both solvers recovered every expected class. For example, the lowest 52 ppm endpoint visited thresholds 7, 11, 9 and 8, ending with label 7. The highest visited 7, 11, 9 and 10, ending with label 9. Disconnecting the writer at the highest representative produced a false zero. Removing the launch momentum left no answer. Fixed spacing and finite terminal times are tested only on the stated inputs. Arbitrarily close to a threshold the centre of mass can travel far enough to encounter another station before separation.

A lone loaded probe instead offers the analog population $\sin^2(\pi s/6)$. Its derivative is positive and bounded above and below here. With quarter-gap sample error, the required population error is strictly less than half the smallest gap between adjacent population intervals, of order $Q^{-2}$. The largest catalogue gives about $2.03945\times10^{-6}$ in population units. This is a precision requirement for a hypothetical direct population reading. Its physical decoder would have to be supplied.

These comparisons account for initial preparation and final outgoing resources. They use fresh hardware and external decoders. They establish autonomous selection of subsequent collisions. The [subsequent collection study](collection.md) adds separated stations and a physical predictor with a prepared row for each possible gain. Clock inspection and reset remain open. No fundamental interaction has been removed. The [measured microwave comparisons](cost-runs.md) retain their earlier discrepancies.
