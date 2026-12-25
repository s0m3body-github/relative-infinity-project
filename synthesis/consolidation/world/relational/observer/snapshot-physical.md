# Can an observer keep a distinction after velocities stop showing it?

**Relative Infinity™ · 25 December 2026 · A separate simulation following [When Waiting Hides a Distinction](calibration/snapshot.md)**

Three possible gains require three different pairs of future answers. Fourteen time units after the probes make contact, all 352 probe velocities are identical across these histories. Earlier, two of those velocities differ enough to set two local memories. Can a moving reader arrive later and use them?

**It can in this model.** The observer moved the correct targets, even though its courier first reached the probes after the velocity differences had disappeared. Changing the time at which the probes exported their records changed the answers. The positions of the probes still distinguished the histories.

[Initial protocol](capture-protocol.md) · [Correction](transfer-protocol.md) · [Export control](separation-protocol.md) · [Runs, errors and code](snapshot-runs.md)

## The intervention that tests memory

Use the characterized bank with the offsets at stations 173 and 174 fixed at −5 and +5 ppm. Take the inward, central and inward samples specified in the [counterexample](calibration/snapshot.md). The apparatus has two fixed questions, STOP after 1,262 writes and STOP after 1,280 writes. A 1 means a target moves left with speed one. A 0 means it stays at rest. The targets begin the experiment in the same states in every history.

| Gain rank | Positions of probes 173 and 174 at 14 | Exported population differences | Required | Export after collection | Export before collection |
|---:|---|---|---|---|---|
| 172 | 5.75968, 3.02771 | +0.38425, +0.70328 | 11 | 11 | 11 |
| 173 | 7.17767, 3.25021 | −0.61769, +0.58227 | 01 | 01 | 11 |
| 174 | 7.38894, 4.31111 | −0.72581, −0.38265 | 00 | 00 | 11 |

Move just the centres of two local clock profiles from 34 to 15. The swaps now run from 14 to 16. The outgoing auxiliary pairs retain the recorded amplitudes, outside the courier's contacts. The restored ready states both encode the low side. The two targets now move for every history.

Comparing the **same gain** under the two timings at 14 and 32, the largest fine-resolution coordinate change was $1.02\times10^{-9}$ and the largest discrepancy in the exported population differences was below $8.55\times10^{-11}$. The change across **different gains** is much larger. The intervention isolates dependence on the two records for this reader. Other devices could measure positions.

## How the interaction records a velocity

Take the dimensionless laboratory frame of the [bank](cost-time.md). The probes are co-located at zero. Drivers enter at time zero. We prepare all bodies at time −10. Contacts are selective and remain fixed. A single loaded writer passes all probes before the drivers arrive. Each selected probe has an extra unit mode pair $(a,b)$, spin $J=2\operatorname{Im}(a^* b)$, and an internal clock $(y,\ell)$ set to unit speed. Write $B_h(x)=\cos^2(\pi x/(2h))/h$ for $|x|<h$ and zero otherwise. Its integral is one.

We assume a **new momentum coupling**. During recording the probe translation and clock kinetic terms are

$$
H_{\rm rec}=\tfrac12(p-1.5 B_h(y-10)J)^2+\tfrac12\ell^2,\qquad h=1/16.
$$

The physical velocity is $v=p-1.5 B_hJ$, and the clock receives $\dot\ell=1.5B'_h Jv$. In the rotating frame a real pair has $\dot\theta=-1.5 B_h v$. The recording term preserves $J$. Thus real initial data give zero velocity shift and zero clock force throughout the recording. The clock still controls a finite averaging interval. Changing the relative phase tests the assumption.

Choose cuts $c=0.545,0.260$ in station order. Prepare a real pair at $\pi/4+1.5c$ and use the fixed port order $(-b,a)$ for the pair and its spare. This preserves $J$ and reverses the population difference. It gives

$$
C=|a|^2-|b|^2=\sin(3(c-\bar v)),\qquad \bar v=\int B_h(y(t)-10)v(t)\,dt .
$$

At the relevant speeds the sign is positive for low velocity. The [velocity bounds](calibration/snapshot.pdf) give $|\dot v|\le0.28$. A clock offset of at most 0.002 and a cut bias of at most 0.1 leave an error allowance $0.1+0.28(1/16+0.002)$. The endpoint calculation in the [loaded evidence](observer-transfer.json) leaves more than 0.012 velocity units of margin at each cut. This certifies the real-mode recording sign for the stated sample intervals. The mechanical integration checks the rest of the delivery. A cut bias is a physical preparation error. The paper's passive observer instead allows independent output errors.

## From signs to consequences

* **Acquire.** The two records form around clock time 10. The full bank contains 352 equal-mass driver and probe pairs plus the writer. There is no rank input to the delivery apparatus.
* **Collect.** At time zero the unit courier is at −34 moving right at speed 2. Two real unit pairs start at $-\pi/4$. Each passes one record after 16 and finishes before 32. The original interaction $\pi W C J_{\rm courier}/9$ turns its receiving pair by $\pi C/[9(2-v)]$ on the free branch. The relative speed is positive. Both reaction terms vanish for the real pairs. Neither the carrier nor a later contact uses the arrival time as an extra label.
* **Decide.** The courier then crosses targets at 40 and 44, each with a pair at $\pi/4$. Positive $C$ leaves the courier's first mode more populated, so the target turns toward its second mode. By time 41 the sign of the excess over half population determines the branch. Separate leftward drivers approach the targets with speed one. With masses $4/3$, relative kinetic energy $1/3$ meets the barrier of height $2N_2/3$. Reflection moves the target. Velocities are scored at 56 and 64.
* **Reset and export.** A unit-width profile on each local clock exchanges the record with a negative copy of its ready pair. The courier also meets a separate prepared unit body at 60, initially at 26 at time zero with speed one. Two swaps restore its modes and carry the old ones away. No signals return from these exported modes within the experiment.

The full model has 711 translating bodies and two internal clock coordinates. Beyond the original 705 bodies we supply a courier, an exchange partner, two targets and two drivers. We also supply clock momenta, ready and spare modes, initial phases, two selected couplings, clock alignment and prepared positions. For rank 172 the initial Hamiltonian, translation momentum and total mode action are 485.6721301, 288.7440727 and 362.9989768. Free mode action contributes to the energy. Internal clock momentum is excluded from the translation charge. These dimensionless totals include all modeled supplies. They do not price manufacture or replenishment.

## Limits

The three-state lower bound and rank-modulo-three construction apply to a passive observer that can decode the full early vector and consult the late one. The physical courier here uses two continuous pairs and answers two wired questions for three histories. It has no general rank decoder. Ideal phase alignment matters. A perturbed run gave the right targets while failing to restore the probes. [The ledger](snapshot-runs.md) also preserves the failed writer placement and an independent change to the regeneration comparator. None of these simulations establishes laboratory feasibility or universal information loss.
