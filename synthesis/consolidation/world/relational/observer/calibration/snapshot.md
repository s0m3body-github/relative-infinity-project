# When Waiting Hides a Distinction

**Velocity snapshots, retained histories and device calibration**
Relative Infinity™ · Mathematical review supplement · 25 December 2026

[Supplement PDF](snapshot.pdf) · [Main manuscript](waiting.pdf) · [Independent review questions](review.md) · [Standalone certificate](check_snapshot.py)

**On one fixed instrument, a velocity measurement at time 10 distinguishes 353 gains. At time 14 three of those gains have exactly the same 352 velocities.** The observer must remember something about the earlier signal if it wants to predict which way two later decisions will go.

This is a statement about one observation channel in a classical model. The probe positions still differ. The full Hamiltonian state can retain information that a snapshot of velocities has lost.

## One experiment, three histories

Use the ordered rational catalogue with denominator cap 1,024 and a horizon of 3,072 writes. The common sample has uncertainty $\delta=9/1999838$, one quarter of the least gain gap. Independent errors fill the closed interval $[-0.1,0.1]$ in each velocity. Set station 173 five parts per million of unit gain below its nominal midpoint and station 174 five above. All other stations remain nominal. The device is unchanged across the three trials. The table shows two velocities at time 10 and the answers at stops 1,262 and 1,280.

| Rank | Gain | Sample | Station 173 | Station 174 | Answers |
|---:|---:|---:|---:|---:|---:|
| 172 | 972/973 | $w+\delta$ | 0.413531 | 0 | 11 |
| 173 | 990/991 | $w$ | 0.767018 | 0.052749 | 01 |
| 174 | 1008/1009 | $w-\delta$ | 0.815739 | 0.390894 | 00 |

The minimum guaranteed adjacent gap on the assigned probe exceeds 0.26227. At 14 all three have completed every collision on the same side of each threshold. The two displayed coordinates have become approximately 0.815739 and zero for all three preparations. Exact equality follows from the exit branches, independently of rounding.

With only the late velocities and a retained memory, two memory states must merge two histories that need different answers. Three suffice. Decode the rank at ten and store its residue modulo three. At fourteen each pair of ranks three apart is separated on an intervening probe by more than 0.8. Ordering covers the more distant pairs. This is a minimum number of operational alternatives for the passive task. A pair of continuous physical memories can store more than three states.

## How many extra symbols does a decoder need?

The gain helper sees the true gain and sends one symbol. The decoder sees that symbol and either a snapshot at the indicated time or a passively retained history through that time. A characterized instrument has its own decoder. A uniform decoder must cover every admissible bank without its settings.

| Observation contract | 10 | 12 | 14 | 20 |
|---|---:|---:|---:|---:|
| Snapshot, example bank known | 1 | 1 | 3 | 3 |
| Snapshot, worst bank known | 1 | 1 | 3 | 3 |
| Snapshot, settings unknown | 2 | 2 | 3 | 3 |
| History, worst bank known | 1 | 1 | 1 | 1 |
| History, settings unknown | 2 | 2 | 2 | 2 |

One symbol means zero bits. Three symbols cost two fixed-length bits. The distinction at 10 and 12 resolves an earlier open control. Any one bank distinguishes every adjacent pair if characterized, yet different unknown settings can make different gains compatible with one record. At 14 and 20 the same installed bank suffices for the three-way ambiguity.

### Five permanent bits at time 12

Remove the one-use gain helper. Allow a permanent label supplied before the unknown trial. Survey the signs of the offsets at **172, 173, 174, 177 and 178**. With survey error at most 2.5 ppm, the negative sign permits offsets in $[-5,2.5]$ ppm and the positive sign in $[-2.5,5]$. All other stations keep the full range. The lower bound on adjacent separation still exceeds 0.20013 after allowing independent timing errors of 0.002. The required strict gap is 0.2.

For necessity take all sign patterns at magnitudes 5, 4.8, 4.5, 4.5 and 4.9 ppm on those five stations, nominal elsewhere. Every pair of devices admits two distinguishable gains with a common possible noisy record. Thus all 496 pairs require different labels, meaning 32 labels or exactly five bits. With 4 ppm survey error the actual offsets −5 and +3 at 174 can both report −1. Even the full survey can agree while the inward samples of ranks 173 and 174 have velocity distance below 0.19374.

### Why a whole history may still be insufficient

At the closest midpoint $g_*$ take the two inward samples $g_*\pm\delta$. Multiply every driver speed in each world by its sample speed divided by $v(g_*)$. Adjust the initial positions to preserve common entry. All changes fit the 5 ppm setting tolerance. The trajectories have a common dimensionless barrier ratio and differ only through the speed scale and clock argument. The supplement bounds their maximum difference by 0.00019 at every time, including on the asymptotic critical orbit. A pointwise midpoint history fits both. One gain bit is necessary even with unlimited retention, and rank parity plus the time-ten observation suffices.

### Asymptotic extension for review

Write $S_{\rm snap}$ for one reading and $S_{\rm hist}$ for the entire noisy velocity history. Under the paper's assumptions the proposed common asymptotic order is

$$
\Theta\!\left(1+Q^2[\delta+\rho+\exp(-\lambda_0 T)]\right).
$$

The history cost cannot increase when old readings are free to keep. The snapshot cost can. The order estimate allows both finite behaviours. For the history lower bound the new step is a single static bank keeping a cluster away from every critical threshold. The proof bounds its entire velocity spread until each exit. After the last exit on a channel the spread there vanishes. Challenge the proof on page 4, particularly the uniformity of the constants and the licensing of independent error functions.

## Scope of verification

The supplied computational review credits OpenAI ChatGPT. Its separate script propagated squared Jacobi sines. The project rechecked the claims with three Jacobi components and independently integrated the forces. The project checker uses 16 setting cells and explicitly compares all 496 device pairs. The supplied checker uses eight cells and a simultaneous bound. Their conservative gap estimates differ. Agreement does not supply independent human review.

The mathematical claim assumes passive recording, access to the full velocity vector, no other coordinates, worst-case errors, uncharged history storage, constant settings, and simultaneous entry. The separate physical recorder introduces a clocked coupling and charged memory. It demonstrates two selected mechanical answers. It does not implement a general 353-class physical predictor.
