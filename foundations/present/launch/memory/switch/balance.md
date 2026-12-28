# Two physical arms sharing the original signal

[Registered comparison](balance-plan.md) · [Rotation and reading](balance.py) · [Trials](balance_study.py) · [All results](balance.json)

## The apparatus

Keep the original [field preparation and mechanical contact](../law.md). The receiver counter supplies one release event. Add eight empty modes with matched bare frequencies. At that event mix the two banks by the same orthogonal rotation on positions and momenta,

$$
(x,0)\longmapsto(\sqrt{\eta}\,x,\sqrt{1-\eta}\,x).
$$

For a general second input $z$, the two outputs would be $\sqrt{\eta}x-\sqrt{1-\eta}z$ and $\sqrt{1-\eta}x+\sqrt{\eta}z$. The map preserves the canonical form since the rotation commutes with the two identical oscillator blocks. It preserves their sum of quadratic energies. The blank bank and this local instantaneous rotation are supplied. A spare bank carrying an unknown signal would change the experiment.

For $\eta=1/2$ each arm receives half the initial oscillator energy. Each moving mass has half the original inertia and kinetic energy, keeping its initial speed. The two profiles along the tracks have opposite signs. The same [spatial calibration](synthesis.md) and gain magnitude $g=1/4$ apply to every start. Both masses have empty crossing time $8\pi$. Each outgoing mass keeps its own kinetic energy while the other finishes. They may exit at different times. Their largest time difference on the new examples was 0.01020 model units. Neither the times nor any details of the moving springs reach the decision. An ideal local meter compares the two outgoing energies.

## Exact cancellation and its limits

For a gain $g$ denote the kinetic change in the original single apparatus by $W(g)$. For the corresponding half-energy apparatus put $x'=x/\sqrt2$, $P'=P/2$, $M'=M/2$. The new velocity is unchanged. The oscillator equation is linear at given mass position, while the force on the moving mass is quadratic in the oscillator vector. This scaling therefore maps the entire solution into one with the same instantaneous travel speed and half the kinetic energy. It holds in the presence of reaction. The largest observed discrepancy in $2W_+(g)-W(g)$ was below $1.58\times10^{-12}$ detector units.

Because the two incoming kinetic energies agree, the outgoing difference is

$$
D(g)=\frac{W(g)-W(-g)}2.
$$

This identity is exact on transmitting branches with matched scaling. The even part of the transfer vanishes, with no small-gain assumption. Around zero gain the leading corrections to $gW'(0)$ can therefore be cubic. This says nothing about cancellation of cubic distortion, mismatched rates or meter quantization.

| Gain | Maximum single-arm deviation from linear work | Maximum differential deviation | Differential correct, earlier 128 |
|---|---:|---:|---:|
| 1/8 | 11.3953 | 0.1870 | 121 |
| 1/4 | 45.3246 | 1.4951 | 122 |
| 1/2 | 178.2318 | 11.9141 | 122 |

The deviations use the earlier spectrum cohort and meter units of $10^{-10}$. Reducing gain also weakens the signal relative to one meter unit. A lower deviation does not guarantee more correct readings.

## Transfer and failure cases

On the separate **128 new trials** at pitch 1/64, $L=52.34375$ to 67.34375 in unit increments and $a=\pm0.052,\pm0.068$, the prediction required at least 116 correct and improvement over one arm. Both conditions held.

| Preparation | Correct | Unresolved | Wrong |
|---|---:|---:|---:|
| Original single contact at the same gain | 111 | 2 | 15 |
| Differential, one final rounding | **120** | 3 | 5 |
| Round each energy separately | 120 | 3 | 5 |
| Linear response at the nominal gain | 120 | 3 | 5 |
| Both speeds −1% | 115 | 3 | 10 |
| Both speeds +1% | 91 | 2 | 35 |
| Only the second speed +1% | 110 | 7 | 11 |
| Signal split 51/49 | 120 | 2 | 6 |

Identical totals do not establish that the same cases passed. The two rounding orders already differ on the earlier flights. At two new distances the nominal differential record gave 14/16 on each mesh, with one unresolved at 1/64 and none at 1/128. Identical profiles gave no decision in all 128 matched controls. All six quiet inputs were unresolved. Complete replacement gave identical readings within each pair.

For the previously difficult fresh preparation at $53.1875,+0.075$, the differential work was $+0.610$ on the 1/64 mesh. At 1/96 and 1/128 it was $+0.123$ and $-0.117$. Both round to zero. A claim of general recovery from the earlier wrong sign would fail even under these selected controls.

The total incident kinetic budget is unchanged. The design adds space for a second track, matching, a second kinetic carrier, a blank oscillator bank and a differential meter. It cannot restore consumed energy by merely restoring the track stiffness. The current model gives no price for the trigger, finite splitter, readout, recharging or reuse.
