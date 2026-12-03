# Did energy leave before the light was cut?

A low reading of the whole sheet and frame has two possible histories. Energy may have escaped during illumination or while the thermometer was settling. A second detector outside the assembly can distinguish them. One measured outgoing channel suffices if the energy it records leaving before the cut exceeds everything that could have entered from outside the programmed drive by that time. The primary reading remains the whole-assembly energy in joules divided by the independently measured full optical deposit. [Heat targets and first-return paths](../heat.md)

## What to collect on the apparatus

1. For each pulse, repeat the full exposure and the exposure interrupted at 12.509 ps. Keep the 65.323 ps full-exposure measurement. Record the actual prefix deposit and calibrate the frame thermometer electrically. Put the additional detector outside the boundary used in those energy accounts. Heat moving from the sheet into its own frame stays inside.
2. Record the **entire collected energy** in an outgoing channel and the **part accepted by an early time gate**. A passive time switch with two output ports permits both measurements on the same exposure. Matched interleaved shots also work if their energy and timing differences are bounded. Calibrate both outputs on a common input energy scale. Account for the flight time from the assembly boundary and for the gate and detector response.
3. Inject calibration pulses that would leave the assembly at or after the earliest possible cut. Measure the largest fraction of their registered energy that can enter the early output. Place the early gate far enough ahead of the cut to suppress this leakage. Establish coverage across the admitted positions, angles, wavelengths, intensities and times, including between sampled delays. A measured gate width alone leaves the tails unconstrained. A Kerr switch has separated two prepared optical time bins 4.3 ps apart in a single spatial mode. Its efficiencies apply to that preparation. [Published optical switching experiment](https://arxiv.org/abs/1708.07145)
4. Bound prompt drive light, detector pickup and the dark contribution in the early output. Prompt reflection or scattering already subtracted in the optical deposit cannot also count as energy escaping from storage. Use a matched scatter control, separate heater shots, a blocked drive and probe-only shots as appropriate. Include the effects of adding the collector in the independent bound on inward energy. Monitor heat and work through attachments when using the collector to put an upper bound on **all** losses after the cut.

## An early signal gives a lower bound

Let $x$ and $y$ be the energies registered in one channel from genuine excess outward transfers, in equivalent input joules. Assign a transfer to $x$ if it crossed the assembly boundary before the cut and to $y$ if it crossed at or after the cut. The detector can register either transfer later. They are nonnegative. Let $T$ be an upper bound on $x+y$, $M$ a lower bound on the early output, $b$ an upper bound on its background, and $q$ the maximum fraction of a late signal accepted there. The early output can contain at most all of $x$ and the fraction $q$ of $y$. For $q<1$ this gives

$$
M-b\le x+qy\le (1-q)x+qT,\qquad
x\ge L=\max\!\left(0,\frac{M-b-qT}{1-q}\right).
$$

A passive, calibrated collection path registers at most the energy that crossed the boundary. Thus $L$ is also a lower bound on actual early escape even if the collection efficiency is unknown. The bound is sharp with only these controls. If $M-b>qT$, choosing $x=L$, $y=T-L$ and maximal transmission attains equality. Otherwise a late signal and the allowed background can account for the entire tag. A time-insensitive receiver with $q=1$ always permits $L=0$. A corrected tag greater than $T$ exposes inconsistent calibrations.

If $B_g$ bounds gross nuisance input through the cut, and $D_g,U_g$ are its drive deposit and stored energy, conservation gives $D_g-U_g\ge\sum L-B_g$. The inward allowance includes returns on every path and any reduction in ordinary dark-run cooling. Sum disjoint outgoing paths that each count a boundary crossing once. A positive lower bound establishes a shortfall for the complete assembly. An untagged loss remains possible if the lower bound is zero. Keep the bound at the cut separate from estimates at earlier instants.

There is a second use for the same readings. If the detector registers at least a fraction $e>0$ of every admitted **post-cut** loss on that path, the true post-cut loss there is at most $(T-L)/e$. Summing these upper bounds and an independent allowance for every other outward transfer gives $O_{\rm post}^+$. Then $U_g\le Y_++O_{\rm post}^+$ from the late thermometer reading $Y$. This argument works even if the amount that entered **before** the cut is unknown. It requires coverage through the actual heat read. Use the same signed dark-run convention as the primary measurement, including any suppression of ordinary incoming background in the outward allowance. [Calorimeter and inward balance](../heat.md#what-a-delayed-whole-assembly-reading-can-establish)

The inequalities apply to simultaneous bounds on energy. A per-photon probability or a mean rejection measured on another run requires counting uncertainty, drift and shot normalization before use. For coherent light, verify additive energy accounting at the collector or bound interference in the background. Imaging only part of the assembly can establish early escape on that part. A complete late-loss cap needs the remaining routes too.

## How much signal would settle the midpoint test?

In the synthetic later-pulse example the independent full deposit is 23.38–23.42 fJ, the measured prefix is 3.09–3.15 fJ and the late thermometer reads 1.54–1.58 fJ. Suppose $T=1.00$ fJ, $b=0.05$ fJ, $q=0.05$, and at most $B_g=0.10$ fJ could have entered. To demonstrate a shortfall exceeding one percentage point of the full dose, the lower bound on the early output must exceed

$$ b+qT+(1-q)(B_g+0.01D_f^+) = 0.41749\ \mathrm{fJ}. $$

With $M=0.60$ fJ, at least **0.5263 fJ** escaped by the cut. Allowing for inward energy leaves a shortfall of at least **0.4263 fJ**, or **1.820% of the full deposit**. Even using the largest prefix dose and the smallest full dose, the assembly could hold at most **11.650%** of its full deposit. Complete retention of the prescribed later pulse predicts at least **13.032%** throughout the example's ±0.05 ps gate uncertainty, including its finite recoil allowance. This example would therefore resolve a signed discrepancy of at least **1.383 percentage points** from the pulse prediction. The larger 1.820-point bound compares the heat with the actual optical deposit at the cut. The escape and storage bounds above require only the optical records, the timed collector and the inward allowance. In the runnable record, omitting `read_fJ` and `post_in_fJ_max` gives the same upper bound on storage. Use the symmetric pulse's own optical dose and controls for its 50% target. [Runnable example](example.json)

With $M=0.10$ fJ the same late thermometer and total collector readings allow zero early escape. Both examples describe instrument sensitivity. The graphene assembly measurement remains open. The existing visible-emission measurement on a different graphene sample sensed only about $10^{-10}$ to $2\times10^{-9}$ of the absorbed energy in its band. Broader spectral, thermal and mechanical coverage matters when using a low collector reading to limit possible loss. [Measured emission range](../photothermal/README.md)

## A published test of the second calorimeter

West, Case, Rasmussen and Schmidt placed a second calorimeter, R1, facing a laser absorber. For separate 30 s optical and electrical exposures they plotted its response normalized to the primary input. Both exposures warmed R1 by thermal radiation. Subtracting the heater response isolated an additional contribution from scattered light and excess thermal radiation. Four paired determinations gave 0.11%, 0.17%, 0.13% and 0.12% of the incident energy. The authors report 0.13% with a 0.02 percentage-point standard error. Those data combine prompt scattering and excess radiation. [Original experiment, section 9 and Fig. 9](https://doi.org/10.6028/jres.076A.002)

Fig. 9 contains seven separately visible laser/heater pairs. The final pre-shutoff pair at 28 s fixes one common amplitude. At 32 s, two seconds after shutoff, the raw laser trace had risen to **1.2952** times its 28 s value. The laser-minus-heater signal was **1.0108** times its own 28 s value. At 32 s the excess was only **5.63%** of the plotted laser rise. [Native scan coordinates](west-figure9.json) · [Scanned paper, pp. 21–22](https://nvlpubs.nist.gov/nistpubs/jres/76A/jresv76An1p13_A1b.pdf#page=9)

![Measured laser and electrical guard responses, and their difference compared with a cooling calculation.](receiver.png)

The dotted line marks shutoff. The right-hand whiskers vary each marker centre by two native scan pixels and include the shared 28 s ordinate. This is a digitization sensitivity. The paper does not supply pointwise experimental errors.

The finite calculation adds a constant input each second until 30 s and removes the fraction $b\Delta t$ of the guard's stored excess at each step. The smooth reference integrates $\dot U=P-bU$ over the same exposure. Both use the independently reported $b=0.02\ \mathrm{s}^{-1}$ for R1 measured separately. Installing the guard changes its thermal surroundings. The authors fitted cooling in their mounted analysis. Here the mounted trace supplies only the 28 s gain. [Instrument calibration and reduction](west.py)

| Time since start | Measured paired ratio | One-second exchange | Smooth cooling |
| ---: | ---: | ---: | ---: |
| 8 s | 0.2757 | 0.3454 | 0.3448 |
| 12 s | 0.5459 | 0.4983 | 0.4976 |
| 16 s | 0.6541 | 0.6393 | 0.6387 |
| 20 s | 0.8757 | 0.7694 | 0.7689 |
| 24 s | 0.9243 | 0.8893 | 0.8891 |
| 28 s | 1 | calibration | calibration |
| 32 s | 1.0108 | 1.0104 | 1.0110 |

Both predictions reproduce the 32 s point within the plotting allowance and miss at **8 and 20 s**. The signed residuals at 20 s are −0.1063 and −0.1068 in units of the 28 s rise. To test all pairs jointly, let $d_i$ be the marker difference in pixels and $R_i$ the predicted ratio. A common amplitude $a$ must satisfy $|d_i-a R_i|\le 2e$ at every time, including the anchor, for a per-centre allowance $e$. Intersecting these intervals gives the smallest allowance as $\max_{i,j}|R_jd_i-R_id_j|/[2(R_i+R_j)]$. The finite and smooth transfers require **3.750** and **3.737 pixels** respectively. This gap is relative to figure reading precision. The mounted thermal transfer has additional uncertainty.

For the last reading, writing $z$ for one second's survival gives $R_{32}=z^2+(z^{30}+z^{31})/\sum_{j=0}^{27}z^j$. Each term increases with $z$ since $z^k/\sum z^j=1/\sum z^{j-k}$ for $k>27$. Subdividing a second into $n$ equal updates gives $1-b\le (1-b/n)^n\le e^{-b}$ by Bernoulli's inequality and $1-x\le e^{-x}$. Therefore every such finer calculation changes the one-second 32 s ratio by less than **0.000576**. This error concerns the instrument discretization.

### Can the cooling rate explain the early readings?

During constant heating from zero, a receiver with one passive, constant cooling rate gains less energy in each successive equal interval. The same holds for the finite update at any step with a survival fraction between zero and one. For a rise $u$ from zero this gives $u(s)/u(t)\ge s/t$ at sampled times $0<s<t$ during heating. The unknown gain cancels. At 8 s and 20 s the measured laser-minus-heater separations are 25.5 and 81 pixels. Moving each marker centre by at most two pixels lets each difference change by four. Even the largest allowed ratio is $29.5/77=0.38312$, below $8/20=0.4$. This pair requires a per-centre allowance of at least $69/28=2.4643$ pixels for any such prompt response.

Timing has a different signature. If the **common effective onset** is delayed by $d$, the ratio bound becomes $(s-d)/(t-d)$. With the same two-pixel allowance the 8 s and 12 s pair requires $d\ge18/17$ s, the strongest necessary bound from all pairs before shutoff. This tests a delay shared by both runs. A relative timing offset between runs also changes their subtraction. West and colleagues included curve alignment in the systematic uncertainty on their final absorptance. These alternatives motivate a measured impulse response and a shared time reference on the graphene apparatus. The published calorimeter tests the measurement technique. The whole-assembly heat at picosecond delays still needs its own observation. [Authors' uncertainty discussion, section 9](https://nvlpubs.nist.gov/nistpubs/jres/76A/jresv76An1p13_A1b.pdf#page=10) · [Pair calculations](west.py)

## Reproduce the result

Run these commands from the project root. The instrument report gives both models a `GAP` and identifies the two earlier readings each misses.

```sh
python3 -S -m unittest simulator.test_drive_guard simulator.test_drive_heat
python3 -S -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.heat --records foundations/local_dynamics/contact_clock/recoil/driven/absorbing_drive/guard/example.json
python3 -S -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.guard.west
```

For independent transcription, download the PDF linked above to `build/drive-heat/outward/west.pdf`. The data file contains its SHA-256. Poppler extracts the native scan, and the optional digitizer uses Pillow, NumPy and SciPy to locate the enclosed centres of both marker shapes. Matplotlib produces the plot.

```sh
pdfimages -f 9 -l 9 -j build/drive-heat/outward/west.pdf build/drive-heat/outward/west-page
python3 -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.guard.digitize build/drive-heat/outward/west-page-000.jpg
python3 -m foundations.local_dynamics.contact_clock.recoil.driven.absorbing_drive.guard.figure build/drive-heat/outward/receiver.png
```
