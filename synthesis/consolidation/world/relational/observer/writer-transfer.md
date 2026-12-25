# Does the same question work for waves, clocks and scattering?

**Relative Infinity™ · [Prediction contract](../../../../../simulator/predictive-states.md) · [Registered comparisons](writer-window-protocol.md) · [Results](observer-writer-window.json)**

Here an operation is an advance, followed at an unknown stopping count by a request for one bit. These examples apply the state criterion to **different physical models**. They share an analysis, while their mechanisms and interventions remain separate. None changes the scored physical laws.

## Hidden Phase

The [original linear preparation](https://github.com/s0m3body-github/relative-infinity-project/blob/c3a0bf22c79e88b92cc2894f2a89e1f9649f4d5e/foundations/hidden_phase/paper.md#4-a-phase-invisible-to-every-initial-aperture) has orthogonal central and combined outer modes with squared norms $2/3$ and $1/3$. At preparation the supports are disjoint. A fixed intensity window is insensitive to the outer phase and needs one state to report its fixed answer, regardless of how many phase increments were applied.

Now allow a known operation rotating only the outer modes through $2\pi\alpha$. Start at zero phase and use the ideal coherent projection onto the equal in-phase superposition of the two unit modes. The probability at stop $n$ is

$$
\frac12+\frac{\sqrt2}{3}\cos(2\pi n\alpha).
$$

Ask if this exceeds one half. For $\alpha=1/18$ the answer word has fundamental period 18. For $\alpha=1/\sqrt2$ it has no finite predictor over all stops, since both open semicircles recur on every arithmetic subsequence. This test assumes preparation control and a coherent receiver. No physical actuator implementing that phase step has been constructed here.

The original input to the linear prediction problem was a message **about a known preparation**. The all-time coherent receiver family gives distance $(2\sqrt2/3)|\sin(\Delta\theta/2)|$. For 1% absolute error the admissible diameter is 2%. Squared bounds from the sine series again give ten labels on $[13\pi/16,15\pi/16]$ and 149 on the full circle. These count possible messages when evolution time and the projector are supplied. They do not price processing an arbitrarily long stream of phase steps. With only the initial intensity and no message, even the zero and opposite full-circle phases have identical input and incompatible coherent readings.

The [nonlinear moving-pulse result](https://github.com/s0m3body-github/relative-infinity-project/tree/c3a0bf22c79e88b92cc2894f2a89e1f9649f4d5e/foundations/hidden_phase) concerns a different deadline and growing set of accessible windows. On the specified smaller phase intervals its $\log_2 T+O(1)$ message bits mean a number of labels of order $T$. The paper gives a lower bound on the full interval. This work does not replay the nonlinear scattering certificate or establish a minimal online machine for its array.

## Extended Clocks

Use the [stationary wave solutions](https://github.com/s0m3body-github/relative-infinity-project/blob/c3a0bf22c79e88b92cc2894f2a89e1f9649f4d5e/cosmology/emergent/extended-clocks/README.md#2-building-a-clock-from-waves) on isolated copies, each with natural angular frequency $\omega=\cos a$. At the centre the sum has positive modulus $2\sin a/\cos(a/2)$ and phase $-\omega t$. Take the reference at $\omega_R=1/\sqrt2$. One advance is a full turn of that reference. A terminal ideal coherent read asks if the real central sum of the test clock is positive. Both phases start at zero.

* A normalized resting rate is constant. One state suffices.
* At $\omega=\omega_R/2$ the sign alternates. Exactly two states suffice.
* At $\omega=1/2$ the frequency ratio is $1/\sqrt2$. The coherent Hidden Phase comparison and the sampled clock then have **identical binary answers for every stop**. Direct complex fields, projection and integer bounds agreed for stops 0 through 8,192. The shared word has minimum 4,553 states through this horizon.

This is a relational phase measurement conditional on synchronized preparation and ideal sampling. The earlier finite-size force result and its driven timing cancellations concern different preparations. No common clock hardware, gravitational mechanism or new laboratory agreement follows.

## Relativistic scattering

Use the lossless [instantaneous exchange baseline](../README.md), initially stationary reflectors, $c=1$, and the energy of the incoming packet in the pre-impact right body's rest frame. Stop zero means the first impact. For launch energy $k$ use $a=k/m$, $b=k/M$, $X_1=Y_1=1$, $X_2=1+2(a+b)$, $Y_2=1+2b$. Each sequence obeys $Z_{i+2}=(2+2(a+b))Z_{i+1}-Z_i$. The [earlier invariant](../reflector/packet.py) gives incident energy $k/(X_iY_i)$.

Both sequences increase without bound for positive $k$. Test whether the energy exceeds $k/2$. Exactly $r$ initial answers are one, followed only by zeros. The minimum over all finite stops is $r+1$. The first $r+1$ prefixes have different numbers of ones remaining, and a chain ending in a zero loop attains that count.

| $k/m$ | States at $M/m=1$ | States at $M/m=3$ |
|---:|---:|---:|
| 0.01 | 6 | 7 |
| 0.001 | 15 | 18 |
| 0.0001 | 45 | 55 |
| 0.000001 | 442 | 541 |

Exact rational recurrence was compared against the first eight archived right arrivals in each case, with relative errors below $10^{-9}$. The longer trajectories are consequences of the ideal recurrence. For an exact **energy** query every stop differs, so $M(H)=H+1$. Any fixed positive absolute error permits a finite table by replacing the sufficiently small tail with zero. These statements assume a supplied advance event. The [coupled oscillator and field](../reflector/mechanics.md) can leak energy and miss ticks.

## Microwaves

This separate retrospective measurement check asks how much the observations constrain a power calibration. It preserves the [original inputs and discrepancies](../reflector/microwave.md). For the first device in [Hoi et al., Figs. 1C and 2](https://arxiv.org/pdf/1201.2269), use 41 transmittance markers, the 55 MHz filter and the reflected $0.51\pm0.05$ and transmitted $2.31\pm0.09$ correlations at −132 and −129 dBm. The graphical RMS screen is below 0.05, weak coherent transmitted power below 0.01, and each correlation within two quoted errors. Keep the 5,120, 41 and 1 MHz line parameters. Use the same offset for all 43 readings.

| Model and power convention | Transmission RMS | Reflected residual in quoted errors | Transmitted residual in quoted errors |
|---|---:|---:|---:|
| Linear coherent receiver | 0.67185 | +9.800 | −14.556 |
| Cold two-level reference, printed normalizations | 0.03009 | −1.087 | +5.017 |
| Cold two-level reference, SI from printed dBm | 0.01358 | −0.894 | +1.676 |

At offsets from −1 to +1 dB in 0.01 dB steps around the SI conversion, the cold reference passes the power screen throughout. With equal weights at −10, 0 and +10 ns it passes **all three screens at sampled offsets −0.05 through +0.72 dB**. These are grid results. No continuous endpoints or calibration probabilities are inferred.

At each offset separately, let a common central weight $c$ vary, keeping equal side weights $(1-c)/2$. For both channels intersect $0\le c\le1$ with $|c g_0+(1-c)g_{10}-g_{\rm obs}|\le2\sigma$. At zero offset the intersection is about $[0.16310,0.34836]$. Every sampled offset has some admissible weight. This does not identify a single weight working at all offsets. The time distribution and line attenuation require independent measurement before either can select a physical explanation. The two cold calculations agreed within $1.16\times10^{-14}$. The [sensitivity archive](observer-common-power.json) preserves signed errors and checks the earlier nine power and bath alternatives. Both 265-case registers reproduced their previous classifications. The original shared photon-correlation discrepancy stays in the register.
