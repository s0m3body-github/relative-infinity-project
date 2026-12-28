# Let the record push back

[Question](README.md) · [Frozen test](protocol.md) · [Implementation](memory.cpp) · [Records](memory.json)

## The physical histories

Use the [previous source and receiver](../link/age.md) in one complex field $\psi$, with $\rho=|\psi|^2$. The chart is the laboratory where both cores start at rest. Signal speed in the continuum is one. Away from the port,

$$
\psi_{tt}-\psi_{xx}+(1-2\rho+3\rho^2)\psi=0,\qquad
E_f=\frac12\int (|\psi_t|^2+|\psi_x|^2+\rho-\rho^2+\rho^3)\,dx .
$$

Follow the [same two-layer preparation](../link/age.cpp). The radial part of the launch velocity at the source is $a\cos(1.25x)\psi$ in addition to $0.90i\psi$. The taper ends at radius 18. In one flight attach the receiver immediately. In the other evolve the source alone for seven time units and rotate both layers together to align the central phase. This is a choice of preparation. Keep the emitted field. Attach the same resting receiver at $x=L$. At a pitch $h$ the time step is $h/2$, so even the full numerical cone of the older source ends at radius 32, clear of the receiver. The fixed measuring station stays at $L$.

The target is which of these two preparations occurred. Their different outgoing and internal states can make that answer physically accessible. They do not model two identical complete states with a hidden age label. In six control pairs we actually replaced the old state and both layers by the fresh preparation. The paired recordings were then identical.

## A local energy and its reaction

At attachment store the local intensity $\rho_*$. Put eight unit masses at rest in springs, $p_j=\dot q_j$, $\nu_j=j/4$, $j=1,\ldots,8$. Use the following contact energy, where $\delta=\rho(L)-\rho_*$ and $\lambda=0.05$.

$$
d_j=\nu_jq_j-\lambda\delta,\qquad
H_d=\frac12\sum_j(p_j^2+d_j^2).
$$

The two real components of the field share a site mass $h$. Differentiating the same potential gives

$$
\dot p_j=-\nu_jd_j,\qquad
F=2\lambda\psi(L)\sum_jd_j,\qquad
\Delta\psi_{tt}(L)=F/h.
$$

While connected, $\dot H_d=-\operatorname{Re}(\overline{\psi_t(L)}F)$. Since $F$ is a real multiple of $\psi(L)$, the port adds no charge source. With $P_f=-\int\operatorname{Re}(\bar\psi_t\psi_x)\,dx$ the fixed anchor receives impulse $\int\operatorname{Re}(\bar F\psi_x(L))\,dt$. Add that to field momentum. The nonlinear lattice leaves a finite translation error. The anchor is an external support with no motion.

A [counter](../link/contact.cpp) reads the receiver site relative to its own initial phase. Four complex samples bracket and interpolate the crossings. Open the port at the update at which the sixteenth positive crossing of the initial ray has become available. This costs one update after the bracketing interval. The station uses an ideal stored axis, crossing count and switch. It has no signal announcing when the sender started.

At release retain both the spring coordinates and centred velocities. Compute the centred velocity with the full force and use only half the last port kick in the outgoing field layer. A free oscillator then has $z_j=\nu_jq_j+ip_j$ and energy $|z_j|^2/2$. Credit the switch with

$$
E_s=H_d-\frac12\sum_j |z_j|^2 .
$$

A negative credit requires stored work. Free storage after this event is exact harmonic evolution in the model. The field continues through time 144. The energy comparison keeps $E_s$ with the released memory. Integrate the work and impulse using half weight at the endpoints. No cost model for processing the final readings is included.

## What did the instrument change?

On the 256 reserved examples the mechanism stored $3.80\times10^{-7}$ to $1.0941\times10^{-6}$ in model energy units. The switch exchange ranged from $-9.013\times10^{-8}$ to $+1.719\times10^{-7}$. The largest absolute defects at the checkpoints were $2.154\times10^{-7}$ for total energy, $9.95\times10^{-14}$ for charge and $8.14\times10^{-8}$ for momentum including the anchor. The separate work balance at the port closed within $1.47\times10^{-10}$. These are numerical checks. The largest change to any of the 17 old intensity readings in each flight ranged from 2.32 to 5.86 detector units.

For the older source at $L=56$, $a=+0.08$, $h=1/32$, the table gives energy multiplied by $10^6$ and a maximum intensity change in units of $10^{-5}$.

| Contact | Free memory | Switch credit | Work on field | Absolute work defect | Intensity change |
|---|---:|---:|---:|---:|---:|
| Half strength | 0.31149 | −0.02287 | −0.28868 | 0.000021 | 1.29 |
| Ordinary | 1.23372 | −0.08950 | −1.14416 | 0.000068 | 5.20 |
| Double | 4.74141 | −0.33341 | −4.40797 | 0.000032 | 21.11 |
| Omit reaction | 1.25004 | −0.09172 | 0 | 1.15833 | 0 |

One-way recording creates a plausible memory while leaving all the old readings intact. Its missing energy is visible directly in the work balance, even though its absolute error is small compared with the total energy of the two cores.

## What can be read?

The passive experiment measures 17 intensities at quarter turns from 12 to 16. The loaded flight records those as a disturbance check. Its mechanical decoder receives only the 16 released real components. The station never receives a simulation time, source label, distance, energy account or the other detector's data. An external calculation compares the readings with separately acquired calibration data. This leaves an actual comparator, clamping mechanism, readout work and feedback as open physical tasks. A future return wave or a newly attached reference could still distinguish states that this reader confuses.
