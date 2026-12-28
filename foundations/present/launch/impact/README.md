# What moves when a clock moves?

**28 December 2026 · [The launch](../README.md) · [Study record and reproduction](runs.md) · [Assumptions](inventory.json)**

[Can the clock report an extra turn?](../link/README.md) The next study lets the matter carry its own signal and compares two histories at the same nominal light arrival.

Give two clocks the same position, speed, width, rate, charge and energy. Apply the same weak pulse. **The next readings can still differ.** In one comparison even the entire matter field and the nearby radiation on both input layers agreed. A difference in the radiation farther away became detectable when it returned.

That result gives the [train experiment](../../train.md) two separate questions. How do the clock readings at the walls come to agree? How much of the physical history has to be retained to predict the next flash?

## First test the forecast

The contributed note reserved a new balanced launch of duration **241.8125**. The project [recorded its three intervals](protocol.md) [on GitHub](push.json) before running it. Both beams start with energy 0.1. The beam from the right leads by a quarter turn. Follow four tracks at each intensity from $D+176$ to $D+208$. Integrate matter momentum in a fixed radius of 12 around $x=-2.75$. All entries are in the respective model units times a million.

| Method | Pitch | Radar at 0.100 | Radar at 0.050 | Mean matter momentum | All inside |
|---|---:|---:|---:|---:|---|
| Forecast | | +161 | +126 | −47 | |
| Inclusive ranges | | +145 to +177 | +108 to +144 | −60 to −34 | |
| Fourth-order split | 1/16 | +161.189 | +131.436 | −47.112 | Yes |
| Fourth-order split | 1/32 | +160.547 | +125.450 | −47.111 | Yes |
| Fourth-order split | 1/48 | +160.967 | +124.681 | −47.111 | Yes |
| Runge–Kutta | 1/16 | +161.186 | +131.433 | −47.115 | Yes |
| Runge–Kutta | 1/32 | +160.547 | +125.449 | −47.111 | Yes |
| Runge–Kutta | 1/48 | +160.967 | +124.681 | −47.111 | Yes |
| Original two layers | 1/16 | −254.323 | −289.126 | −450.655 | No |
| Original two layers | 1/32 | +55.647 | +20.244 | −148.873 | No |
| Original two layers | 1/64 | +134.750 | +98.178 | −72.605 | No |
| Original two layers | 1/128 | +154.439 | +118.049 | −53.487 | Yes |

The required split calculations at 1/16 and 1/32 both passed. [The independent method](refine.json) changed the initial data implementation, spatial differences, time integration and processing of the returned tracks. It reproduced the result. Reversing the relative phase and reflecting the aperture reversed the signs. The original two-layer rule first passed at the finest sampled resolution. No extrapolation entered any score. This is a successful interpolation in a specified classical model. The acceptance ranges have no statistical coverage claim.

## Four things the observer can learn

1. **A coherent clock.** The gradual launch left a front delay of 1.732 time units and an RMS phase difference at impact of about 0.0000008 rad. [Changing the speeds separately](flash.md) reveals which equality matters. A probe that travels at the material wave speed cancels the phase difference for a steadily travelling profile. A probe at the optical speed can miss.
2. **Separate clocks.** [Delayed phase exchange](synchronization.md) lets three initially equal displays acquire nearly matching impact readings with no reset. Turning on reciprocal exchange only after the gradual launch left the end readings one whole cycle apart. A periodic detector missed it.
3. **Motion.** [A single receiver](radar.md) can see different directions at different contours. A consistency check correctly abstains on the new duration despite both forecast velocities being positive. It also misses some imposed deformations. The earlier reversal of the charge centre can now be accounted for link by link.
4. **Identity.** [A second pulse](identity.md) distinguishes an internal velocity pattern and the phase of a returning wave. The first implementation let the source do different amounts of work. Separating the waves at injection removed this ambiguity. After that change, the late radar velocities still differed by 0.00624 when radiation could return.

For Hajduch’s thesis the useful boundary is the one needed to predict a stated set of future interactions. One can retain a returning signal as part of the system, or describe it explicitly as incoming data. Discarding it in both places changes a prediction. A common time slice for inspection alone solves neither the prediction problem nor synchronization.

The continuum field already contains a characteristic speed. The separate displays add a reduced communication law with prescribed carrier paths and no mechanical backreaction. The next physical test is to make the sender, phase memory and receiver out of the same dynamical fields, including the cost of retaining a cycle count. These calculations leave the existence of an objective present open.
